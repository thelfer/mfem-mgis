/*!
 * \file   src/NormalConstraints.cxx
 * \brief  This file implements the `buildNormalConstraints` function
 * \date   17/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <string>
#include <mfem/fem/fespace.hpp>
#include <mfem/linalg/densemat.hpp>
#ifdef MFEM_USE_MPI
#include <mfem/fem/pfespace.hpp>
#endif /* MFEM_USE_MPI */
#include <TFEL/Math/General/IEEE754.hxx>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Constraints/NormalConstraints.hxx"

namespace mfem_mgis {

  //! \return if the angle between the given vectors is less than 1e-3 radian
  static bool areParallel(const mfem::Vector& a, const mfem::Vector& b) {
    // the squared sine of the angle is tested against the square of the
    // threshold angle: sin^2(theta) <= (1e-3)^2
    constexpr const auto sin_squared_threshold = real{1e-6};
    const auto ab = a * b;
    const auto a2b2 = (a * a) * (b * b);
    return a2b2 - ab * ab <= sin_squared_threshold * a2b2;
  }  // end of areParallel

  /*!
   * \brief check that the boundary elements of a boundary are oriented
   * consistently
   *
   * MFEM orients the elements of the true boundaries outward. The ones of the
   * inner boundaries keep the orientation of the mesh file: the normals of two
   * neighbours may have opposite directions, and their average at the common
   * nodes would be meaningless.
   *
   * \param[in] fes: finite element space
   * \param[in] boundary: identifier of the boundary
   * \return false if two neighbours have opposite orientations. In parallel
   * computations, the result is the same on all the processes
   */
  template <bool parallel>
  static bool isConsistentlyOriented(FiniteElementSpace<parallel>& fes,
                                     const size_type boundary) {
    // the vertices (2D) or the edges (3D) shared by two boundary elements must
    // be run through in opposite directions by these elements
    const auto dim = fes.GetMesh()->Dimension();
    auto fec = std::unique_ptr<mfem::FiniteElementCollection>{};
    if (dim == 2) {
      fec = std::make_unique<mfem::H1_FECollection>(1, dim);
    } else {
      fec = std::make_unique<mfem::ND_FECollection>(1, dim);
    }
    auto space = [&fes, &fec] {
      if constexpr (parallel) {
        return FiniteElementSpace<parallel>(fes.GetParMesh(), fec.get());
      } else {
        return FiniteElementSpace<parallel>(fes.GetMesh(), fec.get());
      }
    }();
    auto directions = mfem::Vector(space.GetVSize());
    directions = 0.;
    for (int i = 0; i != space.GetNBE(); ++i) {
      if (space.GetBdrAttribute(i) != static_cast<int>(boundary)) {
        continue;
      }
      auto dofs = mfem::Array<int>{};
      space.GetBdrElementDofs(i, dofs);
      for (int j = 0; j != dofs.Size(); ++j) {
        if (dim == 2) {
          directions[dofs[j]] += j == 0 ? 1. : -1.;
        } else {
          // a negative value stands for an edge run through backward
          directions[dofs[j] < 0 ? -1 - dofs[j] : dofs[j]] +=
              dofs[j] < 0 ? -1. : 1.;
        }
      }
    }
    auto true_directions = directions;
    if (const auto* const P = space.GetProlongationMatrix(); P != nullptr) {
      true_directions.SetSize(space.GetTrueVSize());
      P->MultTranspose(directions, true_directions);
    }
    const auto is_wrong = std::any_of(
        true_directions.begin(), true_directions.end(),
        [](const real d) { return std::abs(std::abs(d) - 2.) < 0.5; });
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      return !isTrueOnAnyProcess(fes.GetComm(), is_wrong);
    }
#endif /* MFEM_USE_MPI */
    return !is_wrong;
  }  // end of isConsistentlyOriented

  template <bool parallel>
  std::unique_ptr<mfem::SparseMatrix> buildNormalConstraints(
      const FiniteElementSpace<parallel>& fespace,
      std::vector<size_type> boundaries,
      mfem::Array<int>& row_starts) {
    // the finite element space is not modified: some getters are not const
    auto& fes = const_cast<FiniteElementSpace<parallel>&>(fespace);
    const auto dim = fes.GetVDim();
    // true degree of freedom, negative if it is owned by another process
    const auto get_true_dof = [&fes](const int node, const int component) {
      const auto vdof = fes.DofToVDof(node, component);
      if constexpr (parallel) {
        return fes.GetLocalTDofNumber(vdof);
      } else {
        return vdof;
      }
    };
    // sum the contributions of the processes sharing a degree of freedom
    const auto sum_contributions = [&fes](const mfem::Vector& v) {
      const auto* const P = fes.GetProlongationMatrix();
      if (P == nullptr) {
        return v;
      }
      auto r = mfem::Vector(fes.GetTrueVSize());
      P->MultTranspose(v, r);
      return r;
    };
    std::sort(boundaries.begin(), boundaries.end());
    boundaries.erase(std::unique(boundaries.begin(), boundaries.end()),
                     boundaries.end());
    // normals at each node, sorted by the first degree of freedom of the node
    struct Node {
      std::vector<int> dofs;
      std::vector<mfem::Vector> normals;
    };
    auto nodes = std::map<int, Node>{};
    for (const auto boundary : boundaries) {
      if (!isConsistentlyOriented<parallel>(fes, boundary)) {
        raise("buildNormalConstraints: the elements of the boundary " +
              std::to_string(boundary) +
              " are not oriented consistently, hence its normals are "
              "undefined");
      }
      // sum of the normals, sum of their norms and number of boundary elements,
      // for each degree of freedom
      auto normals = mfem::Vector(fes.GetVSize());
      auto norms = mfem::Vector(fes.GetVSize());
      auto counts = mfem::Vector(fes.GetVSize());
      normals = 0.;
      norms = 0.;
      counts = 0.;
      for (int i = 0; i != fes.GetNBE(); ++i) {
        if (fes.GetBdrAttribute(i) != static_cast<int>(boundary)) {
          continue;
        }
        auto dofs = mfem::Array<int>{};
        auto normal = mfem::Vector(dim);
        auto& tr = *(fes.GetBdrElementTransformation(i));
        const auto& points = fes.GetBE(i)->GetNodes();
        fes.GetBdrElementDofs(i, dofs);
        for (int j = 0; j != dofs.Size(); ++j) {
          tr.SetIntPoint(&(points.IntPoint(j)));
          mfem::CalcOrtho(tr.Jacobian(), normal);
          const auto norm = normal.Norml2();
          for (int d = 0; d != dim; ++d) {
            const auto vdof = fes.DofToVDof(dofs[j], d);
            normals[vdof] += normal[d];
            norms[vdof] += norm;
            counts[vdof] += 1.;
          }
        }
      }
      const auto true_normals = sum_contributions(normals);
      const auto true_norms = sum_contributions(norms);
      const auto true_counts = sum_contributions(counts);
      for (int n = 0; n != fes.GetNDofs(); ++n) {
        const auto dof = get_true_dof(n, 0);
        if ((dof < 0) ||
            (tfel::math::ieee754::fpclassify(true_counts[dof]) == FP_ZERO)) {
          continue;
        }
        auto dofs = std::vector<int>(dim);
        auto normal = mfem::Vector(dim);
        for (int d = 0; d != dim; ++d) {
          dofs[d] = get_true_dof(n, d);
          normal[d] = true_normals[dofs[d]] / true_counts[dofs[d]];
        }
        // the components which are only round-off errors of the coordinates of
        // the mesh are dropped: a degree of freedom which is not involved in
        // the constraint would otherwise be coupled to it, and valid problems
        // would be rejected when this degree of freedom is also handled by an
        // essential boundary condition or by another constraint. The threshold
        // is relative to the norms of the normals of the elements, and not to
        // the one of their average: the latter is only a round-off error if
        // they cancel, e.g. at the tip of a crack. A null normal is reported by
        // the constraints
        const auto threshold = 1e-10 * true_norms[dof] / true_counts[dof];
        for (int d = 0; d != dim; ++d) {
          if (std::abs(normal[d]) < threshold) {
            normal[d] = 0.;
          }
        }
        auto& node = nodes[dof];
        node.dofs = dofs;
        if (std::none_of(node.normals.begin(), node.normals.end(),
                         [&normal](const mfem::Vector& other) {
                           return areParallel(normal, other);
                         })) {
          node.normals.push_back(normal);
        }
      }
    }
    row_starts.DeleteAll();
    row_starts.Append(0);
    for (const auto& [dof, node] : nodes) {
      row_starts.Append(row_starts.Last() +
                        static_cast<int>(node.normals.size()));
    }
    auto matrix = std::make_unique<mfem::SparseMatrix>(row_starts.Last(),
                                                       fes.GetTrueVSize());
    auto row = int{};
    for (const auto& [dof, node] : nodes) {
      for (const auto& normal : node.normals) {
        for (int d = 0; d != dim; ++d) {
          matrix->Add(row, node.dofs[d], normal[d]);
        }
        ++row;
      }
    }
    matrix->Finalize();
    return matrix;
  }  // end of buildNormalConstraints

  // NOTE: the export attribute of the declaration in NormalConstraints.hxx
  // cannot be repeated here: an attribute list cannot appear in an explicit
  // instantiation with clang
  template std::unique_ptr<mfem::SparseMatrix> buildNormalConstraints<false>(
      const FiniteElementSpace<false>&,
      std::vector<size_type>,
      mfem::Array<int>&);

#ifdef MFEM_USE_MPI
  template std::unique_ptr<mfem::SparseMatrix> buildNormalConstraints<true>(
      const FiniteElementSpace<true>&,
      std::vector<size_type>,
      mfem::Array<int>&);
#endif /* MFEM_USE_MPI */

}  // end of namespace mfem_mgis
