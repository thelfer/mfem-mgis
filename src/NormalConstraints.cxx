/*!
 * \file   src/NormalConstraints.cxx
 * \brief  This file implements the `buildNormalConstraints` function
 * \date   17/12/2026
 */

#include <algorithm>
#include <cmath>
#include <map>
#include <mfem/fem/fespace.hpp>
#include <mfem/linalg/densemat.hpp>
#ifdef MFEM_USE_MPI
#include <mfem/fem/pfespace.hpp>
#endif /* MFEM_USE_MPI */
#include <TFEL/Math/General/IEEE754.hxx>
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
      // sum of the normals and number of boundary elements, for each degree of
      // freedom
      auto normals = mfem::Vector(fes.GetVSize());
      auto counts = mfem::Vector(fes.GetVSize());
      normals = 0.;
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
          for (int d = 0; d != dim; ++d) {
            const auto vdof = fes.DofToVDof(dofs[j], d);
            normals[vdof] += normal[d];
            counts[vdof] += 1.;
          }
        }
      }
      const auto true_normals = sum_contributions(normals);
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
