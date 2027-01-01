/*!
 * \file   src/ImposedNormalDisplacementConstraint.cxx
 * \brief  This file implements the `ImposedNormalDisplacementConstraint` class
 * \author Thomas Helfer
 * \date   10/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <tuple>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include <mfem/fem/fespace.hpp>
#include <mfem/fem/eltrans.hpp>
#include <mfem/fem/intrules.hpp>
#include <mfem/linalg/densemat.hpp>
#ifdef MFEM_USE_MPI
#include <mfem/fem/pfespace.hpp>
#include <mpi.h>
#endif /* MFEM_USE_MPI */
#include <TFEL/Math/General/IEEE754.hxx>
#include "MGIS/Raise.hxx"
#include "MGIS/ErrorBacktrace.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/Constraints/NormalConstraints.hxx"
#include "MFEMMGIS/Constraints/ImposedNormalDisplacementConstraint.hxx"

namespace mfem_mgis {

  namespace {

    template <bool parallel>
    static void checkBoundaryAttributes(
        attributes::MayThrow, const FiniteElementDiscretization& fed,
        const std::vector<size_type>& boundary_attributes) {
      auto& mesh = fed.getMesh<parallel>();
      // local presence of each attribute
      auto local_found = std::vector<int>(boundary_attributes.size(), 0);
      for (size_type i = 0; i != boundary_attributes.size(); ++i) {
        for (int b = 0; b != mesh.GetNBE(); ++b) {
          if (mesh.GetBdrAttribute(b) ==
              static_cast<int>(boundary_attributes[i])) {
            local_found[i] = 1;
            break;
          }
        }
      }
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        // in parallel computations, the mesh is partitioned, hence an
        // attribute may be absent from a given process while being present
        // elsewhere. The check is therefore done globally
        auto& fespace = fed.getFiniteElementSpace<parallel>();
        const auto comm = fespace.GetComm();
        auto global_found = std::vector<int>(boundary_attributes.size(), 0);
        MPI_Allreduce(local_found.data(), global_found.data(),
                      local_found.size(), MPI_INT, MPI_MAX, comm);
        local_found = std::move(global_found);
      }
#endif /* MFEM_USE_MPI */
      for (size_type i = 0; i != boundary_attributes.size(); ++i) {
        if (local_found[i] == 0) {
          raise(
              "ImposedNormalDisplacementConstraint::"
              "ImposedNormalDisplacementConstraint: boundary "
              "attribute " +
              std::to_string(boundary_attributes[i]) +
              " does not match any boundary element");
        }
      }
    }  // end of checkBoundaryAttributes

    template <bool parallel>
    static void checkVectorDimension(attributes::MayThrow,
                                     const FiniteElementDiscretization& fed) {
      // the normal displacement constraints rely on buildNormalConstraints,
      // which computes the normals with mfem::CalcOrtho; the latter requires
      // the number of components of the unknowns, i.e. the vector dimension of
      // the finite element space, to be equal to the spatial dimension of the
      // mesh
      const auto vdim = fed.getFiniteElementSpace<parallel>().GetVDim();
      const auto dimension = fed.getMesh<parallel>().Dimension();
      if (vdim != dimension) {
        raise(
            "ImposedNormalDisplacementConstraint::"
            "ImposedNormalDisplacementConstraint: the vector dimension "
            "of the finite element space (" +
            std::to_string(vdim) +
            ") must be equal to the spatial "
            "dimension of the mesh (" +
            std::to_string(dimension) + ")");
      }
    }  // end of checkVectorDimension

    static std::unique_ptr<mfem::SparseMatrix> buildNormalConstraintsDispatch(
        attributes::MayThrow may_throw,
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& boundary_attributes,
        mfem::Array<int>& row_starts) {
      if (boundary_attributes.empty()) {
        raise(
            "ImposedNormalDisplacementConstraint::"
            "ImposedNormalDisplacementConstraint: at least one "
            "boundary attribute is required");
      }
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        checkBoundaryAttributes<true>(may_throw, fed, boundary_attributes);
        checkVectorDimension<true>(may_throw, fed);
        return buildNormalConstraints<true>(fed.getFiniteElementSpace<true>(),
                                            boundary_attributes, row_starts);
#else  /* MFEM_USE_MPI */
        raise(
            "ImposedNormalDisplacementConstraint::"
            "ImposedNormalDisplacementConstraint: unsupported "
            "parallel computations");
#endif /* MFEM_USE_MPI */
      }
      checkBoundaryAttributes<false>(may_throw, fed, boundary_attributes);
      checkVectorDimension<false>(may_throw, fed);
      return buildNormalConstraints<false>(fed.getFiniteElementSpace<false>(),
                                           boundary_attributes, row_starts);
    }  // end of buildNormalConstraintsDispatch

    /*!
     * \brief check that the constrained boundaries are true boundaries whose
     * normals are oriented outward
     *
     * A non-null imposed normal displacement requires the normal to be
     * oriented outward, which presupposes that the constrained boundary is a
     * true boundary, i.e. that each constrained boundary element belongs to
     * a unique volume element. This function checks that:
     * - each constrained boundary element belongs to a unique volume element,
     *   by matching the corner vertices of the boundary elements with the
     *   faces/edges of the volume elements;
     * - the normal of each constrained boundary element, computed as in
     *   `buildNormalConstraints` at the parametric center of the element,
     *   points away from the interior of the associated volume element. The
     *   interior of the volume element is approximated by the average of its
     *   corner vertices, which is valid for convex elements.
     * \param[in] fed: finite element discretization
     * \param[in] boundary_attributes: identifiers of the constrained boundaries
     * \return an empty string if the check passes, else the error message
     */
    template <bool parallel>
    static std::string checkTrueOutwardBoundaries(
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& boundary_attributes) {
      auto& mesh = fed.getMesh<parallel>();
      const auto dim = mesh.Dimension();

      // constrained boundary elements
      std::vector<int> constrained_bdr;
      for (int i = 0; i != mesh.GetNBE(); ++i) {
        const int att = mesh.GetBdrAttribute(i);
        if (std::find(boundary_attributes.begin(), boundary_attributes.end(),
                      att) != boundary_attributes.end()) {
          constrained_bdr.push_back(i);
        }
      }

      // map from the sorted corner vertices of the constrained boundary
      // elements to the boundary element indices
      std::map<std::vector<int>, int> corner_map;
      for (const int i : constrained_bdr) {
        auto vertices = mfem::Array<int>{};
        mesh.GetBdrElementVertices(i, vertices);
        const auto gt = mesh.GetBdrElementGeometry(i);
        const auto ncorners = mfem::Geometry::NumVerts[gt];
        std::vector<int> corners(vertices.begin(), vertices.begin() + ncorners);
        std::sort(corners.begin(), corners.end());
        corner_map[corners] = i;
      }

      // enumerate the faces/edges of the volume elements and associate the
      // constrained boundary elements with the volume elements they belong
      // to
      std::vector<int> nb_volume_elements(mesh.GetNBE(), 0);
      std::vector<int> volume_element(mesh.GetNBE(), -1);
      auto evertices = mfem::Array<int>{};
      for (int e = 0; e != mesh.GetNE(); ++e) {
        const auto gt = mesh.GetElementGeometry(e);
        mesh.GetElementVertices(e, evertices);
        const auto associate = [&](const int* local_vertices, const int nvert) {
          std::vector<int> corners(nvert);
          for (int k = 0; k != nvert; ++k) {
            corners[k] = evertices[local_vertices[k]];
          }
          std::sort(corners.begin(), corners.end());
          const auto it = corner_map.find(corners);
          if (it != corner_map.end()) {
            ++nb_volume_elements[it->second];
            volume_element[it->second] = e;
          }
        };
        switch (gt) {
          case mfem::Geometry::SQUARE: {
            for (int f = 0; f != 4; ++f) {
              associate(
                  mfem::Geometry::Constants<mfem::Geometry::SQUARE>::Edges[f],
                  2);
            }
            break;
          }
          case mfem::Geometry::TRIANGLE: {
            for (int f = 0; f != 3; ++f) {
              associate(
                  mfem::Geometry::Constants<mfem::Geometry::TRIANGLE>::Edges[f],
                  2);
            }
            break;
          }
          case mfem::Geometry::CUBE: {
            for (int f = 0; f != 6; ++f) {
              associate(
                  mfem::Geometry::Constants<mfem::Geometry::CUBE>::FaceVert[f],
                  4);
            }
            break;
          }
          case mfem::Geometry::TETRAHEDRON: {
            for (int f = 0; f != 4; ++f) {
              associate(mfem::Geometry::Constants<
                            mfem::Geometry::TETRAHEDRON>::FaceVert[f],
                        3);
            }
            break;
          }
          case mfem::Geometry::PRISM: {
            using constants = mfem::Geometry::Constants<mfem::Geometry::PRISM>;
            for (int f = 0; f != constants::NumFaces; ++f) {
              associate(constants::FaceVert[f],
                        mfem::Geometry::NumVerts[constants::FaceTypes[f]]);
            }
            break;
          }
          case mfem::Geometry::PYRAMID: {
            using constants =
                mfem::Geometry::Constants<mfem::Geometry::PYRAMID>;
            for (int f = 0; f != constants::NumFaces; ++f) {
              associate(constants::FaceVert[f],
                        mfem::Geometry::NumVerts[constants::FaceTypes[f]]);
            }
            break;
          }
          default:
            return "ImposedNormalDisplacementConstraint: the boundary check "
                   "does not support " +
                   std::string{mfem::Geometry::Name[gt]} + " volume elements";
        }
      }

      // checking each constrained boundary element
      for (const int i : constrained_bdr) {
        const auto att = mesh.GetBdrAttribute(i);
        if (nb_volume_elements[i] == 0) {
          return "ImposedNormalDisplacementConstraint: boundary element " +
                 std::to_string(i) + " (attribute " + std::to_string(att) +
                 ") does not belong to any volume element";
        }
        if (nb_volume_elements[i] > 1) {
          return "ImposedNormalDisplacementConstraint: boundary element " +
                 std::to_string(i) + " (attribute " + std::to_string(att) +
                 ") belongs to " + std::to_string(nb_volume_elements[i]) +
                 " volume elements, hence it is not a true boundary";
        }
        // checking the orientation of the normal
        const int e = volume_element[i];
        // average of the corner vertices of the boundary and volume elements,
        // approximating their centroids
        mfem::Vector p_b(dim), p_e(dim);
        p_b = 0.0;
        p_e = 0.0;
        {
          auto bdr_vertices = mfem::Array<int>{};
          mesh.GetBdrElementVertices(i, bdr_vertices);
          const auto ncorners =
              mfem::Geometry::NumVerts[mesh.GetBdrElementGeometry(i)];
          for (int k = 0; k != ncorners; ++k) {
            const auto* v = mesh.GetVertex(bdr_vertices[k]);
            for (int d = 0; d != dim; ++d) {
              p_b[d] += v[d];
            }
          }
          for (int d = 0; d != dim; ++d) {
            p_b[d] /= ncorners;
          }
        }
        {
          mesh.GetElementVertices(e, evertices);
          const auto ncorners =
              mfem::Geometry::NumVerts[mesh.GetElementGeometry(e)];
          for (int k = 0; k != ncorners; ++k) {
            const auto* v = mesh.GetVertex(evertices[k]);
            for (int d = 0; d != dim; ++d) {
              p_e[d] += v[d];
            }
          }
          for (int d = 0; d != dim; ++d) {
            p_e[d] /= ncorners;
          }
        }
        // normal at the center of the reference domain of the boundary
        // element, computed as in `buildNormalConstraints`
        mfem::IsoparametricTransformation ElTr;
        mesh.GetBdrElementTransformation(i, &ElTr);
        mfem::IntegrationPoint ip;
        switch (mesh.GetBdrElementGeometry(i)) {
          case mfem::Geometry::SEGMENT:
            ip.Set(0.5, 0.0, 0.0, 1.0);
            break;
          case mfem::Geometry::TRIANGLE:
            ip.Set(1.0 / 3.0, 1.0 / 3.0, 0.0, 1.0);
            break;
          case mfem::Geometry::SQUARE:
            ip.Set(0.5, 0.5, 0.0, 1.0);
            break;
          default:
            return "ImposedNormalDisplacementConstraint: the boundary check "
                   "does not support " +
                   std::string{
                       mfem::Geometry::Name[mesh.GetBdrElementGeometry(i)]} +
                   " boundary elements";
        }
        ElTr.SetIntPoint(&ip);
        mfem::Vector n(dim);
        mfem::CalcOrtho(ElTr.Jacobian(), n);
        // the normal is outward iff it points away from the interior of the
        // volume element, i.e. n . (p_e - p_b) < 0
        auto dot = real{};
        for (int d = 0; d != dim; ++d) {
          dot += n[d] * (p_e[d] - p_b[d]);
        }
        if (!(dot < 0.0)) {
          return "ImposedNormalDisplacementConstraint: the normal of boundary "
                 "element " +
                 std::to_string(i) + " (attribute " + std::to_string(att) +
                 ") is not oriented outward";
        }
      }
      return {};
    }  // end of checkTrueOutwardBoundaries

    static void checkTrueOutwardBoundariesDispatch(
        attributes::MayThrow,
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& boundary_attributes) {
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        auto msg = checkTrueOutwardBoundaries<true>(fed, boundary_attributes);
        // the result of the check must be the same on all the processes, else
        // the exception thrown by some processes would desynchronize the
        // computation
        const auto ok = isTrueOnAllProcesses(
            fed.getFiniteElementSpace<true>().GetComm(), msg.empty());
        if (!ok) {
          if (msg.empty()) {
            msg =
                "ImposedNormalDisplacementConstraint: the boundary check "
                "failed on one of the MPI processes";
          }
          raise(msg);
        }
#else  /* MFEM_USE_MPI */
        raise(
            "ImposedNormalDisplacementConstraint: unsupported "
            "parallel computations");
#endif /* MFEM_USE_MPI */
        return;
      }
      auto msg = checkTrueOutwardBoundaries<false>(fed, boundary_attributes);
      if (!msg.empty()) {
        raise(msg);
      }
    }  // end of checkTrueOutwardBoundariesDispatch

    /*!
     * \brief extract the identifiers of the constrained boundaries from the
     * parameters of the constraint
     * \param[in] may_throw: dummy attribute to indicate that this function
     * may throw an exception
     * \param[in] fed: finite element discretization
     * \param[in] params: parameters of the constraint
     * \return the identifiers of the constrained boundaries
     * \throws std::runtime_error if no boundary is selected or if the
     * parameters are invalid
     */
    static std::vector<size_type> getBoundaryIdentifiers(
        attributes::MayThrow may_throw,
        const FiniteElementDiscretization& fed,
        const Parameters& params) {
      checkParameters(may_throw, params,
                      std::vector<std::string>{"Boundary", "Boundaries",
                                               "NormalDisplacement",
                                               "Strategy"});
      if (contains(params, "Boundary") && contains(params, "Boundaries")) {
        raise(
            "ImposedNormalDisplacementConstraint: both Boundary and "
            "Boundaries parameters specified");
      }
      if (!contains(params, "Boundary") && !contains(params, "Boundaries")) {
        raise(
            "ImposedNormalDisplacementConstraint: no parameter named "
            "Boundary nor Boundaries given");
      }
      const auto& p = contains(params, "Boundary")
                          ? get(may_throw, params, "Boundary")
                          : get(may_throw, params, "Boundaries");
      return getBoundariesIdentifiers(may_throw, fed, p);
    }  // end of getBoundaryIdentifiers

  }  // end of anonymous namespace

  ImposedNormalDisplacementConstraint::ImposedNormalDisplacementConstraint(
      const FiniteElementDiscretization& fed,
      std::vector<size_type> boundary_attributes)
      : boundary_attributes(std::move(boundary_attributes)),
        row_starts{},
        constraint_matrix(buildNormalConstraintsDispatch(
            may_throw, fed, this->boundary_attributes, this->row_starts)),
        constraint_rhs(this->constraint_matrix->Height()) {
    // NOTE: members are initialized in declaration order, hence `row_starts`
    // is initialized before `constraint_matrix`, which requires it
    this->constraint_rhs = 0.0;
    // the scale factor of each constraint row is the norm of the row, i.e.
    // the local boundary element size times the norm of the unit normal
    this->row_scales.resize(this->constraint_matrix->Height());
    auto degenerate = false;
    for (int r = 0; r != this->constraint_matrix->Height(); ++r) {
      auto norm = real{};
      for (int j = 0; j != this->constraint_matrix->RowSize(r); ++j) {
        const auto v = this->constraint_matrix->GetRowEntries(r)[j];
        norm += v * v;
      }
      // a zero row would yield a singular pivot for the elimination strategy
      // and a singular KKT row for the Lagrange multipliers one: check it as
      // the sibling constraints do
      if (tfel::math::ieee754::fpclassify(norm) == FP_ZERO) {
        degenerate = true;
      }
      this->row_scales[r] = std::sqrt(norm);
    }
    // the degenerate row may belong to one process only, whereas the next
    // steps are collective: every process shall raise
    raise_if(!isTrueOnAllProcesses(fed, !degenerate),
             "ImposedNormalDisplacementConstraint: degenerate boundary "
             "element");
  }  // end of
     // ImposedNormalDisplacementConstraint::ImposedNormalDisplacementConstraint

  ImposedNormalDisplacementConstraint::ImposedNormalDisplacementConstraint(
      const FiniteElementDiscretization& fed,
      std::vector<size_type> boundary_attributes,
      std::function<real(const real)> nd)
      : ImposedNormalDisplacementConstraint(
            fed, std::move(boundary_attributes)) {
    // an empty imposed normal displacement would silently prescribe a null
    // normal displacement: it is rejected here, the two-arguments constructor
    // being the way to constrain the normal displacement to zero, see the A36
    // audit finding
    raise_if(!nd,
             "ImposedNormalDisplacementConstraint: the imposed normal "
             "displacement function must not be empty");
    this->normal_displacement = std::move(nd);
    // a non-null imposed normal displacement requires the normal to be
    // oriented outward, which presupposes that the constrained boundary is a
    // true boundary, i.e. that each constrained boundary element belongs to
    // a unique volume element
    checkTrueOutwardBoundariesDispatch(may_throw, fed,
                                       this->boundary_attributes);
  }  // end of
     // ImposedNormalDisplacementConstraint::ImposedNormalDisplacementConstraint

  ImposedNormalDisplacementConstraint::ImposedNormalDisplacementConstraint(
      const FiniteElementDiscretization& fed, const Parameters& params)
      : ImposedNormalDisplacementConstraint(
            fed, getBoundaryIdentifiers(may_throw, fed, params)) {
    this->setStrategySpecifications(
        extractStrategySpecifications(may_throw, params));
    if (contains(params, "NormalDisplacement")) {
      this->normal_displacement = get<std::function<real(const real)>>(
          may_throw, params, "NormalDisplacement");
      // a non-null imposed normal displacement requires the normal to be
      // oriented outward, which presupposes that the constrained boundary is
      // a true boundary, i.e. that each constrained boundary element belongs
      // to a unique volume element
      checkTrueOutwardBoundariesDispatch(may_throw, fed,
                                         this->boundary_attributes);
    }
  }  // end of
     // ImposedNormalDisplacementConstraint::ImposedNormalDisplacementConstraint

  bool ImposedNormalDisplacementConstraint::updateConstraintValue(
      Context& ctx, const real t) noexcept {
    try {
      if (this->normal_displacement) {
        const auto g = this->normal_displacement(t);
        for (std::size_t r = 0; r != this->row_scales.size(); ++r) {
          this->constraint_rhs[r] = this->row_scales[r] * g;
        }
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of updateConstraintValue

  const mfem::SparseMatrix&
  ImposedNormalDisplacementConstraint::getConstraintMatrix() const noexcept {
    return *this->constraint_matrix;
  }  // end of getConstraintMatrix

  const mfem::Array<int>& ImposedNormalDisplacementConstraint::getRowStarts()
      const noexcept {
    return this->row_starts;
  }  // end of getRowStarts

  const mfem::Vector& ImposedNormalDisplacementConstraint::getConstraintRHS()
      const noexcept {
    return this->constraint_rhs;
  }  // end of getConstraintRHS

  ImposedNormalDisplacementConstraint::~ImposedNormalDisplacementConstraint() =
      default;

}  // end of namespace mfem_mgis
