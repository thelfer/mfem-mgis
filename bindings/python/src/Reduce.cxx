/*!
 * \file   Reduce.cxx
 * \brief  this file declares the python bindings of the `reduce` function
 *
 * The `reduce` function projects the values of an immutable
 * `UnknownsFunction` (the unknowns of a non linear evolution problem) on a
 * mutable `DOFFunction`. It follows the mapping used by `assign_values` for
 * partial quadrature functions: no interpolation is performed, the values are
 * mapped from the degrees of freedom of the unknowns to the points of the dof
 * function.
 * \author Thomas Helfer
 * \date   29/12/2026
 */

#include <pybind11/pybind11.h>

#include <string>
#include <vector>

#include "mfem/general/array.hpp"
#include "mfem/fem/fespace.hpp"

#include "MFEMMGIS/PythonBindings.hxx"

#include "MFEMMGIS/DOFFunction.hxx"
#include "MFEMMGIS/DOFSpace.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/UnknownsFunction.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  namespace {

    /*!
     * \brief project the unknowns on a dof function defined on the same mesh
     *
     * The points of the dof space index the degrees of freedom of the
     * unknowns: for a space defined on a boundary, they are the true degrees
     * of freedom associated with the first component; for a space defined on
     * a material, they are the scalar degrees of freedom of the elements of
     * the material, which are the true degrees of freedom if the finite
     * element space of the unknowns has no throwaway degree of freedom.
     */
    void reduce_on_same_mesh(Context& ctx,
                             DOFFunction& f,
                             const UnknownsFunction& u) {
      auto or_raise = ctx.getThrowingFailureHandler();

      const auto& src_fespace =
          u.fed.getFiniteElementSpace<false>();
      const auto& dst_fespace =
          f.getSpace()
              .getFiniteElementDiscretization()
              .getFiniteElementSpace<false>();

      const auto nc_f = f.getNumberOfComponents();
      const auto nc_u = u.n_components;
      const auto n_conf =
          static_cast<size_type>(src_fespace.GetNConformingDofs());
      const auto* const u_data = u.u->GetData();
      const auto u_by_vdim = (u.ordering == mfem::Ordering::byVDIM);

      // read the unknowns at the true degree of freedom tdof, component k
      auto read = [&](const size_type tdof, const size_type k) -> real {
        return u_by_vdim ? u_data[tdof * nc_u + k] : u_data[k * n_conf + tdof];
      };

      const auto& space = f.getSpace();
      const auto n_cells = space.getNumberOfCells();

      if (space.isDefinedOnABoundary()) {
        // the points are the true degrees of freedom associated with the
        // first component: they are indices into the true degree of freedom
        // space of the destination finite element space
        const auto dst_by_vdim =
            (dst_fespace.GetOrdering() == mfem::Ordering::byVDIM);
        for (size_type c = 0; c != n_cells; ++c) {
          const auto points = space.getCellPoints(c);
          for (size_type p = 0; p != points.size(); ++p) {
            auto tdof = points[p];
            if (dst_by_vdim) {
              // the true degrees of freedom are ordered by nodes: the points
              // are the global true degrees of freedom of the first component
              if (tdof % nc_f != 0) {
                ctx.registerErrorMessage(
                    "reduce: invalid true degree of freedom (" +
                    std::to_string(tdof) + ")") | or_raise;
              }
              tdof /= nc_f;
            }
            if (tdof >= n_conf) {
              ctx.registerErrorMessage(
                  "reduce: the true degree of freedom (" +
                  std::to_string(tdof) +
                  ") is out of the range of the unknowns") | or_raise;
            }
            auto values = f(c, p);
            for (size_type k = 0; k != nc_f; ++k) {
              values[k] = read(tdof, k);
            }
          }
        }
        return;
      }

      // the points are the scalar degrees of freedom of the elements of the
      // material: they are the true degrees of freedom if the finite element
      // space of the unknowns has no throwaway degree of freedom
      if (src_fespace.GetConformingRestriction() != nullptr) {
        ctx.registerErrorMessage(
            "reduce: the unknowns are defined on a finite element space with "
            "throwaway degrees of freedom: only a direct correspondence "
            "between the degrees of freedom is supported") | or_raise;
      }
      for (size_type c = 0; c != n_cells; ++c) {
        const auto points = space.getCellPoints(c);
        for (size_type p = 0; p != points.size(); ++p) {
          const auto tdof = points[p];
          if (tdof >= n_conf) {
            ctx.registerErrorMessage(
                "reduce: the degree of freedom (" + std::to_string(tdof) +
                ") is out of the range of the unknowns") | or_raise;
          }
          auto values = f(c, p);
          for (size_type k = 0; k != nc_f; ++k) {
            values[k] = read(tdof, k);
          }
        }
      }
    }  // end of reduce_on_same_mesh

    /*!
     * \brief project the unknowns on a dof function defined on a different
     * mesh of the same mesh discretization
     *
     * The values are copied element by element, using
     * `MeshDiscretization::getElementsMapping`, as `assign_values` does for
     * partial quadrature functions. The degrees of freedom of matching
     * elements are mapped by their local index.
     */
    void reduce_with_elts_mapping(Context& ctx,
                                  DOFFunction& f,
                                  const UnknownsFunction& u) {
      auto or_raise = ctx.getThrowingFailureHandler();

      const auto& src_md =
          static_cast<const MeshDiscretization&>(u.fed);
      const auto& src_fespace = u.fed.getFiniteElementSpace<false>();
      const auto& dst_fed = f.getSpace().getFiniteElementDiscretization();
      const auto& dst_fespace = dst_fed.getFiniteElementSpace<false>();
      const auto& space = f.getSpace();

      // the points of a space defined on a boundary are true degrees of
      // freedom: they cannot be mapped from the elements of another mesh
      if (space.isDefinedOnABoundary()) {
        ctx.registerErrorMessage(
            "reduce: the points of a space defined on a boundary are true "
            "degrees of freedom: the dof function and the unknowns must be "
            "defined on the same mesh") | or_raise;
      }

      // the unknowns are indexed by true degrees of freedom
      if (src_fespace.GetConformingRestriction() != nullptr) {
        ctx.registerErrorMessage(
            "reduce: the unknowns are defined on a finite element space with "
            "throwaway degrees of freedom: only a direct correspondence "
            "between the degrees of freedom is supported") | or_raise;
      }

      const auto omapping = src_md.getElementsMapping(
          ctx, getMesh(dst_fespace), getMesh(src_fespace),
          space.getLocationIdentifier());
      if (isInvalid(omapping)) {
        ctx.registerErrorMessage(
            "reduce: the meshes of the dof function and of the unknowns "
            "cannot be mapped") | or_raise;
      }
      const auto& mapping = *omapping;

      // the cells of the space are the elements of the material: build the
      // map from the index of an element to the index of the matching cell
      std::vector<size_type> cell_of(dst_fespace.GetNE(), -1);
      for (size_type c = 0; c != space.getNumberOfCells(); ++c) {
        cell_of[space.getElementIndex(c)] = c;
      }

      const auto nc_f = f.getNumberOfComponents();
      const auto nc_u = u.n_components;
      const auto n_conf =
          static_cast<size_type>(src_fespace.GetNConformingDofs());
      const auto* const u_data = u.u->GetData();
      const auto u_by_vdim = (u.ordering == mfem::Ordering::byVDIM);

      for (int k = 0; k != mapping.from_indexes.Size(); ++k) {
        // the elements of the mesh of the dof function
        const auto e = mapping.from_indexes[k];
        // the matching elements of the mesh of the unknowns
        const auto ve = mapping.to_indexes[k];
        if (e < 0 || e >= dst_fespace.GetNE()) {
          ctx.registerErrorMessage(
              "reduce: invalid element index (" + std::to_string(e) + ")") |
              or_raise;
        }
        const auto c = cell_of[e];
        if (c < 0) {
          ctx.registerErrorMessage(
              "reduce: the element (" + std::to_string(e) +
              ") of the mesh of the unknowns does not belong to the dof "
              "function") | or_raise;
        }
        // the degrees of freedom of the matching element of the unknowns
        mfem::Array<int> u_dofs;
        src_fespace.GetElementDofs(ve, u_dofs);
        const auto points = space.getCellPoints(c);
        for (size_type p = 0; p != points.size(); ++p) {
          // the degrees of freedom of matching elements are mapped by their
          // local index
          const auto local = dst_fespace.GetLocalDofForDof(points[p]);
          if (local < 0 || local >= u_dofs.Size()) {
            ctx.registerErrorMessage(
                "reduce: unmatched number of degrees of freedom") | or_raise;
          }
          const auto u_dof = u_dofs[local];
          if (u_dof < 0 ||
              static_cast<size_type>(u_dof) >= n_conf) {
            ctx.registerErrorMessage(
                "reduce: the degree of freedom (" +
                std::to_string(u_dof) +
                ") is out of the range of the unknowns") | or_raise;
          }
          auto values = f(c, p);
          for (size_type j = 0; j != nc_f; ++j) {
            const auto idx = u_by_vdim ? u_dof * nc_u + j
                                       : j * n_conf + u_dof;
            values[j] = u_data[idx];
          }
        }
      }
    }  // end of reduce_with_elts_mapping

  }  // namespace

  void declareReduce(py::module_& m) {
    m.def(
        "reduce",
        [](Context& ctx, DOFFunction& f, const UnknownsFunction& u) {
          if (u.fed.describesAParallelComputation() ||
              f.getSpace()
                  .getFiniteElementDiscretization()
                  .describesAParallelComputation()) {
            reportUnsupportedParallelComputations();
          }
          auto or_raise = ctx.getThrowingFailureHandler();

          // the two functions must be defined on the same mesh discretization
          const auto& src_md =
              static_cast<const MeshDiscretization&>(u.fed);
          const auto& dst_md = static_cast<const MeshDiscretization&>(
              f.getSpace().getFiniteElementDiscretization());
          if (src_md != dst_md) {
            ctx.registerErrorMessage(
                "reduce: unmatched mesh discretization") | or_raise;
          }

          const auto nc_f = f.getNumberOfComponents();
          const auto nc_u = u.n_components;
          if (nc_f != nc_u) {
            ctx.registerErrorMessage("reduce: unmatched number of components "
                                     "(" +
                                     std::to_string(nc_f) + " and " +
                                     std::to_string(nc_u) + ")") | or_raise;
          }

          const auto& src_fespace = u.fed.getFiniteElementSpace<false>();
          const auto& dst_fespace =
              f.getSpace()
                  .getFiniteElementDiscretization()
                  .getFiniteElementSpace<false>();

          // the degrees of freedom of the dof function and of the unknowns
          // must be numbered the same way
          if (src_fespace.FEColl() != dst_fespace.FEColl()) {
            ctx.registerErrorMessage(
                "reduce: the dof function and the unknowns are not defined "
                "on the same finite element collection") | or_raise;
          }

          // the unknowns are indexed by true degrees of freedom
          const auto n_conf =
              static_cast<size_type>(src_fespace.GetNConformingDofs());
          const auto u_size = static_cast<size_type>(u.u->Size());
          if (u_size != nc_u * n_conf) {
            ctx.registerErrorMessage(
                "reduce: the size of the unknowns (" + std::to_string(u_size) +
                ") is not consistent with the number of components (" +
                std::to_string(nc_u) + ") and the number of true degrees of "
                "freedom (" + std::to_string(n_conf) + ")") | or_raise;
          }

          if (&getMesh(src_fespace) == &getMesh(dst_fespace)) {
            // the underlying meshes are the same: the points of the dof space
            // index the degrees of freedom of the unknowns
            reduce_on_same_mesh(ctx, f, u);
          } else {
            // the meshes are different meshes of the same mesh discretization
            // (the whole mesh or a submesh of materials or of boundaries):
            // the values are copied element by element
            reduce_with_elts_mapping(ctx, f, u);
          }
        },
        py::arg("ctx"), py::arg("dof_function"), py::arg("unknowns_function"),
        "projects the values of the unknowns on a dof function.\n"
        "\n"
        "The values of the `UnknownsFunction` are mapped onto the points of "
        "the `DOFFunction`, using the same mapping as `assign_values` uses "
        "for partial quadrature functions: no interpolation is performed. "
        "Both functions must be defined on the same mesh discretization and "
        "have the same number of components. If the underlying meshes are "
        "the same, the values are gathered from the degrees of freedom of "
        "the unknowns; if they are defined on different meshes of the mesh "
        "discretization (the whole mesh or a submesh of materials or of "
        "boundaries), the values are copied element by element using the "
        "elements mapping of the mesh discretization.\n"
        "\n"
        "The dof function is modified in place; the unknowns are left "
        "untouched.");
  }  // end of declareReduce

}  // end of namespace mfem_mgis::python