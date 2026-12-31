/*!
 * \file   src/ImposedDirichletBoundaryConditionAtClosestNode.cxx
 * \brief  This file implements the
 * `ImposedDirichletBoundaryConditionAtClosestNode` class
 * \author Thomas Helfer
 * \date   31/03/2022
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifdef MFEM_MGIS_DEBUG
#include <iostream>
#endif /* MFEM_MGIS_DEBUG */

#include <optional>
#include <utility>
#include "MGIS/ErrorBacktrace.hxx"
#include "mfem/mesh/mesh.hpp"
#include "mfem/fem/fespace.hpp"
#include "mfem/fem/gridfunc.hpp"
#ifdef MFEM_USE_MPI
#include <mfem/mesh/pmesh.hpp>
#include <mfem/fem/pfespace.hpp>
#include <mfem/fem/pgridfunc.hpp>
#endif /* MFEM_USE_MPI */
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/BoundaryConditions/ImposedDirichletBoundaryConditionAtClosestNode.hxx"

namespace mfem_mgis {

  template <std::size_t space_dimension, bool parallel>
  static std::optional<size_type> getDegreeOfFreedomForClosestNode(
      FiniteElementSpace<parallel>& fes,
      const Mesh<parallel>& mesh,
      std::array<real, space_dimension> pt,
      const size_type c) {
    const auto dim = mesh.Dimension();
    if (dim != space_dimension) {
      raise(
          "getDegreeOfFreedomForClosestNode: "
          "unmatched space dimension");
    }
    GridFunction<parallel> nodes(&fes);
    mesh.GetNodes(nodes);
    const auto bynodes = fes.GetOrdering() == mfem::Ordering::byNODES;
    const auto size = nodes.Size() / dim;
    auto index = [bynodes, size](const size_type i,
                                 const size_type j) -> size_type {
      if (bynodes) {
        return i + j * size;
      }
      return i * space_dimension + j;
    };
    // Traversal of all nodes to detect the closest vertice
    auto min_distance = std::numeric_limits<real>::max();
    // global dof id associated with the closest vertice
    auto local_dof_id = size_type{};
#ifdef MFEM_USE_MPI
    auto global_dof_id = HYPRE_BigInt{};
#endif /* MFEM_USE_MPI */
       // local dof id associated with the closest vertice, if handled by the
       // current process
#ifdef MFEM_MGIS_DEBUG
    auto i_min = size_type{};
    auto pt_min = std::array<real, space_dimension>{};
    auto print_node_position = [&pt_min, &i_min](const size_type id) {
      std::cout << "dof " << id << ", node " << i_min << " position:";
      for (size_type j = 0; j < space_dimension; ++j) {
        std::cout << " " << pt_min[j];
      }
      std::cout << '\n';
    };
#endif /* MFEM_MGIS_DEBUG */
    auto dof_id = std::optional<size_type>{};
    if (size == 0) {
      if constexpr (!parallel) {
        // honestly, don't know if this case may happen.
        // does not harm
        return dof_id;
      }
    }
    for (size_type i = 0; i != size; ++i) {
      auto d2 = real{};
      for (size_type j = 0; j < space_dimension; ++j) {
        const auto pc = nodes[index(i, j)];
        d2 += (pc - pt[j]) * (pc - pt[j]);
      }
      const auto d = std::sqrt(d2);
      if (d < min_distance) {
        if constexpr (parallel) {
          local_dof_id = fes.GetLocalTDofNumber(index(i, c));
#ifdef MFEM_USE_MPI
          global_dof_id = fes.GetGlobalTDofNumber(index(i, c));
#endif /* MFEM_USE_MPI */
        } else {
          local_dof_id = index(i, c);
        }
#ifdef MFEM_MGIS_DEBUG
        i_min = i;
        for (size_type j = 0; j < space_dimension; ++j) {
          pt_min[j] = nodes[index(i, j)];
        }
#endif /* MFEM_MGIS_DEBUG */
        min_distance = d;
      }
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      static_assert(std::is_same_v<size_type, int>, "invalid integer types");
      int nbranks, myrank;
      MPI_Comm_size(mesh.GetComm(), &nbranks);
      MPI_Comm_rank(mesh.GetComm(), &myrank);
      std::vector<double> d_min_buffer(nbranks, -1);
      std::vector<HYPRE_BigInt> global_dof_id_buffer(nbranks, -1);
      double d_min = min_distance;
      // gathering all minimum values and global ides overs all processes
      MPI_Allgather(&d_min, 1, MPI_DOUBLE, d_min_buffer.data(), 1, MPI_DOUBLE,
                    mesh.GetComm());
      MPI_Allgather(&global_dof_id, 1, HYPRE_MPI_BIG_INT,
                    global_dof_id_buffer.data(), 1, HYPRE_MPI_BIG_INT,
                    mesh.GetComm());
#ifdef MFEM_MGIS_DEBUG
      if (myrank == 0) {
        std::cout << "minimal distance per proc:";
        for (const auto& d : d_min_buffer) {
          std::cout << " " << d;
        }
        std::cout << '\n';
      }
#endif /* MFEM_MGIS_DEBUG */
      // locate the minimum among the mimum values
      auto result = std::min_element(d_min_buffer.begin(), d_min_buffer.end());
      // locate on which process we have the minimum
      const auto target_pid = result - d_min_buffer.begin();
      if (global_dof_id == global_dof_id_buffer[target_pid]) {
        dof_id = local_dof_id;
      }
#ifdef MFEM_MGIS_DEBUG
      if (target_pid == myrank) {
        std::cout << "target_pid: " << target_pid << '\n';
        print_node_position(*dof_id);
      }
#endif /* MFEM_MGIS_DEBUG */
    } else {
      dof_id = local_dof_id;
#ifdef MFEM_MGIS_DEBUG
      print_node_position(*dof_id);
#endif /* MFEM_MGIS_DEBUG */
    }
#else /* MFEM_USE_MPI */
    dof_id = local_dof_id;
#ifdef MFEM_MGIS_DEBUG
    print_node_position(*dof_id);
#endif /* MFEM_MGIS_DEBUG */
#endif /* MFEM_USE_MPI */
    if (*dof_id == -1) {
      dof_id.reset();
    }
    return dof_id;
  }  // end of getDegreeOfFreedomForClosestNode

  template <std::size_t space_dimension>
  static std::optional<size_type> getDegreeOfFreedomForClosestNode(
      FiniteElementDiscretization fed,  // take by copy
      const std::array<real, space_dimension> pt,
      const size_type c) {
    if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      auto& fes = fed.getFiniteElementSpace<true>();
      const auto& mesh = fed.getMesh<true>();
      return getDegreeOfFreedomForClosestNode<space_dimension, true>(fes, mesh,
                                                                     pt, c);
#else
      raise(
          "getDegreeOfFreedomForClosestNode: "
          "unsupported parallel computations");
#endif
    }
    auto& fes = fed.getFiniteElementSpace<false>();
    const auto& mesh = fed.getMesh<false>();
    return getDegreeOfFreedomForClosestNode<space_dimension, false>(fes, mesh,
                                                                    pt, c);
  }  // end of getDegreeOfFreedomForClosestNode

  ImposedDirichletBoundaryConditionAtClosestNode::
      ImposedDirichletBoundaryConditionAtClosestNode(
          const FiniteElementDiscretization& fed,
          const std::array<real, 2u> pt,
          const size_type c)
      : DirichletBoundaryConditionBase(fed, {}, c),
        ufct([](const real) noexcept { return 0; }),
        dof(getDegreeOfFreedomForClosestNode<2u>(fed, pt, c)) {
  }  // end of  ImposedDirichletBoundaryConditionAtClosestNode

  ImposedDirichletBoundaryConditionAtClosestNode::
      ImposedDirichletBoundaryConditionAtClosestNode(
          const FiniteElementDiscretization& fed,
          const std::array<real, 2u> pt,
          const size_type c,
          std::function<real(const real)> uvalues)
      : DirichletBoundaryConditionBase(fed, {}, c),
        ufct(uvalues),
        dof(getDegreeOfFreedomForClosestNode<2u>(fed, pt, c)) {
  }  // end of  ImposedDirichletBoundaryConditionAtClosestNode

  ImposedDirichletBoundaryConditionAtClosestNode::
      ImposedDirichletBoundaryConditionAtClosestNode(
          const FiniteElementDiscretization& fed,
          const std::array<real, 3u> pt,
          const size_type c)
      : DirichletBoundaryConditionBase(fed, {}, c),
        ufct([](const real) noexcept { return 0; }),
        dof(getDegreeOfFreedomForClosestNode<3u>(fed, pt, c)) {
  }  // end of  ImposedDirichletBoundaryConditionAtClosestNode

  ImposedDirichletBoundaryConditionAtClosestNode::
      ImposedDirichletBoundaryConditionAtClosestNode(
          const FiniteElementDiscretization& fed,
          const std::array<real, 3u> pt,
          const size_type c,
          std::function<real(const real)> uvalues)
      : DirichletBoundaryConditionBase(fed, {}, c),
        ufct(uvalues),
        dof(getDegreeOfFreedomForClosestNode<3u>(fed, pt, c)) {
  }  // end of  ImposedDirichletBoundaryConditionAtClosestNode

  std::vector<size_type>
  ImposedDirichletBoundaryConditionAtClosestNode::getHandledDegreesOfFreedom()
      const {
    if (isInvalid(this->dof)) {
      return {};
    }
    return {*(this->dof)};
  }  // end of getHandledDegreesOfFreedom

  [[nodiscard]] bool
  ImposedDirichletBoundaryConditionAtClosestNode::updateImposedValues(
      Context& ctx, mfem::Vector& u, const real t) const noexcept {
    if (isInvalid(this->dof)) {
      return true;
    }
    // The user-provided function may throw exceptions: they are caught and
    // reported through the context
    try {
      u[*(this->dof)] = this->ufct(t);
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
    return true;
  }  // end of updateImposedValues

  [[nodiscard]] bool
  ImposedDirichletBoundaryConditionAtClosestNode::setImposedValuesIncrements(
      Context& ctx,
      mfem::Vector& du,
      const real ti,
      const real te,
      const real f) const noexcept {
    if (isInvalid(this->dof)) {
      return true;
    }
    // The user-provided function may throw exceptions: they are caught and
    // reported through the context
    try {
      du[*(this->dof)] = f * (this->ufct(te) - this->ufct(ti));
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
    return true;
  }  // end of setImposedValuesIncrements

  OptionalReference<const LoadingEvolutionManager>
  ImposedDirichletBoundaryConditionAtClosestNode::getLoadingEvolutionManager()
      const noexcept {
    return nullptr;
  }  // end of getLoadingEvolutionManager

  ImposedDirichletBoundaryConditionAtClosestNode::
      ~ImposedDirichletBoundaryConditionAtClosestNode() = default;

}  // end of namespace mfem_mgis
