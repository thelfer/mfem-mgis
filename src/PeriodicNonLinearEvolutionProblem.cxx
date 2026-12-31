/*!
 * \file   src/PeriodicNonLinearEvolutionProblem.cxx
 * \brief  This file implements the `PeriodicNonLinearEvolutionProblem` class
 * \author Thomas Helfer
 * \date   10/03/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include <memory>
#include <tuple>
#include <vector>
#include "MGIS/ErrorBacktrace.hxx"
#include "MGIS/Raise.hxx"
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/BoundaryConditions/AbstractBoundaryCondition.hxx"
#include "MFEMMGIS/Loading/LoadingEvolutionFactory.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/PeriodicNonLinearEvolutionProblem.hxx"

namespace mfem_mgis {

  real getNodesDistance(const mfem::GridFunction& nodes,
                        const bool reorder_space,
                        const size_t dim,
                        const int index,
                        const int size,
                        const std::span<const real>& corner1,
                        const std::span<const real>& corner2) {
    auto coord = std::array<real, 3>{};  // coordinates of a node
    real dist = 0.;
    for (int j = 0; j < dim; ++j) {
      if (reorder_space)
        coord[j] = (nodes)[j * size + index];
      else
        coord[j] = (nodes)[index * dim + j];
      real dist1 = (coord[j] - corner1[j]) * (coord[j] - corner1[j]);
      real dist2 = (coord[j] - corner2[j]) * (coord[j] - corner2[j]);
      dist += std::min(dist1, dist2);
    }
    return (dist);
  }

  /*!
   * \return the threshold on the squared distance to a corner, relative to
   * the size of the cell, so that it does not depend on the unit of the mesh
   * \param[in] dim: space dimension
   * \param[in] corner1: first corner of the cell
   * \param[in] corner2: second corner of the cell
   */
  static real getCornerDistanceThreshold(const size_t dim,
                                         const std::span<const real>& corner1,
                                         const std::span<const real>& corner2) {
    auto l2 = real{};
    for (size_t j = 0; j < dim; ++j) {
      l2 += (corner2[j] - corner1[j]) * (corner2[j] - corner1[j]);
    }
    return 1.e-12 * l2;
  }

#ifdef MFEM_USE_MPI

  void setPeriodicBoundaryConditions(
      Context& ctx,
      NonLinearEvolutionProblemImplementation<true>& p,
      const std::span<const real>& corner1,
      const std::span<const real>& corner2) {
    CatchTimeSection(ctx, "PeriodicNonLinEvPB::set_bc");
    const FiniteElementSpace<true>& fes = p.getFiniteElementSpace();
    const auto* const mesh = p.getFiniteElementSpace().GetMesh();
    const auto dim = mesh->Dimension();
    mfem::Array<int> ess_tdof_list;
    ess_tdof_list.SetSize(0);
    mfem::GridFunction nodes(&p.getFiniteElementSpace());
    int found = 0;
    bool bynodes = fes.GetOrdering() == mfem::Ordering::byNODES;
    mesh->GetNodes(nodes);
    const auto size = nodes.Size() / dim;

    // Traversal of all dofs to detect which one is the corner
    const auto eps = getCornerDistanceThreshold(dim, corner1, corner2);
    for (int i = 0; i < size; ++i) {
      real dist =
          getNodesDistance(nodes, bynodes, dim, i, size, corner1, corner2);
      // If distance is close to zero, we have our reference point
      if (dist < eps) {
        for (int j = 0; j < dim; ++j) {
          int id_unk;
          if (bynodes) {
            id_unk = p.getFiniteElementSpace().GetLocalTDofNumber(j * size + i);
          } else {
            id_unk = p.getFiniteElementSpace().GetLocalTDofNumber(i * dim + j);
          }
          if (id_unk >= 0) {
            found = 1;
            ess_tdof_list.Append(id_unk);
          }
        }
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, &found, 1, MPI_INT, MPI_MAX,
                  getMPICommunicator(p));

    MFEM_VERIFY(found, "Corner point was not found");
    p.SetEssentialTrueDofs(ess_tdof_list);
  }  // end of setPeriodicBoundaryConditions

  void setPeriodicBoundaryConditions(
      Context& ctx,
      NonLinearEvolutionProblemImplementation<true>& p,
      const mfem_mgis::BoundaryConditionType bct) {
    CatchTimeSection(ctx, "PeriodicNonLinEvPB::set_bc");
    const FiniteElementSpace<true>& fes = p.getFiniteElementSpace();
    const auto* const mesh = p.getFiniteElementSpace().GetMesh();
    const auto dim = mesh->Dimension();
    mfem::Array<int> ess_tdof_list;
    ess_tdof_list.SetSize(0);
    mfem::GridFunction nodes(&p.getFiniteElementSpace());
    int found = 0;
    bool bynodes = fes.GetOrdering() == mfem::Ordering::byNODES;
    mesh->GetNodes(nodes);
    const auto size = nodes.Size() / dim;

    // Initialize reference values to largest possible numbers
    auto refcoord = std::array<real, 3>{};
    auto id_unk = std::array<int, 3>{};
    for (int j = 0; j < dim; ++j) {
      refcoord[j] = std::numeric_limits<double>::max();
      id_unk[j] = -1;
    }
    // Traversal of all dofs to detect which one is minimal in X, Y or Z
    // direction depending on the `bct` variable.
    for (int i = 0; i < size; ++i) {
      auto curcoord = std::array<real, 3>{};
      for (int j = 0; j < dim; ++j) {
        if (bynodes)
          curcoord[j] = (nodes)[j * size + i];
        else
          curcoord[j] = (nodes)[i * dim + j];
      }

      // ghost dof, owned by another process
      const auto vdof = bynodes ? i : i * dim;
      if (p.getFiniteElementSpace().GetLocalTDofNumber(vdof) == -1) {
        continue;
      }

      if (((bct == BoundaryConditionType::FIX_XMIN) && (curcoord[0] < refcoord[0])) ||
          ((bct == BoundaryConditionType::FIX_YMIN) && (curcoord[1] < refcoord[1])) ||
          ((bct == BoundaryConditionType::FIX_ZMIN) && (curcoord[2] < refcoord[2]))) {
        for (int j = 0; j < dim; ++j) {
          refcoord[j] = curcoord[j];
          if (bynodes) {
            id_unk[j] =
                p.getFiniteElementSpace().GetLocalTDofNumber(j * size + i);
          } else {
            id_unk[j] =
                p.getFiniteElementSpace().GetLocalTDofNumber(i * dim + j);
          }
        }
      }
    }
    // MPI communications to identify where is the minimum among all processes
    {
      int nbranks, myrank;
      MPI_Comm_size(getMPICommunicator(p), &nbranks);
      MPI_Comm_rank(getMPICommunicator(p), &myrank);
      std::vector<double> recv_buf(nbranks, -1);
      double mymin = -1;
      if (bct == BoundaryConditionType::FIX_XMIN) mymin = refcoord[0];
      if (bct == BoundaryConditionType::FIX_YMIN) mymin = refcoord[1];
      if (bct == BoundaryConditionType::FIX_ZMIN) mymin = refcoord[2];
      // gathering all minimum values overs all processes
      MPI_Allgather(&mymin, 1, MPI_DOUBLE, recv_buf.data(), 1, MPI_DOUBLE,
                    getMPICommunicator(p));
      // locate the minimum among the mimum values
      auto result = std::min_element(recv_buf.begin(), recv_buf.end());
      // locate on which process we have the minimum
      int target_pid = result - recv_buf.begin();
      // if the min value belongs to my process, I register the associated
      // unknowns
      if (target_pid == myrank) {
        for (int j = 0; j < dim; ++j) {
          ess_tdof_list.Append(id_unk[j]);
          MFEM_VERIFY(id_unk[j] != -1,
                      "Not able to define proper periodic boundary conditions, "
                      "this point is not defined for this mpi process");
        }
        found = 1;
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, &found, 1, MPI_INT, MPI_SUM,
                  getMPICommunicator(p));

    MFEM_VERIFY(found == 1,
                "Not able to define proper periodic boundary conditions");
    p.SetEssentialTrueDofs(ess_tdof_list);
  }  // end of setPeriodicBoundaryConditions
#endif /* MFEM_USE_MPI */

  void setPeriodicBoundaryConditions(
      Context& ctx,
      NonLinearEvolutionProblemImplementation<false>& p,
      const std::span<const real>& corner1,
      const std::span<const real>& corner2) {
    CatchTimeSection(ctx, "PeriodicNonLinEvPB::set_bc");
    const FiniteElementSpace<false>& fes = p.getFiniteElementSpace();
    const auto* const mesh = p.getFiniteElementSpace().GetMesh();
    const auto dim = mesh->Dimension();
    mfem::Array<int> ess_tdof_list;
    ess_tdof_list.SetSize(0);
    mfem::GridFunction nodes(&p.getFiniteElementSpace());
    int found = 0;
    bool bynodes = fes.GetOrdering() == mfem::Ordering::byNODES;
    mesh->GetNodes(nodes);
    const auto size = nodes.Size() / dim;
    // Traversal of all dofs to detect which one is the corner
    const auto eps = getCornerDistanceThreshold(dim, corner1, corner2);
    for (int i = 0; i < size; ++i) {
      real dist =
          getNodesDistance(nodes, bynodes, dim, i, size, corner1, corner2);
      // If distance is close to zero, we have our reference point
      if (dist < eps) {
        for (int j = 0; j < dim; ++j) {
          int id_unk;
          if (bynodes) {
            id_unk = (j * size + i);
          } else {
            id_unk = (i * dim + j);
          }
          if (id_unk >= 0) {
            found = 1;
            ess_tdof_list.Append(id_unk);
          }
        }
      }
    }

    MFEM_VERIFY(found, "Corner point was not found");
    p.SetEssentialTrueDofs(ess_tdof_list);
  }  // end of setPeriodicBoundaryConditions

  void setPeriodicBoundaryConditions(
      Context& ctx,
      NonLinearEvolutionProblemImplementation<false>& p,
      const mfem_mgis::BoundaryConditionType bct) {
    CatchTimeSection(ctx, "PeriodicNonLinEvPB::set_bc");
    const FiniteElementSpace<false>& fes = p.getFiniteElementSpace();
    const auto* const mesh = p.getFiniteElementSpace().GetMesh();
    const auto dim = mesh->Dimension();
    mfem::Array<int> ess_tdof_list;
    ess_tdof_list.SetSize(0);
    mfem::GridFunction nodes(&p.getFiniteElementSpace());
    int found = 0;
    bool bynodes = fes.GetOrdering() == mfem::Ordering::byNODES;
    mesh->GetNodes(nodes);
    const auto size = nodes.Size() / dim;

    // Initialize reference values to largest possible numbers
    auto refcoord = std::array<real, 3>{};
    auto id_unk = std::array<int, 3>{};
    for (int j = 0; j < dim; ++j) {
      refcoord[j] = std::numeric_limits<double>::max();
      id_unk[j] = -1;
    }

    // Traversal of all dofs to detect which one is minimal in X, Y or Z
    // direction depending on the `bct` variable.
    for (int i = 0; i < size; ++i) {
      auto curcoord = std::array<real, 3>{};
      for (int j = 0; j < dim; ++j) {
        if (bynodes)
          curcoord[j] = (nodes)[j * size + i];
        else
          curcoord[j] = (nodes)[i * dim + j];
      }
      if (((bct == BoundaryConditionType::FIX_XMIN) && (curcoord[0] < refcoord[0])) ||
          ((bct == BoundaryConditionType::FIX_YMIN) && (curcoord[1] < refcoord[1])) ||
          ((bct == BoundaryConditionType::FIX_ZMIN) && (curcoord[2] < refcoord[2]))) {
        for (int j = 0; j < dim; ++j) {
          found = 1;
          refcoord[j] = curcoord[j];
          if (bynodes) {
            id_unk[j] = (j * size + i);
          } else {
            id_unk[j] = (i * dim + j);
          }
        }
      }
    }
    MFEM_VERIFY(found == 1,
                "Not able to define proper periodic boundary conditions");
    for (int j = 0; j < dim; ++j) {
      ess_tdof_list.Append(id_unk[j]);
    }
    p.SetEssentialTrueDofs(ess_tdof_list);
  }  // end of setPeriodicBoundaryConditions

  PeriodicNonLinearEvolutionProblem::PeriodicNonLinearEvolutionProblem(
      mgis::Context& ctx,
      const FiniteElementDiscretization& fed,
      const std::span<const real>& corner1,
      const std::span<const real>& corner2)
      : NonLinearEvolutionProblem(
            ctx, fed, mgis::behaviour::Hypothesis::TRIDIMENSIONAL) {
    CatchTimeSection(ctx, "PeriodicNonLinEvPB::constructor_with_corners");
    if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      setPeriodicBoundaryConditions(ctx, this->getImplementation<true>(),
                                    corner1, corner2);
#else
      raise(
          "NonLinearEvolutionProblem::NonLinearEvolutionProblem: "
          "unsupported parallel computations");
#endif
    } else {
      setPeriodicBoundaryConditions(ctx, this->getImplementation<false>(),
                                    corner1, corner2);
    }
  }  // end of PeriodicNonLinearEvolutionProblem

  PeriodicNonLinearEvolutionProblem::PeriodicNonLinearEvolutionProblem(
      mgis::Context& ctx,
      const FiniteElementDiscretization& fed,
      const mfem_mgis::BoundaryConditionType bct)
      : NonLinearEvolutionProblem(
            ctx, fed, mgis::behaviour::Hypothesis::TRIDIMENSIONAL) {
    CatchTimeSection(ctx, "PeriodicNonLinEvPB::constructor_with_bct");
    if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      setPeriodicBoundaryConditions(ctx, this->getImplementation<true>(), bct);
#else
      raise(
          "NonLinearEvolutionProblem::NonLinearEvolutionProblem: "
          "unsupported parallel computations");
#endif
    } else {
      setPeriodicBoundaryConditions(ctx, this->getImplementation<false>(), bct);
    }
  }  // end of PeriodicNonLinearEvolutionProblem

  bool PeriodicNonLinearEvolutionProblem::addBoundaryCondition(
      Context& ctx, std::unique_ptr<AbstractBoundaryCondition> f) noexcept {
    return NonLinearEvolutionProblem::addBoundaryCondition(ctx, std::move(f));
  }  // end of addBoundaryCondition

  bool PeriodicNonLinearEvolutionProblem::addBoundaryCondition(
      Context& ctx,
      std::unique_ptr<AbstractDirichletBoundaryCondition>) noexcept {
    return ctx.registerErrorMessage(
        "PeriodicNonLinearEvolutionProblem::addBoundaryCondition: "
        "invalid call");
  }  // end of addBoundaryCondition

  void PeriodicNonLinearEvolutionProblem::setMacroscopicGradientsEvolution(
      const std::function<std::vector<real>(const real)>& ev) {
    this->macroscopic_gradients_evolution = ev;
    this->macroscopic_gradients_evolutions.clear();
  }  // end of setMacroscopicGradientsEvolution

  bool PeriodicNonLinearEvolutionProblem::setMacroscopicGradientsEvolution(
      Context& ctx, const std::vector<Parameter>& evolutions) noexcept {
    if (evolutions.empty()) {
      return ctx.registerErrorMessage(
          "PeriodicNonLinearEvolutionProblem::"
          "setMacroscopicGradientsEvolution: the list of loading evolutions "
          "shall not be empty");
    }
    auto parsed = std::vector<std::shared_ptr<AbstractLoadingEvolution>>{};
    parsed.reserve(evolutions.size());
    for (const auto& p : evolutions) {
      // each entry is parsed as a loading evolution
      auto loading = makeLoadingEvolution(ctx, p);
      if (isInvalid(loading)) {
        return false;
      }
      parsed.push_back(std::move(loading));
    }
    this->macroscopic_gradients_evolutions = std::move(parsed);
    this->macroscopic_gradients_evolution = {};
    return true;
  }  // end of setMacroscopicGradientsEvolution

  std::optional<std::vector<real>>
  PeriodicNonLinearEvolutionProblem::getMacroscopicGradients(
      Context& ctx, const real t, const real dt) const noexcept {
    if (this->macroscopic_gradients_evolution) {
      // the evolution is a user provided function: it may throw, in which
      // case the exception is registered in the context
      try {
        return this->macroscopic_gradients_evolution(t + dt);
      } catch (...) {
        std::ignore = registerExceptionInErrorBacktrace(ctx);
        return {};
      }
    }
    if (this->macroscopic_gradients_evolutions.empty()) {
      return ctx.registerErrorMessage(
          "PeriodicNonLinearEvolutionProblem::getMacroscopicGradients: "
          "the evolution of the macroscopic gradients has not been set");
    }
    auto values = std::vector<real>{};
    values.reserve(this->macroscopic_gradients_evolutions.size());
    for (const auto& loading : this->macroscopic_gradients_evolutions) {
      // the errors are registered in the context by getValue
      const auto ovalue = loading->getValue(ctx, t + dt);
      if (isInvalid(ovalue)) {
        return {};
      }
      values.push_back(*ovalue);
    }
    return values;
  }  // end of getMacroscopicGradients

  bool PeriodicNonLinearEvolutionProblem::setup(Context& ctx,
                                                const real t,
                                                const real dt) noexcept {
    if (!NonLinearEvolutionProblem::setup(ctx, t, dt)) {
      return false;
    }
    auto& impl = dynamic_cast<NonLinearEvolutionProblemImplementationBase&>(
        *(this->pimpl));
    const auto ovalues = this->getMacroscopicGradients(ctx, t, dt);
    if (isInvalid(ovalues)) {
      return false;
    }
    try {
      // this method throws if the number of components is not the one expected
      // by the behaviours
      impl.setMacroscopicGradients(*ovalues);
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
    return true;
  }  // end of setup

  PeriodicNonLinearEvolutionProblem::~PeriodicNonLinearEvolutionProblem() =
      default;

}  // end of namespace mfem_mgis
