/*!
 * \file   MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx
 * \brief  This file declares the `AccelerationAlgorithm` class and the
 * acceleration algorithm factory.
 * \author Thomas Helfer
 * \date   15/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_ACCELERATIONALGORITHM_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_ACCELERATIONALGORITHM_HXX

#include <memory>
#include <string>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "mfem.hpp"

namespace mfem_mgis {

/*!
 * \brief base class of the fixed-point acceleration algorithms.
 *
 * An acceleration algorithm speeds up the convergence of a fixed-point
 * iteration: given the sequence of the iterates produced by the plain
 * iteration, it extrapolates toward the fixed point, cutting the number of
 * iterations. The canonical application is the outer Uzawa iteration resolving
 * the lagged contact reaction of a friction constraint, but the interface is
 * generic: the accelerated quantity is any vector of the iteration state, and
 * the algorithm can be attached to any fixed-point loop (iterative coupling
 * schemes, nested contact resolutions, ...).
 *
 * The fixed-point iteration is driven by two calls: `reset`, called once at
 * the beginning of each resolution (e.g. each time step), and `execute`,
 * called once per fixed-point update. Given the current iterate `lambda` and
 * the value `lambda_new` of the fixed-point map at `lambda`, `execute`
 * produces the accelerated iterate `lambda_acc` for the next update; it is
 * set to `lambda_new` when the iteration is not accelerated (before the
 * trigger iteration or when the extrapolation is degenerate).
 *
 * The accelerated iterate is an iteration parameter: depending on the
 * algorithm it may lie outside the physical set the plain iterate belongs to
 * (e.g. outside the Coulomb cone for a contact reaction); the projection of
 * the next fixed-point update brings it back.
 *
 * The algorithms are ported from the acceleration algorithms of the TFEL
 * mtest program. The implementations reading their parameters from a parameter
 * dictionary interpret the following optional keys, which the caller is
 * responsible for validating:
 *
 * - `AccelerationTrigger`: the one-based update index from which the
 *   acceleration is active (positive integer, algorithm dependent minimum);
 * - `AccelerationPeriod`: the period of the acceleration for the algorithms
 *   applying it periodically (positive integer);
 * - `AccelerationEpsilon`: the scale of the underlying iteration tolerance
 *   entering the degeneracy guards of the extrapolation formulas (strictly
 *   positive real, 1 by default);
 * - `AndersonMethodOrder` and `AndersonAlternance`: the method order and the
 *   alternance order of the Anderson algorithms.
 *
 * \see CrossSecantAcceleration and UAndersonAcceleration
 */
struct AccelerationAlgorithm {
  virtual ~AccelerationAlgorithm() = default;
  /*!
   * \brief the name of the acceleration algorithm
   * \return the name
   */
  [[nodiscard]] virtual std::string get_name() const = 0;
  /*!
   * \brief reset the iteration history: this is called at the beginning of
   * each resolution, the fixed-point iteration being restarted from the warm
   * started iterate. Some algorithms deliberately keep their history across
   * the resolution boundaries when the iterate carries a physical history
   */
  virtual void reset() noexcept = 0;
  /*!
   * \brief advance the accelerated fixed-point iteration by one update
   * \param[in] lambda: the current iterate, i.e. the fixed-point variable the
   * update was run with
   * \param[in] lambda_new: the updated iterate, i.e. the value of the
   * fixed-point map at `lambda`
   * \param[out] lambda_acc: the accelerated iterate for the next update; it
   * is set to `lambda_new` when the iteration is not accelerated
   * \param[in] iter: the one-based index of the update within the resolution
   */
  virtual void execute(const mfem::Vector& lambda,
                       const mfem::Vector& lambda_new,
                       mfem::Vector& lambda_acc,
                       size_type iter) = 0;
};

/*!
 * \brief create the acceleration algorithm selected by `name`
 * \param[in] name: the name of the acceleration algorithm: `None`,
 * `CrossSecant`, `UAnderson`, `Steffensen`, `Secant`, `AlternateSecant`,
 * `Alternate2Delta`, `AlternateDelta2`, `CrossedDelta2`, `Crossed2Delta`,
 * `IronsTuck` or `Castem`; any other value (e.g. `None`) yields a null
 * pointer, i.e. no acceleration
 * \param[in] model_parameters: the parameters of the model owning the
 * fixed-point iteration, from which the algorithm reads its own optional
 * parameters (e.g. the acceleration trigger); the caller is responsible for
 * validating them
 * \return the acceleration algorithm, null when no acceleration is selected
 */
std::unique_ptr<AccelerationAlgorithm> make_acceleration_algorithm(
    const std::string& name, const Parameters& model_parameters);

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_ACCELERATIONALGORITHM_HXX */