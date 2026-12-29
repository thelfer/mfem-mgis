/*!
 * \file   MFEMMGIS/NonLinearSolvers/NewtonSolverBase.hxx
 * \brief  This file declares the `NewtonSolverBase` class
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_NEWTONSOLVERBASE_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_NEWTONSOLVERBASE_HXX

#include <vector>
#include <optional>
#include <functional>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/NonLinearSolvers/NonLinearSolverBase.hxx"

namespace mfem_mgis {

  // forward declaration
  template <bool parallel>
  struct NonLinearEvolutionProblemImplementation;

  /*!
   * \brief base class for the Newton-type nonlinear solvers
   *
   * This class holds the Newton iteration loop: at each iteration the
   * residual is computed through `computeResidual`, the convergence
   * criteria are checked, the correction is computed through
   * `computeNewtonCorrection`, which requires the jacobian of the problem
   * through `getJacobian`, and the estimate of the unknowns is updated,
   * the amplitude of the correction being reduced in case of integration
   * failure. Solvers which do not require the jacobian of the problem,
   * like Broyden-type solvers, inherit from `NonLinearSolverBase` and
   * implement their own iteration loop instead.
   *
   * \see NonLinearSolverBase, UnconstrainedNewtonSolver,
   * ConstrainedNewtonSolver
   */
  struct MFEM_MGIS_EXPORT NewtonSolverBase : public NonLinearSolverBase {
#ifdef MFEM_USE_MPI
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    NewtonSolverBase(NonLinearEvolutionProblemImplementation<true>& p);
#endif /* MFEM_USE_MPI */
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    NewtonSolverBase(NonLinearEvolutionProblemImplementation<false>& p);
    /*!
     * \brief solve the non linear problem
     * \param[in] b: right hand side, unused
     * \param[in, out] x: initial guess, then solution
     */
    void Mult(const mfem::Vector& b, mfem::Vector& x) const override;
    //! \brief destructor
    ~NewtonSolverBase() override;

   protected:
    /*!
     * \brief compute the correction associated with the given residual
     * \param[out] c: opposite of the Newton correction
     * \param[in] r: residual
     * \param[in] u: current estimate of the unknowns
     * \return true on success
     * \note the default implementation solves the linear system
     * `J c = r`, where `J` is the jacobian of the problem, with the linear
     * solver set in the problem
     */
    virtual bool computeNewtonCorrection(mfem::Vector& c,
                                         const mfem::Vector& r,
                                         const mfem::Vector& u) const noexcept;
    //! \return the linear solver used to compute the Newton correction
    [[nodiscard]] virtual LinearSolver& getCorrectionLinearSolver()
        const noexcept;
    /*!
     * \return the smallest meaningful value of the reference norm of the
     * residual: the relative tolerance multiplied by this value is the norm of
     * the round-off errors on the residual at the current estimate
     * \note the default implementation returns zero
     */
    [[nodiscard]] virtual real getMinimalReferenceNorm() const noexcept;
    /*!
     * \brief post-process the updated estimate of the unknowns, e.g. to
     * accelerate a fixed-point sequence
     * \param[in, out] x: the updated estimate, i.e. the value of the iteration
     * map at the previous estimate: the previous estimate being `x_previous`,
     * the correction `c` and the update `x = x_previous - c`, on output it is
     * the estimate at which the residual is evaluated at the next iteration
     * \param[in] c: the correction computed at the previous estimate
     * \param[in] update: the one-based index of the fixed-point update within
     * the resolution
     * \return true on success
     * \note the default implementation does nothing: the residual is evaluated
     * at the updated estimate. The hook is called after the update and before
     * the integration trial of the updated estimate, so a processed estimate
     * is integrated like any other one, the amplitude of the correction being
     * reduced in case of integration failure. It is the extension point of the
     * fixed-point acceleration of the solvers whose iteration map is a
     * fixed-point iteration, e.g. the chord iteration of a Newton solver with
     * a frozen tangent, see `ConstrainedNewtonSolver` and issue #594
     * \see AccelerationAlgorithm
     */
    virtual bool postProcessUnknownsEstimate(mfem::Vector& x,
                                             const mfem::Vector& c,
                                             size_type update) const noexcept;
  };  // end of struct NewtonSolverBase

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_NEWTONSOLVERBASE_HXX */
