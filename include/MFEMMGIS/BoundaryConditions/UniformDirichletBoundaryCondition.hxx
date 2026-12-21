/*!
 * \file\1include/MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx
 * \brief  This file declares the `UniformDirichletBoundaryCondition` class
 * \author Thomas Helfer
 * \date   18/03/2021
 */

#ifndef LIB_MFEM_MGIS_BOUNDARYCONDITIONS_UNIFORMDIRICHLETBOUNDARYCONDITION_HXX
#define LIB_MFEM_MGIS_BOUNDARYCONDITIONS_UNIFORMDIRICHLETBOUNDARYCONDITION_HXX

#include <functional>
#include <memory>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/BoundaryConditions/DirichletBoundaryConditionBase.hxx"

namespace mfem_mgis {

  // forwar declaration
  struct AbstractLoadingEvolution;
  struct AbstractNonLinearEvolutionProblem;
  struct Parameters;

  /*!
   * \brief class used to simplify the definition of Dirichlet boundary
   * conditions.
   */
  struct MFEM_MGIS_EXPORT UniformDirichletBoundaryCondition
      : DirichletBoundaryConditionBase {
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     * \param[in] params: parameters defining the boundary condition:
     * `Boundary` or `Boundaries`, `Component` and, optionally,
     * `LoadingEvolution`, a function returning the imposed values. The
     * default value is zero
     */
    UniformDirichletBoundaryCondition(AbstractNonLinearEvolutionProblem& p,
                                      const Parameters& params);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] bid: id of the boundary
     * \param[in] c: component of the unknowns treated by this boundary
     * condition.
     *
     * \note the degrees of freedom are set to zero
     */
    UniformDirichletBoundaryCondition(const FiniteElementDiscretization& fed,
                                      const size_type bid,
                                      const size_type c);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] bid: id of the boundary
     * \param[in] c: component of the unknowns treated by this boundary
     * condition.
     * \param[in] uvalues: function returning the imposed values
     * \warning an exception is thrown if `uvalues` is empty
     */
    UniformDirichletBoundaryCondition(const FiniteElementDiscretization& fed,
                                      const size_type bid,
                                      const size_type c,
                                      std::function<real(const real)> uvalues);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] bid: id of the boundary
     * \param[in] c: component of the unknowns treated by this boundary
     * condition.
     * \param[in] loading: loading evolution describing the evolution of the
     * imposed values
     * \warning an exception is thrown if `loading` is invalid
     */
    UniformDirichletBoundaryCondition(
        const FiniteElementDiscretization& fed,
        const size_type bid,
        const size_type c,
        std::shared_ptr<AbstractLoadingEvolution> loading);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] bid: regular expression selecting the boundaries by name
     * \param[in] c: component of the unknowns treated by this boundary
     * condition.
     *
     * \note the degrees of freedom are set to zero
     */
    UniformDirichletBoundaryCondition(const FiniteElementDiscretization& fed,
                                      const std::string_view bid,
                                      const size_type c);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] bid: regular expression selecting the boundaries by name
     * \param[in] c: component of the unknowns treated by this boundary
     * condition.
     * \param[in] uvalues: function returning the imposed values
     * \warning an exception is thrown if `uvalues` is empty
     */
    UniformDirichletBoundaryCondition(const FiniteElementDiscretization& fed,
                                      const std::string_view bid,
                                      const size_type c,
                                      std::function<real(const real)> uvalues);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] bid: regular expression selecting the boundaries by name
     * \param[in] c: component of the unknowns treated by this boundary
     * condition.
     * \param[in] loading: loading evolution describing the evolution of the
     * imposed values
     * \warning an exception is thrown if `loading` is invalid
     */
    UniformDirichletBoundaryCondition(
        const FiniteElementDiscretization& fed,
        const std::string_view bid,
        const size_type c,
        std::shared_ptr<AbstractLoadingEvolution> loading);
    /*!
     * \brief update the values of the imposed degrees of freedom
     * \param[in, out] u: unknown vector
     * \param[in] t: time at the end of the time step
     */
    void updateImposedValues(mfem::Vector& u, const real t) const override;
    /*!
     * \brief set the increments of the imposed degrees of freedom between
     * the two given times, multiplied by the given factor
     * \param[in, out] du: increment of the unknowns
     * \param[in] ti: time at the beginning of the time step
     * \param[in] te: time at the end of the time step
     * \param[in] f: multiplicative factor
     */
    void setImposedValuesIncrements(mfem::Vector& du,
                                    const real ti,
                                    const real te,
                                    const real f) const override;
    //! \brief destructor
    ~UniformDirichletBoundaryCondition() override;

   protected:
    //! \brief loading evolution describing the evolution of the imposed
    //! values
    std::shared_ptr<AbstractLoadingEvolution> loading_evolution;
  };  // end of struct UniformDirichletBoundaryCondition

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_BOUNDARYCONDITIONS_UNIFORMDIRICHLETBOUNDARYCONDITION_HXX \
        */
