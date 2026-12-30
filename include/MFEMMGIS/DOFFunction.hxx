/*!
 * \file   MFEMMGIS/DOFFunction.hxx
 * \brief  This file declares the `DOFFunction` class
 * \author Thomas Helfer
 * \date   29/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_DOF_FUNCTION_HXX
#define LIB_MFEM_MGIS_DOF_FUNCTION_HXX

#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/DOFSpace.hxx"
#include "MFEMMGIS/FiniteElementSpacesManager.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Parameters;

  /*!
   * \brief a function defined on the degrees of freedom located on a
   * material or on a boundary
   *
   * This class is the dof counterpart of `PartialQuadratureFunction`: the
   * values of the function are defined on the points of a `DOFSpace`. The
   * function has a number of components per point given by the
   * `NumberOfComponents` parameter, or by the finite element discretization
   * when the function is built on top of one.
   *
   * \note the values are stored point-major: the values of the components of
   * a given point are contiguous.
   */
  struct MFEM_MGIS_EXPORT DOFFunction {
    //! \brief name of the `Material` parameter
    static const char* const MaterialParameter;
    //! \brief name of the `Boundary` parameter
    static const char* const BoundaryParameter;
    //! \brief name of the `NumberOfComponents` parameter
    static const char* const NumberOfComponentsParameter;
    //! \brief name of the `Name` parameter
    static const char* const NameParameter;
    /*!
     * \brief constructor
     * \param[in, out] ctx: execution context
     * \param[in] manager: finite element spaces manager
     * \param[in] params: parameters
     *
     * The parameters must contain exactly one of the `Material` or `Boundary`
     * keys, whose value is the identifier or the name of the material or of
     * the boundary, and may contain the `NumberOfComponents` key, which
     * defaults to 1: it gives the vectorial dimension of the finite element
     * space on which the function is built. The `Name` key may be used to set
     * the name of the function: see `setName`.
     *
     * \throws std::runtime_error if the parameters are invalid
     */
    DOFFunction(Context &ctx, const FiniteElementSpacesManager &manager,
                const Parameters &params);
    /*!
     * \brief constructor
     * \param[in, out] ctx: execution context
     * \param[in] fed: finite element discretization
     * \param[in] params: parameters
     *
     * The parameters must contain exactly one of the `Material` or `Boundary`
     * keys, whose value is the identifier or the name of the material or of
     * the boundary. The `NumberOfComponents` parameter is not meaningful: the
     * number of components is given by the finite element discretization. The
     * `Name` key may be used to set the name of the function: see `setName`.
     *
     * \throws std::runtime_error if the parameters are invalid
     */
    DOFFunction(Context &ctx, const FiniteElementDiscretization &fed,
                const Parameters &params);
    /*!
     * \brief constructor
     * \param[in, out] ctx: execution context
     * \param[in] s: dof space
     * \param[in] nc: number of components
     *
     * The function is built on the given dof space: its values are
     * zero-initialised and its number of components is given by \p nc.
     *
     * \throws std::runtime_error if the number of components is invalid
     */
    DOFFunction(Context &ctx, const DOFSpace &s, const size_type nc);
    //! \brief move constructor
    DOFFunction(DOFFunction &&) noexcept = default;
    //! \brief copy constructor
    DOFFunction(const DOFFunction &) noexcept = default;
    DOFFunction &operator=(DOFFunction &&) = delete;
    DOFFunction &operator=(const DOFFunction &) = delete;
    //! \return the dof space on which the function is defined
    [[nodiscard]] const DOFSpace &getSpace() const noexcept;
    //! \return the number of components of the function
    [[nodiscard]] size_type getNumberOfComponents() const noexcept;
    //! \return the number of points of the dof space
    [[nodiscard]] size_type getSpaceSize() const noexcept;
    /*!
     * \brief return the values of the function at the given point of the
     * given cell
     * \param[in] c: cell index
     * \param[in] p: point index in the cell
     * \return the values of the components at the given point
     * \throws std::runtime_error if the cell or the point index is invalid
     */
    [[nodiscard]] std::span<real> operator()(const size_type c,
                                             const size_type p);
    /*!
     * \brief return the values of the function at the given point of the
     * given cell
     * \param[in] c: cell index
     * \param[in] p: point index in the cell
     * \return the values of the components at the given point
     * \throws std::runtime_error if the cell or the point index is invalid
     */
    [[nodiscard]] std::span<const real> operator()(const size_type c,
                                                   const size_type p) const;
    //! \return a view of all the values, stored point-major
    [[nodiscard]] std::span<real> getValues() noexcept;
    /*!
     * \brief sets the name of the function
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the function
     * \return true on success
     * \note the name shall be a valid identifier, optionally followed by an
     * index between square brackets, as the names of the partial quadrature
     * functions. A function which already has a name can be renamed. The name
     * of a function is used to name the field it defines when the function is
     * exported: see `exportToVTK`.
     */
    bool setName(Context& ctx, std::string_view n) noexcept;
    /*!
     * \brief returns the name of the function
     * \param[in, out] ctx: execution context
     * \return an optional reference to the name of the function
     * \note an invalid reference is returned if the function has no name
     */
    OptionalReference<const std::string> getName(
        Context& ctx) const noexcept;
    //! \brief destructor
    ~DOFFunction();

   private:
    //! \brief compute the cell offsets and allocate the values
    void finalize();
    /*!
     * \brief set the name of the function from the `Name` parameter
     * \param[in] params: parameters
     * \note the `Name` parameter is optional: nothing is done if it is absent
     */
    void applyName(const Parameters& params);
    //! \brief dof space
    DOFSpace space;
    //! \brief number of components
    size_type n_components = 1;
    //! \brief values of the function, stored point-major
    std::vector<real> values;
    //! \brief offset of each cell in the linear ordering of the points
    std::vector<size_type> cell_offsets;
    //! \brief name of the function
    std::optional<std::string> name;
  };

  /*!
   * \brief return the dof space of a function
   * \param[in] f: function
   * \return the dof space
   * \note this is a requirement of mgis::function::FunctionConcept
   */
  [[nodiscard]] const DOFSpace &getSpace(const DOFFunction &f);
  /*!
   * \brief return the number of components of a function
   * \param[in] f: function
   * \return the number of components
   * \note this is a requirement of mgis::function::FunctionConcept
   */
  mgis::size_type getNumberOfComponents(const DOFFunction &f);
  /*!
   * \brief return the coordinates of the points of a dof space as a dof
   * function
   * \param[in, out] ctx: execution context
   * \param[in] s: dof space
   * \return the dof function whose values are the coordinates of the points
   * of the dof space
   *
   * The number of components of the returned function is the space dimension
   * of the mesh: the k-th component of the values at a point is the k-th
   * coordinate of the degree of freedom associated with this point. The
   * coordinates are the positions of the degrees of freedom of the finite
   * element space underlying the dof space: they are gathered from the node
   * GridFunction owned by the mesh when its space has the same order as the
   * collection, otherwise the identity map is projected onto the finite
   * element space, which is exact for straight-sided meshes.
   *
   * \note parallel computations are not supported.
   * \throws std::runtime_error if the coordinates cannot be gathered
   */
  [[nodiscard]] DOFFunction getCoordinates(Context& ctx, const DOFSpace& s);

}  // namespace mfem_mgis

#ifdef MGIS_FUNCTION_SUPPORT

#include "MGIS/Function/FunctionConcept.hxx"

namespace mgis::function {

  //! \brief specialisation for dof functions: a dof function is its own view
  template <>
  struct LightweightViewTraits<mfem_mgis::DOFFunction> : std::true_type {};

  static_assert(FunctionConcept<mfem_mgis::DOFFunction>);

}  // end of namespace mgis::function

#endif /* MGIS_FUNCTION_SUPPORT */

#endif /* LIB_MFEM_MGIS_DOF_FUNCTION_HXX */