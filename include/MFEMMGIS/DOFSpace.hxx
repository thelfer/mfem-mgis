/*!
 * \file   MFEMMGIS/DOFSpace.hxx
 * \brief  This file declares the `DOFSpace` class
 * \author Thomas Helfer
 * \date   29/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_DOF_SPACE_HXX
#define LIB_MFEM_MGIS_DOF_SPACE_HXX

#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <vector>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"

namespace mfem_mgis {

  /*!
   * \brief a space on the degrees of freedom defined on a material or on a
   * boundary
   *
   * This class is the dof counterpart of `PartialQuadratureSpace`: the
   * points of the space are the degrees of freedom of the elements located
   * on the given material or boundary.
   *
   * \note for a space defined on a material, the cells are the elements
   * belonging to the material and the points are the scalar degrees of
   * freedom of these elements.
   * \note for a space defined on a boundary, the space is made of a single
   * cell and the points are the scalar true degrees of freedom of the
   * boundary, whatever the ordering of the components: the values of a
   * `DOFFunction` defined on this space can be aligned with the true degrees
   * of freedom of any component.
   */
  struct MFEM_MGIS_EXPORT DOFSpace {
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] l: location identifier: material or boundary
     */
    DOFSpace(const FiniteElementDiscretization &fed,
             const LocationIdentifier &l);
    //! \brief move constructor
    DOFSpace(DOFSpace &&) noexcept = default;
    //! \brief copy constructor
    DOFSpace(const DOFSpace &) noexcept = default;
    DOFSpace &operator=(DOFSpace &&) = delete;
    DOFSpace &operator=(const DOFSpace &) = delete;
    //! \return the finite element discretization
    [[nodiscard]] const FiniteElementDiscretization &
    getFiniteElementDiscretization() const noexcept;
    //! \return the location identifier
    [[nodiscard]] const LocationIdentifier &
    getLocationIdentifier() const noexcept;
    //! \return if the space is defined on a material
    [[nodiscard]] bool isDefinedOnAMaterial() const noexcept;
    //! \return if the space is defined on a boundary
    [[nodiscard]] bool isDefinedOnABoundary() const noexcept;
    /*!
     * \brief return the number of cells of the space
     * \return the number of cells
     * \note for a space defined on a material, this is the number of
     * elements belonging to the material; for a space defined on a boundary,
     * this is one
     */
    [[nodiscard]] size_type getNumberOfCells() const noexcept;
    /*!
     * \brief return the number of points of a cell
     * \param[in] c: cell index
     * \return the number of points of the given cell
     * \throws std::runtime_error if the cell index is invalid
     */
    [[nodiscard]] size_type getNumberOfPoints(const size_type c) const;
    /*!
     * \brief return the total number of points
     * \return the total number of points
     * \note this is a requirement of mgis::function::SpaceConcept
     */
    [[nodiscard]] size_type getSpaceSize() const noexcept;
    /*!
     * \brief return the points of a cell
     * \param[in] c: cell index
     * \return the identifiers of the points of the given cell
     * \note for a space defined on a material, these are the scalar degrees
     * of freedom of the elements; for a space defined on a boundary, these
     * are the scalar true degrees of freedom of the boundary
     * \throws std::runtime_error if the cell index is invalid
     */
    [[nodiscard]] std::span<const size_type> getCellPoints(const size_type c)
        const;
    /*!
     * \brief return the index of the element corresponding to a cell
     * \param[in] c: cell index
     * \return the index of the element of the underlying finite element
     * space corresponding to the given cell, or nothing if the space is not
     * defined on a material or if the cell index is invalid. It is used by
     * the `reduce` function to map the elements of the space to the
     * elements of another mesh
     */
    [[nodiscard]] std::optional<size_type> getElementIndex(
        const size_type c) const noexcept;
    //! \brief destructor
    ~DOFSpace();

   private:
    //! \brief build the cells and the points of the space
    void initialize();
    //! \brief finite element discretization
    FiniteElementDiscretization finite_element_discretization;
    //! \brief location identifier: material or boundary
    LocationIdentifier location;
    //! \brief points of each cell
    std::vector<std::vector<size_type>> cells;
    /*!
     * \brief index of the element corresponding to each cell
     *
     * This vector is only filled for a space defined on a material: the
     * n-th entry is the index of the element of the underlying finite element
     * space corresponding to the n-th cell.
     */
    std::vector<size_type> elements;
    //! \brief total number of points
    size_type space_size = 0;
  };

  /*!
   * \brief return the number of points of a dof space
   * \param[in] s: dof space
   * \return the number of points
   * \note this is a requirement of mgis::function::SpaceConcept
   */
  [[nodiscard]] size_type getSpaceSize(const DOFSpace &s);
  /*!
   * \brief return if two dof spaces are equivalent
   * \param[in] s1: first dof space
   * \param[in] s2: second dof space
   * \return true on success
   * \note this is a requirement of mgis::function::SpaceConcept
   */
  [[nodiscard]] bool areEquivalent(const DOFSpace &s1, const DOFSpace &s2);
  /*!
   * \brief return the number of cells of a dof space
   * \param[in] s: dof space
   * \return the number of cells
   * \note this is a requirement of mgis::function::QuadratureSpaceConcept
   */
  [[nodiscard]] size_type getNumberOfCells(const DOFSpace &s);
  /*!
   * \brief return the number of points of a cell of a dof space
   * \param[in] s: dof space
   * \param[in] c: cell index
   * \return the number of points of the given cell
   * \note this is a requirement of mgis::function::QuadratureSpaceConcept
   */
  [[nodiscard]] size_type getNumberOfQuadraturePoints(
      const DOFSpace &s, const size_type c);

}  // namespace mfem_mgis

#ifdef MGIS_FUNCTION_SUPPORT

#include "MGIS/Function/SpaceConcept.hxx"

namespace mgis::function {

  //! \brief specialisation for dof spaces
  template <>
  struct SpaceTraits<mfem_mgis::DOFSpace> {
    /*!
     * \brief a simple alias
     * \note this is a requirement of mgis::function::SpaceConcept
     */
    using size_type = mfem_mgis::size_type;
    /*!
     * \brief a simple alias
     * \note this is a requirement of mgis::function::ElementSpaceConcept
     */
    using element_index_type = mfem_mgis::size_type;
    /*!
     * \brief boolean stating that the points are stored from 0 to size()-1
     * \note this is a requirement of mgis::function::LinearElementSpaceConcept
     */
    static constexpr auto linear_element_indexing = true;
    /*!
     * \brief a simple alias
     * \note this is a requirement of mgis::function::QuadratureSpaceConcept
     */
    using cell_index_type = mfem_mgis::size_type;
    /*!
     * \brief a simple alias
     * \note this is a requirement of mgis::function::QuadratureSpaceConcept
     */
    using quadrature_point_index_type = mfem_mgis::size_type;
  };

  static_assert(SpaceConcept<mfem_mgis::DOFSpace>);
  static_assert(ElementSpaceConcept<mfem_mgis::DOFSpace>);
  static_assert(LinearElementSpaceConcept<mfem_mgis::DOFSpace>);
  static_assert(QuadratureSpaceConcept<mfem_mgis::DOFSpace>);

}  // end of namespace mgis::function

#endif /* MGIS_FUNCTION_SUPPORT */

#endif /* LIB_MFEM_MGIS_DOF_SPACE_HXX */