/*!
 * \file   PartialQuadratureFunction.hxx
 * \brief  This file declares the `PartialQuadratureFunction` class and its
 * views
 * \author Thomas Helfer
 * \date   11/06/2020
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_PARTIALQUADRATUREFUNCTION_HXX
#define LIB_MFEM_MGIS_PARTIALQUADRATUREFUNCTION_HXX

#include <span>
#include <limits>
#include <memory>
#include <string>
#include <string_view>
#include <vector>
#include <optional>
#include <functional>

#include "MGIS/StorageMode.hxx"
#ifdef MGIS_FUNCTION_SUPPORT
#include "MGIS/Function/EvaluatorConcept.hxx"
#include "MGIS/Function/FunctionConcept.hxx"
#endif /* MGIS_FUNCTION_SUPPORT */

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/MFEMForward.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"

namespace mfem_mgis {

  using mgis::StorageMode;

  /*!
   * \brief data structure used to specify a view from external data
   *
   * To be valid, the following conditions must hold:
   *
   * - data_begin must be non-negative
   * - data_size and data_stride must be strictly positive
   * - data_begin + data_size <= data_stride
   */
  struct ViewSpecifications {
    /*!
     * \brief begin of the data (offset with respect to the
     * beginning of data values)
     */
    size_type data_begin;
    //! \brief data size
    size_type data_size;
    //! \brief data stride
    size_type data_stride;
  };

  /*!
   * \brief a simple data structure describing how the data of a partial
   * quadrature function is mapped in memory
   */
  struct PartialQuadratureFunctionDataLayout : ViewSpecifications {
    //! \brief default constructor
    PartialQuadratureFunctionDataLayout() = default;
    //! \brief move constructor
    PartialQuadratureFunctionDataLayout(PartialQuadratureFunctionDataLayout&&) =
        default;
    //! \brief copy constructor
    PartialQuadratureFunctionDataLayout(
        const PartialQuadratureFunctionDataLayout&) = default;
    //! \brief move assignment
    PartialQuadratureFunctionDataLayout& operator=(
        PartialQuadratureFunctionDataLayout&&) = default;
    //! \brief standard assignment
    PartialQuadratureFunctionDataLayout& operator=(
        const PartialQuadratureFunctionDataLayout&) = default;
    //! \return if the function is scalar
    bool isScalar() const noexcept;
    //! \return the number of components
    size_type getNumberOfComponents() const noexcept;

    /*!
     * \return the stride of data, i.e. the distance between the values of two
     * successive integration points.
     */
    size_type getDataStride() const noexcept;
    //! \return the offset of the first element
    size_type getDataOffset() const noexcept;
    //! \brief destructor
    ~PartialQuadratureFunctionDataLayout() = default;

   protected:
    /*!
     * \brief compute the data offset of an integration point
     * \return the data offset associated with the given integration point.
     * \param[in] o: offset associated with the integration point
     */
    size_type getDataOffset(const size_type o) const noexcept;
  };  // end of struct PartialQuadratureFunctionDataLayout

  // forward declaration
  struct PartialQuadratureFunction;

  /*!
   * \brief return true if the given string can be used as the name of a
   * partial quadrature function
   *
   * The name shall be a valid C++ identifier, optionally followed by an index
   * between square brackets, such as `ViscoplasticSlip[0]`. The latter is the
   * name given by `MFront` to the items of an array of variables.
   *
   * \param[in] s: candidate name
   */
  [[nodiscard]] constexpr bool isValidPartialQuadratureFunctionName(
      std::string_view s) noexcept {
    if (s.empty()) {
      return false;
    }
    const auto isDigit = [](const char c) { return (c >= '0') && (c <= '9'); };
    const auto isLetter = [](const char c) {
      return ((c >= 'a') && (c <= 'z')) || ((c >= 'A') && (c <= 'Z')) ||
             (c == '_');
    };
    // index of an item of an array of variables
    if (s.back() == ']') {
      const auto b = s.find('[');
      if ((b == std::string_view::npos) || (b + 2 >= s.size())) {
        return false;
      }
      for (const auto c : s.substr(b + 1, s.size() - b - 2)) {
        if (!isDigit(c)) {
          return false;
        }
      }
      s = s.substr(0, b);
    }
    if (s.empty() || !isLetter(s.front())) {
      return false;
    }
    for (const auto c : s) {
      if (!isLetter(c) && !isDigit(c)) {
        return false;
      }
    }
    return true;
  }  // end of isValidPartialQuadratureFunctionName

  /*!
   * \brief immutable view of a partial quadrature function
   *
   * The `ImmutablePartialQuadratureFunctionView` defines an immutable view
   * associated with a partial quadrature function on a memory region.
   *
   * This memory region may contain more data than the one associated with the
   * quadrature function as illustrated by the following figure:
   *
   * \verbatim
   * |---------------------------------------------------------------|
   * <-                         Raw data                            ->
   * |---------------------------------------|
   * <- Data of the first integration point-->
   * |      |---------------|                |
   *        <-function data->
   *        ^                                ^
   *        |                                |
   *    data_begin                           |
   *                                    data_stride
   * \endverbatim
   *
   * The size of all the data (including the one not related to the partial
   * quadrature function) associated with one integration point is called the
   * `data_stride` in the `ImmutablePartialQuadratureFunctionView` class.
   *
   * Inside the data associated with one integration point, the function data
   * starts at the offset given by `data_begin`.
   *
   * The size of the data held by the function per integration point, i.e. the
   * number of components of the function is given by `data_size`.
   */
  struct MFEM_MGIS_EXPORT ImmutablePartialQuadratureFunctionView
      : PartialQuadratureFunctionDataLayout {
    /*!
     * \brief constructor from already allocated data
     *
     * \param[in] s: quadrature space.
     * \param[in] v: values
     * \param[in] specs: specifications
     */
    ImmutablePartialQuadratureFunctionView(const PartialQuadratureSpace& s,
                                           std::span<const real> v,
                                           const ViewSpecifications& specs);
    //! \brief move constructor
    ImmutablePartialQuadratureFunctionView(
        ImmutablePartialQuadratureFunctionView&&) noexcept;
    //! \brief copy constructor
    ImmutablePartialQuadratureFunctionView(
        const ImmutablePartialQuadratureFunctionView&) noexcept;
    //! \brief move assignment
    ImmutablePartialQuadratureFunctionView& operator=(
        ImmutablePartialQuadratureFunctionView&&) noexcept = delete;
    //! \brief copy assignment
    ImmutablePartialQuadratureFunctionView& operator=(
        const ImmutablePartialQuadratureFunctionView&) noexcept = delete;
    //! \return the underlying quadrature space
    const PartialQuadratureSpace& getPartialQuadratureSpace() const;
    /*!
     * \brief return the data associated with an integration point
     * \param[in] o: offset associated with the integration point
     * \return a pointer to the data
     */
    const real* data(const size_type o) const;
    /*!
     * \brief return the data associated with an integration point
     * \param[in] e: element number, see `PartialQuadratureSpace::getOffsets`
     * \param[in] i: integration point number in the element
     * \return a pointer to the data
     */
    const real* data(const size_type e, const size_type i) const;
    /*!
     * \brief return the data associated with an integration point
     * \param[in] o: offset associated with the integration point
     * \return the value
     * \note this method is only meaningful when the quadrature function is
     * scalar
     */

    const real& getIntegrationPointValue(const size_type o) const;
    /*!
     * \brief return the data associated with an integration point
     * \param[in] e: element number, see `PartialQuadratureSpace::getOffsets`
     * \param[in] i: integration point number in the element
     * \return the value
     * \note this method is only meaningful when the quadrature function is
     * scalar
     */
    const real& getIntegrationPointValue(const size_type e,
                                         const size_type i) const;
    /*!
     * \brief return the data associated with an integration point
     * \param[in] o: offset associated with the integration point
     * \return the values
     */
    template <size_type N>
    std::span<const real, N> getIntegrationPointValues(const size_type o) const;
    /*!
     * \brief return the data associated with an integration point
     * \param[in] o: offset associated with the integration point
     * \return the values
     */
    std::span<const real> getIntegrationPointValues(const size_type o) const;
    /*!
     * \brief return the data associated with an integration point
     * \param[in] e: element number, see `PartialQuadratureSpace::getOffsets`
     * \param[in] i: integration point number in the element
     * \return the values
     */
    std::span<const real> getIntegrationPointValues(const size_type e,
                                                    const size_type i) const;
    /*!
     * \brief return the data associated with an integration point
     * \param[in] o: offset associated with the integration point
     * \return the values
     */
    std::span<const real> operator()(const size_type o) const;
    /*!
     * \brief return the data associated with an integration point
     * \param[in] e: element number, see `PartialQuadratureSpace::getOffsets`
     * \param[in] i: integration point number in the element
     * \return the values
     */
    std::span<const real> operator()(const size_type e,
                                     const size_type i) const;
    //! \return a view to the function values
    std::span<const real> getValues() const;
    /*!
     * \brief check the compatibility with the given view
     * \return if the current function has the same quadrature space and the
     * same number of components as the given view
     * \param[in] v: view
     */
    bool checkCompatibility(
        const ImmutablePartialQuadratureFunctionView& v) const;
    /*!
     * \brief sets the name of the function
     * \return true on success
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the function
     * \note the name shall be a valid partial quadrature function name, see
     * `isValidPartialQuadratureFunctionName`. A function which already has a
     * name can be renamed
     */
    bool setName(Context& ctx, std::string_view n) noexcept;
    /*!
     * \brief returns the name of the function
     * \return an optional reference to the name of the function
     * \param[in, out] ctx: execution context
     * \note an invalid reference is returned if the function has no name
     * \note the returned reference refers to the name held by the view: it
     * becomes dangling if the view is moved or destroyed
     */
    [[nodiscard]] OptionalReference<const std::string> getName(
        Context& ctx) const noexcept;
    //! \brief destructor
    ~ImmutablePartialQuadratureFunctionView();

   protected:
    /*!
     * \brief constructor
     * \param[in] s: quadrature space.
     * \param[in] specs: specifications
     */
    ImmutablePartialQuadratureFunctionView(const PartialQuadratureSpace& s,
                                           const ViewSpecifications& specs);
    //! \brief underlying partial quadrature space
    const PartialQuadratureSpace qspace;
    //! \brief underlying values
    std::span<const real> immutable_values;
    //! \brief name of the function
    std::optional<std::string> name;
    //
    friend struct PartialQuadratureFunction;
  };  // end of ImmutablePartialQuadratureFunctionView

  //! \brief mutable view of a partial quadrature function
  struct MFEM_MGIS_EXPORT PartialQuadratureFunctionView
      : ImmutablePartialQuadratureFunctionView {
    /*!
     * \brief constructor
     * \param[in] s: quadrature space.
     * \param[in] v: values
     * \param[in] specs: specifications
     */
    PartialQuadratureFunctionView(const PartialQuadratureSpace& s,
                                  std::span<real> v,
                                  const ViewSpecifications& specs);
    //! \brief move constructor
    PartialQuadratureFunctionView(PartialQuadratureFunctionView&&) noexcept;
    //! \brief copy constructor
    PartialQuadratureFunctionView(
        const PartialQuadratureFunctionView&) noexcept;
    //! \brief move assignment
    PartialQuadratureFunctionView& operator=(
        PartialQuadratureFunctionView&&) noexcept = delete;
    //! \brief copy assignment
    PartialQuadratureFunctionView& operator=(
        const PartialQuadratureFunctionView&) noexcept = delete;
    //
    using ImmutablePartialQuadratureFunctionView::data;
    using ImmutablePartialQuadratureFunctionView::getIntegrationPointValue;
    using ImmutablePartialQuadratureFunctionView::getIntegrationPointValues;
    using ImmutablePartialQuadratureFunctionView::getValues;
    using ImmutablePartialQuadratureFunctionView::operator();
    /*!
     * \brief return the data associated with an integration point
     * \param[in] o: offset associated with the integration point
     * \return a pointer to the data
     */
    real* data(const size_type o);
    /*!
     * \brief return the data associated with an integration point
     * \param[in] e: element number, see `PartialQuadratureSpace::getOffsets`
     * \param[in] i: integration point number in the element
     * \return a pointer to the data
     */
    real* data(const size_type e, const size_type i);
    /*!
     * \param[in] o: offset associated with the integration point
     * \return the value
     * \note this method is only meaningful when the quadrature function is
     * scalar
     */
    real& getIntegrationPointValue(const size_type o);
    /*!
     * \param[in] e: element number, see `PartialQuadratureSpace::getOffsets`
     * \param[in] i: integration point number in the element
     * \return the value
     * \note this method is only meaningful when the quadrature function is
     * scalar
     */
    real& getIntegrationPointValue(const size_type e, const size_type i);
    /*!
     * \brief return the data associated with an integration point
     * \param[in] o: offset associated with the integration point
     * \return the values
     */
    template <size_type N>
    std::span<real, N> getIntegrationPointValues(const size_type o);
    /*!
     * \brief return the data associated with an integration point
     * \param[in] o: offset associated with the integration point
     * \return the values
     */
    std::span<real> getIntegrationPointValues(const size_type o);
    /*!
     * \brief return the data associated with an integration point
     * \param[in] e: element number, see `PartialQuadratureSpace::getOffsets`
     * \param[in] i: integration point number in the element
     * \return the values
     */
    std::span<real> getIntegrationPointValues(const size_type e,
                                              const size_type i);
    /*!
     * \brief return the data associated with an integration point
     * \param[in] o: offset associated with the integration point
     * \return the values
     */
    std::span<real> operator()(const size_type o);
    /*!
     * \brief return the data associated with an integration point
     * \param[in] e: element number, see `PartialQuadratureSpace::getOffsets`
     * \param[in] i: integration point number in the element
     * \return the values
     */
    std::span<real> operator()(const size_type e, const size_type i);
    //! \return a view to the function values
    std::span<real> getValues();

   protected:
    /*!
     * \brief constructor
     * \param[in] s: quadrature space.
     * \param[in] specs: specifications
     */
    PartialQuadratureFunctionView(const PartialQuadratureSpace& s,
                                  const ViewSpecifications& specs);
    //! \brief underlying values
    std::span<real> mutable_values;
  };  // end of PartialQuadratureFunctionView

  //! \brief storage of the values of a partial quadrature function
  struct MFEM_MGIS_EXPORT PartialQuadratureFunctionStorage {
   protected:
    //! \brief default constructor
    PartialQuadratureFunctionStorage() noexcept;
    /*!
     * \brief constructor from size
     * \param[in] s: size of the values (size of the quadrature space times the
     * number of components)
     */
    PartialQuadratureFunctionStorage(const size_type s);
    /*!
     * \brief constructor from a range
     * \param[in] v: values
     */
    PartialQuadratureFunctionStorage(std::span<const real> v);
    //! \brief move constructor
    PartialQuadratureFunctionStorage(
        PartialQuadratureFunctionStorage&&) noexcept;
    //
    PartialQuadratureFunctionStorage(const PartialQuadratureFunctionStorage&) =
        delete;
    PartialQuadratureFunctionStorage& operator=(
        const PartialQuadratureFunctionStorage&) = delete;
    PartialQuadratureFunctionStorage& operator=(
        PartialQuadratureFunctionStorage&&) = delete;
    //! \brief destructor
    ~PartialQuadratureFunctionStorage();
    /*!
     * \brief storage for the values when the partial function holds the
     * values
     */
    std::vector<real> local_values_storage;
  };  // end of struct PartialQuadratureFunctionStorage

  /*!
   * \brief quadrature function defined on a partial quadrature space.
   *
   * A partial quadrature function is movable, but not copyable.
   * Most of the time, the partial quadrature function holds the memory,
   * but the `borrow` method allows to use externally allocated memory
   *
   * The main reason for this choice is to force usage of parallel algorithms.
   */
  struct MFEM_MGIS_EXPORT PartialQuadratureFunction
      : PartialQuadratureFunctionStorage,
        PartialQuadratureFunctionView {
    /*!
     * \brief evaluate a partial quadrature function at each integration point
     * \note if required, the current integration point can be retrieved using
     * the `GetIntPoint` of the element transformation
     * \param[in] s: partial quadrature space
     * \param[in] f: function to be evaluated
     * \return the partial quadrature function
     */
    static std::shared_ptr<PartialQuadratureFunction> evaluate(
        const PartialQuadratureSpace& s,
        std::function<real(const mfem::FiniteElement&,
                           mfem::ElementTransformation&)> f);
    /*!
     * \brief evaluate a spatial function in 2D
     * \param[in] s: partial quadrature space
     * \param[in] f: function to be evaluated
     * \return the partial quadrature function
     */
    static std::shared_ptr<PartialQuadratureFunction> evaluate(
        const PartialQuadratureSpace& s, std::function<real(real, real)> f);
    /*!
     * \brief evaluate a spatial function in 3D
     * \param[in] s: partial quadrature space
     * \param[in] f: function to be evaluated
     * \return the partial quadrature function
     */
    static std::shared_ptr<PartialQuadratureFunction> evaluate(
        const PartialQuadratureSpace& s,
        std::function<real(real, real, real)> f);
    /*!
     * \brief copy a view
     * \return a newly created `PartialQuadratureFunction` which contains a copy
     * of the values of the source
     *
     * \param[in, out] ctx: execution context
     * \param[in] v: view being copied
     *
     * \note this method has been introduced to avoid defining a copy
     * constructor and an assignment operator in the
     * `PartialQuadratureFunction` class
     *
     * \note we strongly recommend not using this function, as it uses
     * `std::copy` to copy the values. It is much better to create another
     * version relying on the `assign` algorithm using the parallel programming
     * model you wish to use
     */
    [[nodiscard]] static std::optional<PartialQuadratureFunction> copy(
        Context& ctx, const ImmutablePartialQuadratureFunctionView& v) noexcept;
    /*!
     * \brief create a partial quadrature function on external memory
     * \return a partial quadrature function that does not manage its
     * values, but borrows them from an external memory
     *
     * \param[in, out] ctx: execution context
     * \param[in] s: quadrature space.
     * \param[in] v: values
     * \param[in] specs: specifications
     *
     * \pre v.size() must be equal to stride * getSpaceSize(*s)
     */
    [[nodiscard]] static std::optional<PartialQuadratureFunction> borrow(
        Context& ctx,
        const PartialQuadratureSpace& s,
        std::span<real> v,
        const ViewSpecifications& specs) noexcept;
    /*!
     * \brief constructor
     * \param[in] s: quadrature space.
     * \param[in] nv: size of the data stored per integration point.
     */
    PartialQuadratureFunction(const PartialQuadratureSpace& s,
                              const size_type nv = 1);
    /*!
     * \brief move constructor
     * \param[in, out] f: moved function
     * \note if the moved function holds the memory, the move constructor will
     * take ownership of the memory
     */
    PartialQuadratureFunction(PartialQuadratureFunction&& f);
    //! \brief deleted copy constructor: values are copied with the copy
    //! factory method, see `copy`
    PartialQuadratureFunction(const PartialQuadratureFunction&) = delete;
    //! \brief deleted copy assignment: values are copied with the copy
    //! factory method, see `copy`
    PartialQuadratureFunction& operator=(const PartialQuadratureFunction&) =
        delete;
    //! \brief deleted move assignment: the view base holds a span over the
    //! local storage which cannot be safely re-pointed by an assignment; use
    //! the move constructor
    PartialQuadratureFunction& operator=(PartialQuadratureFunction&&) = delete;
    //! \return a view of the function
    PartialQuadratureFunctionView view();
    //! \return an immutable view of the function
    ImmutablePartialQuadratureFunctionView view() const;

    //! \brief destructor
    ~PartialQuadratureFunction();

   protected:
    /*!
     * \brief constructor
     * \param[in] v: view to be copied
     */
    PartialQuadratureFunction(const ImmutablePartialQuadratureFunctionView& v);
    /*!
     * \brief constructor
     * \param[in] s: quadrature space.
     * \param[in] sm: storage mode
     * \param[in] v: values
     * \param[in] specs: specifications
     */
    PartialQuadratureFunction(const PartialQuadratureSpace& s,
                              const StorageMode sm,
                              std::span<real> v,
                              const ViewSpecifications& specs);
  };  // end of struct PartialQuadratureFunction

  /*!
   * \brief assign the values of an immutable view to the values of a mutable
   * view.
   *
   * \param[in, out] ctx: execution context
   * \param[in] f: mutable view
   * \param[in] v: immutable view
   * \return true on success, false on failure
   *
   * Both views must be defined on the same mesh discretization and on the
   * same location, and must have the same number of components. Their partial
   * quadrature spaces may be different:
   *
   * - if both spaces are built on the same mesh, they must have the same
   *   size, and the values are copied in the order of the integration points.
   * - if the spaces are built on different meshes of the mesh discretization
   *   (the whole mesh, a submesh of materials or a submesh of boundaries),
   *   the values are copied element by element, using
   *   `MeshDiscretization::getElementsMapping`. Matching elements must have
   *   the same number of integration points. The copy fails if
   *   `getElementsMapping` fails, e.g. for boundary elements of a submesh of
   *   materials not oriented as in the whole mesh. In parallel, this case is
   *   collective.
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool assign_values(
      Context& ctx,
      PartialQuadratureFunctionView f,
      const ImmutablePartialQuadratureFunctionView& v) noexcept;

#ifdef MFEM_USE_MPI
  /*!
   * \brief update the partial quadrature function from the given grid function
   * \param[in, out] ctx: execution context
   * \param[out] dest: partial quadrature function to be updated
   * \param[in] src: grid function
   * \return true on success
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool update(
      Context& ctx,
      PartialQuadratureFunctionView& dest,
      const GridFunction<true>& src) noexcept;
#endif /* MFEM_USE_MPI */
  /*!
   * \brief update the partial quadrature function from the given grid function
   * \param[in, out] ctx: execution context
   * \param[out] dest: partial quadrature function to be updated
   * \param[in] src: grid function
   * \return true on success
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool update(
      Context& ctx,
      PartialQuadratureFunctionView& dest,
      const GridFunction<false>& src) noexcept;
  /*!
   * \brief create a grid function for the given functions
   * \return a grid function able to store the result of the given functions
   * \param[in, out] ctx: execution context
   * \param[in] fcts: functions
   * \note the values of the grid function are computed by the
   * updateGridFunction function.
   */
  template <bool parallel>
  [[nodiscard]] std::unique_ptr<GridFunction<parallel>> makeGridFunction(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts) noexcept;

  //! \brief parallel specialisation
  template <>
  MFEM_MGIS_EXPORT [[nodiscard]] std::unique_ptr<GridFunction<true>>
  makeGridFunction<true>(
      Context&,
      const std::vector<ImmutablePartialQuadratureFunctionView>&) noexcept;

  //! \brief sequential specialisation
  template <>
  MFEM_MGIS_EXPORT [[nodiscard]] std::unique_ptr<GridFunction<false>>
  makeGridFunction<false>(
      Context&,
      const std::vector<ImmutablePartialQuadratureFunctionView>&) noexcept;

  /*!
   * \brief create a grid function for the given functions on the given mesh
   * \return a grid function able to store the result of the given functions
   * \param[in, out] ctx: execution context
   * \param[in] fcts: functions
   * \param[in] mesh: mesh on which the grid function is defined
   * \note the values of the grid function are computed by the
   * updateGridFunction function.
   */
  template <bool parallel>
  std::unique_ptr<GridFunction<parallel>> makeGridFunction(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const Mesh<parallel>& mesh) noexcept;

  //! \brief parallel specialisation
  template <>
  MFEM_MGIS_EXPORT std::unique_ptr<GridFunction<true>> makeGridFunction<true>(
      Context&,
      const std::vector<ImmutablePartialQuadratureFunctionView>&,
      const Mesh<true>&) noexcept;

  //! \brief sequential specialisation
  template <>
  MFEM_MGIS_EXPORT std::unique_ptr<GridFunction<false>> makeGridFunction<false>(
      Context&,
      const std::vector<ImmutablePartialQuadratureFunctionView>&,
      const Mesh<false>&) noexcept;

  /*!
   * \brief create a grid function for the given functions on the given submesh
   * \return a grid function able to store the result of the given functions
   * \param[in, out] ctx: execution context
   * \param[in] fcts: functions
   * \param[in] mesh: submesh on which the grid function is defined
   * \note the values of the grid function are computed by the
   * updateGridFunction function.
   */
  template <bool parallel>
  std::unique_ptr<GridFunction<parallel>> makeGridFunction(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const SubMesh<parallel>& mesh) noexcept;

  //! \brief parallel specialisation
  template <>
  MFEM_MGIS_EXPORT std::unique_ptr<GridFunction<true>> makeGridFunction<true>(
      Context&,
      const std::vector<ImmutablePartialQuadratureFunctionView>&,
      const SubMesh<true>&) noexcept;

  //! \brief sequential specialisation
  template <>
  MFEM_MGIS_EXPORT std::unique_ptr<GridFunction<false>> makeGridFunction<false>(
      Context&,
      const std::vector<ImmutablePartialQuadratureFunctionView>&,
      const SubMesh<false>&) noexcept;

  /*!
   * \brief update a grid function using the values of the given functions
   * \param[in, out] ctx: execution context
   * \param[out] f: grid function
   * \param[in] fcts: functions
   * \note the grid function must have been created by `makeGridFunction`
   */
  template <bool parallel>
  [[nodiscard]] bool updateGridFunction(
      Context& ctx,
      GridFunction<parallel>& f,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts) noexcept;

  //! \brief parallel specialisation
  template <>
  MFEM_MGIS_EXPORT [[nodiscard]] bool updateGridFunction<true>(
      Context&,
      GridFunction<true>&,
      const std::vector<ImmutablePartialQuadratureFunctionView>&) noexcept;

  //! \brief sequential specialisation
  template <>
  MFEM_MGIS_EXPORT [[nodiscard]] bool updateGridFunction<false>(
      Context&,
      GridFunction<false>&,
      const std::vector<ImmutablePartialQuadratureFunctionView>&) noexcept;

  /*!
   * \brief return the coordinates of the integration points of a partial
   * quadrature space as a partial quadrature function
   * \param[in, out] ctx: execution context
   * \param[in] s: partial quadrature space
   * \return the partial quadrature function whose values are the coordinates
   * of the integration points
   *
   * The number of components of the returned function is the space dimension
   * of the mesh: the k-th component of the values at an integration point is
   * the k-th physical coordinate of this point.
   *
   * \note parallel computations are not supported.
   * \throws std::runtime_error if the coordinates cannot be gathered
   */
  [[nodiscard]] PartialQuadratureFunction getCoordinates(
      Context& ctx, const PartialQuadratureSpace& s);

}  // namespace mfem_mgis

#ifdef MGIS_FUNCTION_SUPPORT

namespace mfem_mgis {

  //! \brief concept of an evaluator defined on a partial quadrature space
  template <typename EvaluatorType>
  concept QPEvaluatorConcept =
      ((mgis::function::EvaluatorConcept<EvaluatorType>)&&  //
       (requires(const EvaluatorType& e) {
         { getSpace(e) } -> std::same_as<const PartialQuadratureSpace&>;
       }));

  /*!
   * \brief perform consistency checks
   * \param[in, out] eh: error handler
   * \param[in] f: function
   * \return true on success
   */
  constexpr bool check(
      AbstractErrorHandler& eh,
      const ImmutablePartialQuadratureFunctionView& f) noexcept;

  //! \brief deleted, a partial quadrature function is not an evaluator
  bool check(AbstractErrorHandler&,
             const PartialQuadratureFunction&) noexcept = delete;

  /*!
   * \param[in] f: function
   * \return the number of components
   */
  mgis::size_type getNumberOfComponents(
      const ImmutablePartialQuadratureFunctionView& f) noexcept;

  /*!
   * \param[in] f: view
   * \return the quadrature space
   */
  MFEM_MGIS_EXPORT const PartialQuadratureSpace& getSpace(
      const ImmutablePartialQuadratureFunctionView& f);

  /*!
   * \param[in] f: function
   * \return the quadrature space
   */
  MFEM_MGIS_EXPORT const PartialQuadratureSpace& getSpace(
      const PartialQuadratureFunction& f);

  /*!
   * \brief return a view of a function
   * \param[in] f: function
   * \return a view of the given function
   */
  PartialQuadratureFunctionView view(PartialQuadratureFunction& f);

  /*!
   * \brief return an immutable view of a function
   * \param[in] f: function
   * \return an immutable view of the given function
   */
  ImmutablePartialQuadratureFunctionView view(
      const PartialQuadratureFunction& f);

}  // namespace mfem_mgis

namespace mgis::function {

  template <>
  struct LightweightViewTraits<mfem_mgis::PartialQuadratureFunctionView>
      : std::true_type {};

  static_assert(
      EvaluatorConcept<mfem_mgis::ImmutablePartialQuadratureFunctionView>);
  static_assert(FunctionConcept<mfem_mgis::PartialQuadratureFunction>);
  static_assert(!EvaluatorConcept<mfem_mgis::PartialQuadratureFunction>);

}  // end of namespace mgis::function

#endif /* MGIS_FUNCTION_SUPPORT */

#include "MFEMMGIS/PartialQuadratureFunction.ixx"

#endif /* LIB_MFEM_MGIS_PARTIALQUADRATUREFUNCTION_HXX */
