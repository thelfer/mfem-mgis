/*!
 * \file   MFEMMGIS/MPI.hxx
 * \brief  This file declares some MPI utilities
 * \author Thomas Helfer
 * \date   06/02/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_MPI_HXX
#define LIB_MFEM_MGIS_MPI_HXX

#include <cstdint>
#include <concepts>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"

#ifdef MFEM_USE_MPI
#include <numeric>
#include <vector>
#endif /* MFEM_USE_MPI */

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  //! \brief MPI data type associated with the type T
  template <typename T>
  inline const auto mpi_type = []() {
    if constexpr (std::is_enum_v<T>) {
      return mpi_type<std::underlying_type_t<T>>;
    } else if constexpr (std::same_as<T, bool>) {
      return MPI_CXX_BOOL;
    } else if constexpr (std::same_as<T, int>) {
      return MPI_INT;
    } else if constexpr (std::same_as<T, char>) {
      return MPI_CHAR;
    } else if constexpr (std::same_as<T, signed char>) {
      return MPI_SIGNED_CHAR;
    } else if constexpr (std::same_as<T, unsigned char>) {
      return MPI_UNSIGNED_CHAR;
    } else if constexpr (std::same_as<T, short>) {
      return MPI_SHORT;
    } else if constexpr (std::same_as<T, unsigned short>) {
      return MPI_UNSIGNED_SHORT;
    } else if constexpr (std::same_as<T, unsigned int>) {
      return MPI_UNSIGNED;
    } else if constexpr (std::same_as<T, long>) {
      return MPI_LONG;
    } else if constexpr (std::same_as<T, unsigned long>) {
      return MPI_UNSIGNED_LONG;
    } else if constexpr (std::same_as<T, long long>) {
      return MPI_LONG_LONG_INT;
    } else if constexpr (std::same_as<T, unsigned long long>) {
      return MPI_UNSIGNED_LONG_LONG;
    } else if constexpr (std::same_as<T, float>) {
      return MPI_FLOAT;
    } else if constexpr (std::same_as<T, double>) {
      return MPI_DOUBLE;
    } else if constexpr (std::same_as<T, long double>) {
      return MPI_LONG_DOUBLE;
    } else if constexpr (std::same_as<T, int8_t>) {
      return MPI_INT8_T;
    } else if constexpr (std::same_as<T, int16_t>) {
      return MPI_INT16_T;
    } else if constexpr (std::same_as<T, int32_t>) {
      return MPI_INT32_T;
    } else if constexpr (std::same_as<T, int64_t>) {
      return MPI_INT64_T;
    } else if constexpr (std::same_as<T, uint8_t>) {
      return MPI_UINT8_T;
    } else if constexpr (std::same_as<T, uint16_t>) {
      return MPI_UINT16_T;
    } else if constexpr (std::same_as<T, uint32_t>) {
      return MPI_UINT32_T;
    } else if constexpr (std::same_as<T, uint64_t>) {
      return MPI_UINT64_T;
    } else {
      []<bool flag = false>() {
        static_assert(flag, "no MPI type associated with the given type");
      }
      ();
    }
  }();

#endif /* MFEM_USE_MPI */

#ifdef MFEM_USE_MPI
  /*!
   * \return if the current process is the main MPI process
   * \param[in] c: communicator
   *
   * \note in sequential, this function always returns true
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool isMPIMainProcess(
      const MPI_Comm& c) noexcept;
  /*!
   * \return the MPI rank for the given communicator
   * \param[in] c: communicator
   *
   * \note in sequential, this function always returns 0
   */
  MFEM_MGIS_EXPORT
  [[nodiscard]] int getMPIRank(const MPI_Comm& c) noexcept;
  /*!
   * \return the MPI rank for the given communicator
   * \param[in] c: communicator
   */
  MFEM_MGIS_EXPORT [[nodiscard]] int getMPISize(const MPI_Comm& c) noexcept;
  /*!
   * \brief gather values on the first process
   * \param[in] c: communicator
   * \param[in] values: values of this process
   * \return the values of all the processes, ordered by process, on the first
   * process, and an empty vector on the other ones
   */
  template <typename T>
  [[nodiscard]] std::vector<T> gatherOnFirstProcess(
      const MPI_Comm& c, const std::vector<T>& values) {
    const auto is_first = getMPIRank(c) == 0;
    const auto size = static_cast<int>(values.size());
    auto sizes = std::vector<int>(is_first ? getMPISize(c) : 0);
    MPI_Gather(&size, 1, MPI_INT, sizes.data(), 1, MPI_INT, 0, c);
    auto offsets = std::vector<int>(sizes.size() + 1);
    std::partial_sum(sizes.begin(), sizes.end(), offsets.begin() + 1);
    auto result = std::vector<T>(offsets.back());
    MPI_Gatherv(values.data(), size, mpi_type<T>, result.data(), sizes.data(),
                offsets.data(), mpi_type<T>, 0, c);
    return result;
  }  // end of gatherOnFirstProcess
  /*!
   * \brief distribute values of the first process
   * \param[in] c: communicator
   * \param[in] values: values of all the processes, ordered by process, only
   * used on the first process
   * \param[out] local_values: values of this process
   * \param[in] size: number of values of this process
   */
  template <typename T>
  void scatterFromFirstProcess(const MPI_Comm& c,
                               const T* const values,
                               T* const local_values,
                               const int size) {
    const auto sizes = gatherOnFirstProcess(c, std::vector<int>{size});
    auto offsets = std::vector<int>(sizes.size() + 1);
    std::partial_sum(sizes.begin(), sizes.end(), offsets.begin() + 1);
    MPI_Scatterv(values, sizes.data(), offsets.data(), mpi_type<T>,
                 local_values, size, mpi_type<T>, 0, c);
  }  // end of scatterFromFirstProcess

  /*!
   * \brief a simple reduction for boolean values
   *
   * \param[in] c: communicator
   * \param[in] b: boolean value in the current process
   * \return true if the value is true on all processes
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool isTrueOnAllProcesses(
      const MPI_Comm& c, const bool b) noexcept;
  /*!
   * \brief a simple reduction for boolean values
   *
   * \param[in] c: communicator
   * \param[in] b: boolean value in the current process
   * \return true if the value is true on at least one process
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool isTrueOnAnyProcess(const MPI_Comm& c,
                                                         const bool b) noexcept;
#endif /* MFEM_USE_MPI */

  /*!
   * \return if the current process is the main MPI process
   * \param[in] m: mesh discretization
   *
   * \note in sequential, this function always returns true
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool isMPIMainProcess(
      const MeshDiscretization& m) noexcept;
  /*!
   * \return the MPI rank for the given communicator
   * \param[in] m: mesh discretization
   *
   * \note in sequential, this function always returns 0
   */
  MFEM_MGIS_EXPORT
  [[nodiscard]] int getMPIRank(const MeshDiscretization& m) noexcept;
  /*!
   * \return the MPI rank for the given communicator
   * \param[in] m: mesh discretization
   */
  MFEM_MGIS_EXPORT [[nodiscard]] int getMPISize(
      const MeshDiscretization& m) noexcept;
  /*!
   * \brief a simple reduction for boolean values
   *
   * \param[in] m: mesh discretization
   * \param[in] b: boolean value in the current process
   * \return true if the value is true on all processes
   *
   * \note if the computations are sequential, no MPI call is made
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool isTrueOnAllProcesses(
      const MeshDiscretization& m, const bool b) noexcept;

  /*!
   * \brief check the validity of a value on all processes
   * \return if the given value is valid on all processes
   *
   * \param[in] m: mesh discretization
   * \param[in] v: value in the current process
   *
   * \note if the computations are sequential, no MPI call is made
   */
  template <typename T>
  [[nodiscard]] bool isValidOnAllProcesses(const MeshDiscretization& m,
                                           const T& v) noexcept;

}  // end of namespace mfem_mgis

#include "MFEMMGIS/MPI.ixx"

#endif /* LIB_MFEM_MGIS_MPI_HXX */
