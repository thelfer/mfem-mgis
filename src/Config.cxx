/*!
 * \file   src/Config.cxx
 * \brief  This file implements the functions declared in `MFEMMGIS/Config.hxx`
 * \author Thomas Helfer
 * \date   14/02/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <tuple>
#include <string>
#include <vector>
#include <cstring>
#include <numeric>
#include <utility>
#include <iostream>
#include <algorithm>
#include <string_view>
#ifdef MFEM_USE_MPI
#include "mpi.h"
#include "mfem/linalg/hypre.hpp"
#endif /* MFEM_USE_MPI */
#include "mfem/general/error.hpp"
#include "mfem/general/optparser.hpp"
#include "mfem/general/communication.hpp"
#ifdef MFEM_USE_PETSC
#include "mfem/linalg/petsc.hpp"
#endif /*MFEM_USE_PETSC */
#include "MGIS/Raise.hxx"
#include <MFEMMGIS/Profiler.hxx>
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  /*!
   * \brief structure in charge of freeing resources on exit.
   */
  struct MGIS_VISIBILITY_LOCAL Finalizer {
    //! \brief option used to select the PETSc configuration file
    static const char* const petsc_configuration_file_option;
    //! \return the unique instance of this class
    static Finalizer& get();
    /*!
     * \brief initialize the execution of the mfem-mgis
     * \param[in] argc: number of arguments
     * \param[in] argv: arguments
     */
    void initialize(int&, MainFunctionArguments&);
    //! \return true if PETSc is used
    bool usePETSc() const;
    /*!
     * \brief activate PETSc and provide a configuration file
     * \param[in] petscrc_file: PETSc configuration file
     */
    void setPETSc(const char* petscrc_file);
    //! \brief state that MPI has been initialized by the library, which must
    //! thus finalize it
    void setMPIOwnership() noexcept;
    //! \brief finalize the execution of the mfem-mgis
    void finalize();
    /*!
     * \brief abort the process
     * \param[in] error: exit status
     */
    [[noreturn]] void abort(int error);

   private:
    //! \brief boolean stating if PETSc shall be used
    bool use_petsc = false;
    //! \brief boolean stating if MPI has been initialized by the library
    bool owns_mpi = false;
    //! \brief boolean stating if MPI has been finalized or aborted
    bool pendingExit = false;
    /*!
     * \brief constructor
     */
    Finalizer();
    //! \brief destructor
    ~Finalizer();
  };  // end of Finalizer

  const char* const Finalizer::petsc_configuration_file_option =
      "--petsc-configuration-file";

  Finalizer::Finalizer() = default;

#ifdef MFEM_USE_PETSC
  void Finalizer::setPETSc(const char* petscrc_file) {
    this->use_petsc = true;
    mfem::MFEMInitializePetsc(nullptr, nullptr, petscrc_file, nullptr);
  }
#else  /* MFEM_USE_PETSC */
  void Finalizer::setPETSc(const char*) {
    mgis::raise("Finalizer::setPETSc: PETSc is not supported");
  }
#endif /*MFEM_USE_PETSC*/

  void Finalizer::initialize(int& argc, MainFunctionArguments& argv) {
#ifdef MFEM_USE_PETSC
    const char* petscrc_file = nullptr;
#endif /* MFEM_USE_PETSC */
    for (const auto* a = argv; a != argv + argc; ++a) {
#ifdef MFEM_USE_PETSC
      if (std::strcmp(*a, "--use-petsc") == 0) {
        this->use_petsc = true;
      }
      if (std::strcmp(*a, petsc_configuration_file_option) == 0) {
        if (petscrc_file != nullptr) {
          mgis::raise("initialize: PETSc configuration file already specified");
        }
        ++a;
        if (a == argv + argc) {
          mgis::raise(
              "initialize: no value given to --petsc-configuration-file");
        }
        petscrc_file = *a;
      }
#endif /* MFEM_USE_PETSC */
    }
#ifdef MFEM_USE_PETSC
    if (this->use_petsc) {
      if (petscrc_file == nullptr) {
        mgis::raise("initialize: no PETSc configuration file given");
      }
      mfem::MFEMInitializePetsc(nullptr, nullptr, petscrc_file, nullptr);
    }
#endif /* MFEM_USE_PETSC */
  }    // end of initialize

  Finalizer& Finalizer::get() {
    static Finalizer f;
    return f;
  }  // end of get

  bool Finalizer::usePETSc() const {
    return this->use_petsc;
  }  // end of usePETSc

  void Finalizer::setMPIOwnership() noexcept {
    this->owns_mpi = true;
  }  // end of setMPIOwnership

  void Finalizer::finalize() {
    if (!this->pendingExit) {
#ifdef MFEM_USE_MPI
      // MPI may already have been finalized by the component that initialized
      // it
      int mpi_finalized = 0;
      MPI_Finalized(&mpi_finalized);
      if (mpi_finalized != 0) {
        this->pendingExit = true;
        return;
      }
#ifdef MFEM_USE_PETSC
      if (this->use_petsc) {
        mfem::MFEMFinalizePetsc();
      }
#endif /* MFEM_USE_PETSC */
      mfem::Hypre::Finalize();
      if (this->owns_mpi) {
        MPI_Finalize();
      }
      this->pendingExit = true;
#endif /* MFEM_USE_MPI */
    }
  }  // end of finalize

  [[noreturn]] void Finalizer::abort(int error) {
    // MPI_Abort does not flush the output streams
    mfem_mgis::getOutputStream().flush();
    mfem_mgis::getErrorStream().flush();
    if (!this->pendingExit) {
#ifdef MFEM_USE_MPI
      // MPI_Abort must not be called when MPI has not been initialized or has
      // already been finalized by the component that initialized it: the
      // process is then left to std::exit
      int mpi_initialized = 0;
      int mpi_finalized = 0;
      MPI_Initialized(&mpi_initialized);
      MPI_Finalized(&mpi_finalized);
      if ((mpi_initialized != 0) && (mpi_finalized == 0)) {
        MPI_Abort(MPI_COMM_WORLD, error);
        this->pendingExit = true;
      }
#endif /* MFEM_USE_MPI */
    }
    std::exit(error);
  }  // end of abort

  Finalizer::~Finalizer() { this->finalize(); }

  [[noreturn]] void reportUnsupportedParallelComputations() {
    mfem::mfem_error(
        "reportUnsupportedParallelComputations: "
        "unsupported parallel computations");
  }  // end of reportUnsupportedParallelComputations

#ifdef MFEM_USE_MPI

  //   [[noreturn]] static void exit_on_failure() {
  //     try {
  //       throw;
  //     } catch (std::exception& e) {
  //       mfem_mgis::getErrorStream() << e.what() << '\n';
  //     } catch (...) {
  //       mfem_mgis::getErrorStream() << "unknown exception thrown";
  //     }
  //     abort();
  //   }  // end of exit_on_failure

  void initialize(int& argc, MainFunctionArguments& argv) {
    static bool first = true;
    if (first) {
      mgis::setDefaultLogStream(mfem_mgis::getOutputStream());
      // MPI may already be initialized, e.g. by another component of an
      // embedded application: calling MPI_Init twice is an error, so the
      // initialization is skipped in that case
      int mpi_initialized = 0;
      MPI_Initialized(&mpi_initialized);
      if (mpi_initialized == 0) {
        MPI_Init(&argc, &argv);
        Finalizer::get().setMPIOwnership();
      }
      // mfem::Hypre::Init is idempotent: it does nothing if hypre has
      // already been initialized
      mfem::Hypre::Init();
      if (getMPIRankForDefaultCommunicator() != 0) {
        mfem::out.Disable();
        mfem::err.Disable();
      }
      Finalizer::get().initialize(argc, argv);
      first = false;
    }
  }  // end of initialize

#else /* MFEM_USE_MPI */

  void initialize(int&, MainFunctionArguments&) {
    Finalizer::get();
  }  // end of initialize

#endif /* MFEM_USE_MPI */

  void finalize() { Finalizer::get().finalize(); }  // end of finalize

  void abort(const int error) {
    Finalizer::get().abort(error);
  }  // end of abort

  void abort(const char* const msg, const int error) {
    mfem_mgis::getErrorStream() << msg << '\n';
    Finalizer::get().abort(error);
  }  // end of abort

  void declareDefaultOptions(mfem::OptionsParser& parser) {
    static_cast<void>(parser);
#ifdef MFEM_USE_PETSC
    static bool use_petsc = false;
    static const char* petscrc_file = "";
#endif /* MFEM_USE_PETSC */
#ifdef MFEM_USE_PETSC
    parser.AddOption(&use_petsc, "-up", "--use-petsc", "-no-up",
                     "--donot-use-petsc",
                     "Use or not PETSc to solve the nonlinear system.");
    parser.AddOption(&petscrc_file, "petscrc_file",
                     Finalizer::petsc_configuration_file_option,
                     "Path to the PETSc configuration file.");
#endif /* MFEM_USE_PETSC */
  }

  bool usePETSc() { return Finalizer::get().usePETSc(); }  // end of usePETSc

  void setPETSc(const char* petscrc_file) {
    Finalizer::get().setPETSc(petscrc_file);
  }  // end of setPETSc

  bool isMPIMainProcessForDefaultCommunicator() noexcept {
    return getMPIRankForDefaultCommunicator() == 0;
  }  // end of isMPIMainProcess

  int getMPIRankForDefaultCommunicator() noexcept {
    int rank = 0;
#ifdef MFEM_USE_MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif /* MFEM_USE_MPI */
    return rank;
  }  // end of getMPIRankForDefaultCommunicator

  int getMPISizeForDefaultCommunicator() noexcept {
    int size = 1;
#ifdef MFEM_USE_MPI
    MPI_Comm_size(MPI_COMM_WORLD, &size);
#endif /* MFEM_USE_MPI */
    return size;
  }  // end of getMPISizeForDefaultCommunicator

#ifdef MFEM_USE_MPI

  void synchronize(Context& ctx, const MPI_Comm c) noexcept {
    int size = 1;
    MPI_Comm_size(c, &size);
    const auto msg = ctx.getErrorMessage(false);
    const auto lsize = static_cast<int>(msg.size());
    auto sizes = std::vector<int>(size);
    MPI_Allgather(&lsize, 1, MPI_INT, sizes.data(), 1, MPI_INT, c);
    auto offsets = std::vector<int>(size);
    std::exclusive_scan(sizes.begin(), sizes.end(), offsets.begin(), 0);
    const auto total = offsets.back() + sizes.back();
    if (total == 0) {
      return;
    }
    auto buffer = std::string(total, '\0');
    MPI_Allgatherv(msg.data(), lsize, MPI_CHAR, buffer.data(), sizes.data(),
                   offsets.data(), MPI_CHAR, c);
    auto messages = std::vector<std::pair<int, std::string_view>>{};
    for (int r = 0; r != size; ++r) {
      if (sizes[r] != 0) {
        messages.push_back(
            {r, std::string_view{buffer}.substr(offsets[r], sizes[r])});
      }
    }
    const auto same = std::all_of(
        messages.begin(), messages.end(),
        [&messages](const auto& m) { return m.second == messages[0].second; });
    if (same) {
      if (msg.empty()) {
        std::ignore = ctx.registerErrorMessageWithoutSourceLocation(
            std::string{messages[0].second});
      }
      return;
    }
    const auto multiline =
        std::any_of(messages.begin(), messages.end(), [](const auto& m) {
          return m.second.find('\n') != std::string_view::npos;
        });
    auto merged = std::string{};
    for (const auto& [r, m] : messages) {
      if (multiline) {
        if (!merged.empty()) {
          merged += "\n\n";
        }
        merged += "# Error on rank " + std::to_string(r) + "\n\n";
      } else {
        if (!merged.empty()) {
          merged += '\n';
        }
        merged += "- Error on rank " + std::to_string(r) + ": ";
      }
      merged += m;
    }
    ctx.clearErrorMessages();
    std::ignore = ctx.registerErrorMessageWithoutSourceLocation(merged);
  }  // end of synchronize

#endif /* MFEM_USE_MPI */

}  // namespace mfem_mgis
