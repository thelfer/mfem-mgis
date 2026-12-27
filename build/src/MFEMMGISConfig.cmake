
####### Expanded from @PACKAGE_INIT@ by configure_package_config_file() #######
####### Any changes to this file will be overwritten by the next CMake run ####
####### The input file was MFEMMGISConfig.cmake.in                            ########

get_filename_component(PACKAGE_PREFIX_DIR "${CMAKE_CURRENT_LIST_DIR}/../../../" ABSOLUTE)

####################################################################################

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_LIST_DIR}")

if (NOT TARGET MFEM::mfem)
  # using our own FindMFEM.cmake file is a bit of a pain
  # as we can't use the HINTS option of find_package.
  # However definining explicitely MFEM_DIR seem to work as expected
  if(MFEM_DIR)
  elseif(DEFINED ENV{${MFEM_DIR}})
  else()
    set(MFEM_DIR "/home/th202608/codes/mfem/master/install-mpi/lib/cmake/mfem")
  endif(MFEM_DIR)
  find_package(MFEM REQUIRED)

  if (YES)
    find_package(MPI REQUIRED)
    # The following include directories are automatically filled within FindMFEM.cmake
    include_directories(SYSTEM /home/th202608/codes/spack/master/src/spack/opt/spack/linux-skylake/hypre-2.33.0-lfepsqqkhx6d3x3f5zqdilo36w47gu3k/include/)
    include_directories(SYSTEM )
  endif(YES)

  # Support for OpenMP
  if(NO)
    find_package(OpenMP REQUIRED)
  elseif(NO)
    find_package(OpenMP REQUIRED)
  endif(NO)

endif(NOT TARGET MFEM::mfem)

# Require MGIS
if (NOT TARGET mgis::MFrontGenericInterface)
  set(_MGIS_MODULE_PATH "/home/th202608/codes/mgis/master/install-python-3.10.12/share/mgis/cmake/")
  if(MFrontGenericInterface_DIR)
    set(_MGIS_MODULE_PATH "${MFrontGenericInterface_DIR}")
   elseif(DEFINED ENV{${MFrontGenericInterface_DIR}})
     set(_MGIS_MODULE_PATH "$ENV{MFrontGenericInterface_DIR}")
  endif(MFrontGenericInterface_DIR)
  find_package(MFrontGenericInterface REQUIRED
               HINTS "${CMAKE_CURRENT_LIST_DIR}" "${_MGIS_MODULE_PATH}")
endif(NOT TARGET mgis::MFrontGenericInterface)

# Require the TFEL math libraries if MFEMMGIS has been built with TFEL
# support, as they are part of the link interface of the MFEMMGIS target
if(ON)
  if (NOT TARGET tfel::TFELMathParser)
    find_package(TFELMathParser REQUIRED
      HINTS "/home/th202608/codes/tfel/master/install-python-3.10.12/share/tfel/cmake" "/home/th202608/codes/tfel/master/install-python-3.10.12/share/tfel/cmake/" "$ENV{TFEL_DIR}")
  endif()
  if (NOT TARGET tfel::TFELMathCubicSpline)
    find_package(TFELMathCubicSpline REQUIRED
      HINTS "/home/th202608/codes/tfel/master/install-python-3.10.12/share/tfel/cmake" "/home/th202608/codes/tfel/master/install-python-3.10.12/share/tfel/cmake/" "$ENV{TFEL_DIR}")
  endif()
endif()

include("${CMAKE_CURRENT_LIST_DIR}/MFEMMGISTargets.cmake")
