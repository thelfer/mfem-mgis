# heat_transfer theme tests.
# Registered by tests/CMakeLists.txt through add_subdirectory. The shared
# helper functions (add_test_executable, add_simple_test, ...), the
# MFEM_MGIS_TESTS_DIR and MPIRUN_OVERSUBSCRIBE variables and the
# BehaviourTest library are defined in the parent tests/CMakeLists.txt.

if(MFEM_MGIS_HAVE_TFEL)

  # StationaryNonLinearHeatTransferTest executable
  add_test_executable(StationaryNonLinearHeatTransferTest)

  # Helper function for StationaryNonLinearHeatTransferTest cases
  function(add_stationary_non_linear_heat_transfer_test nsolver)
    set(test "StationaryNonLinearHeatTransferTest-${nsolver}")
    set(params "--library" "$<TARGET_FILE:BehaviourTest>"
        "--behaviour" "StationaryNonLinearHeatTransfer"
        "--linearsolver" "${nsolver}")
    mfem_mgis_add_test(NAME ${test} COMMAND ./StationaryNonLinearHeatTransferTest
                                  ${params} "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P
               COMMAND mpirun -n 2 ./StationaryNonLinearHeatTransferTest
                       ${params} "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  # StationaryNonLinearHeatTransferTest cases
  add_stationary_non_linear_heat_transfer_test(1)
  if(MFEM_USE_SUITESPARSE)
    add_stationary_non_linear_heat_transfer_test(2)
  endif()

endif(MFEM_MGIS_HAVE_TFEL)

# Every test registered in this theme is part of the coverage subset: label all
# the tests recorded while processing this directory. Only tests that were
# actually registered are labelled, so this is safe whether or not
# MFEM_MGIS_HAVE_TFEL is on, and it covers tests added in the future.
get_directory_property(_mfem_mgis_cov_tests MFEM_MGIS_COV_CANDIDATES)
foreach(_mfem_mgis_t IN LISTS _mfem_mgis_cov_tests)
  set_property(TEST "${_mfem_mgis_t}" APPEND PROPERTY LABELS coverage)
endforeach()
