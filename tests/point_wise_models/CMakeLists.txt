# point_wise_models theme tests.
# Registered by tests/CMakeLists.txt through add_subdirectory. The shared
# helper functions (add_test_executable, add_simple_test, ...), the
# MFEM_MGIS_TESTS_DIR and MPIRUN_OVERSUBSCRIBE variables and the
# BehaviourTest library are defined in the parent tests/CMakeLists.txt.

if(MFEM_MGIS_HAVE_TFEL)

  # PointWiseModelTest executable
  add_test_executable(PointWiseModelTest)

  # Helper function for PointWiseModelTest
  function(add_point_wise_model_test)
    set(test "PointWiseModelTest")
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/mesh/bar.msh")
    add_test(NAME ${test} COMMAND ./PointWiseModelTest ${params} "--parallel"
                                  "0")
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P COMMAND mpirun -n 2 ./PointWiseModelTest ${params}
                                     "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_point_wise_model_test()

  # PointWiseModelTest-2 executable
  add_test_executable(PointWiseModelTest-2)

  # Helper function for PointWiseModelTest-2
  function(add_point_wise_model_test_2)
    set(test "PointWiseModelTest-2")
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/mesh/bar.msh")
    add_test(NAME ${test} COMMAND ./PointWiseModelTest-2 ${params} "--parallel"
                                  "0")
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P COMMAND mpirun -n 2 ./PointWiseModelTest-2
                                     ${params} "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_point_wise_model_test_2()

endif(MFEM_MGIS_HAVE_TFEL)
