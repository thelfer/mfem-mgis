# micromorphic_damage theme tests.
# Registered by tests/CMakeLists.txt through add_subdirectory. The shared
# helper functions (add_test_executable, add_simple_test, ...), the
# MFEM_MGIS_TESTS_DIR and MPIRUN_OVERSUBSCRIBE variables and the
# BehaviourTest library are defined in the parent tests/CMakeLists.txt.

if(MFEM_MGIS_HAVE_TFEL)

  # MicromorphicDamage2DTest executable
  add_test_executable(MicromorphicDamage2DTest)

  # Helper function for MicromorphicDamage2DTest cases
  function(add_micromorphic_damage_2d_test nsolver)
    set(test "MicromorphicDamage2DTest-${nsolver}")
    set(params
        "--mesh"
        "${MFEM_MGIS_TESTS_DIR}/mesh/bar.msh"
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "MiehePhaseFieldDamage"
        "--linearsolver"
        "${nsolver}")
    add_test(NAME ${test} COMMAND ./MicromorphicDamage2DTest ${params}
                                  "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P COMMAND mpirun -n 2 ./MicromorphicDamage2DTest
                                     ${params} "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  # MicromorphicDamage2DTest2 executable
  add_test_executable(MicromorphicDamage2DTest2)

  # Helper function for MicromorphicDamage2DTest2 cases
  function(add_micromorphic_damage_2d_test2 nsolver)
    set(test "MicromorphicDamage2DTest2-${nsolver}")
    set(params
        "--mesh"
        "${MFEM_MGIS_TESTS_DIR}/mesh/bar.msh"
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "MicromorphicDamageII"
        "--linearsolver"
        "${nsolver}")
    add_test(NAME ${test} COMMAND ./MicromorphicDamage2DTest2 ${params}
                                  "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P COMMAND mpirun -n 2 ./MicromorphicDamage2DTest2
                                     ${params} "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  # MicromorphicDamage3DTest executable
  add_test_executable(MicromorphicDamage3DTest)

  # Helper function for MicromorphicDamage3DTest cases
  function(add_micromorphic_damage_3d_test nsolver)
    set(test "MicromorphicDamage3DTest-${nsolver}")
    set(params
        "--mesh"
        "${MFEM_MGIS_TESTS_DIR}/micromorphic_damage/bar-with-defect-3D.msh"
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "MicromorphicDamageII"
        "--linearsolver"
        "${nsolver}")
    add_test(NAME ${test} COMMAND ./MicromorphicDamage3DTest ${params}
                                  "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P COMMAND mpirun -n 2 ./MicromorphicDamage3DTest
                                     ${params} "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  # Micromorphic damage tests
  add_micromorphic_damage_2d_test2(0)
  add_micromorphic_damage_2d_test(0)
  add_micromorphic_damage_3d_test(0)

endif(MFEM_MGIS_HAVE_TFEL)
