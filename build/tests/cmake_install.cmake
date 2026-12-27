# Install script for directory: /tmp/opencode/wt-582/tests

# Set the install prefix
if(NOT DEFINED CMAKE_INSTALL_PREFIX)
  set(CMAKE_INSTALL_PREFIX "/usr/local")
endif()
string(REGEX REPLACE "/$" "" CMAKE_INSTALL_PREFIX "${CMAKE_INSTALL_PREFIX}")

# Set the install configuration name.
if(NOT DEFINED CMAKE_INSTALL_CONFIG_NAME)
  if(BUILD_TYPE)
    string(REGEX REPLACE "^[^A-Za-z0-9_]+" ""
           CMAKE_INSTALL_CONFIG_NAME "${BUILD_TYPE}")
  else()
    set(CMAKE_INSTALL_CONFIG_NAME "Release")
  endif()
  message(STATUS "Install configuration: \"${CMAKE_INSTALL_CONFIG_NAME}\"")
endif()

# Set the component getting installed.
if(NOT CMAKE_INSTALL_COMPONENT)
  if(COMPONENT)
    message(STATUS "Install component: \"${COMPONENT}\"")
    set(CMAKE_INSTALL_COMPONENT "${COMPONENT}")
  else()
    set(CMAKE_INSTALL_COMPONENT)
  endif()
endif()

# Install shared libraries without execute permission?
if(NOT DEFINED CMAKE_INSTALL_SO_NO_EXE)
  set(CMAKE_INSTALL_SO_NO_EXE "1")
endif()

# Is this installation the result of a crosscompile?
if(NOT DEFINED CMAKE_CROSSCOMPILING)
  set(CMAKE_CROSSCOMPILING "FALSE")
endif()

# Set default install directory permissions.
if(NOT DEFINED CMAKE_OBJDUMP)
  set(CMAKE_OBJDUMP "/usr/bin/objdump")
endif()

if("x${CMAKE_INSTALL_COMPONENT}x" STREQUAL "xUnspecifiedx" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/share/mfem-mgis/examples/ex1" TYPE FILE FILES
    "/tmp/opencode/wt-582/tests/UniaxialTensileTest.cxx"
    "/tmp/opencode/wt-582/tests/IsotropicLinearHardeningPlasticity.mfront"
    "/tmp/opencode/wt-582/tests/cube.mesh"
    "/tmp/opencode/wt-582/tests/references/IsotropicLinearHardeningPlasticity.ref"
    )
endif()

if("x${CMAKE_INSTALL_COMPONENT}x" STREQUAL "xUnspecifiedx" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/share/mfem-mgis/examples/ex1" TYPE FILE RENAME "CMakeLists.txt" FILES "/tmp/opencode/wt-582/tests/ex1CMakeLists.txt")
endif()

if("x${CMAKE_INSTALL_COMPONENT}x" STREQUAL "xUnspecifiedx" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/share/mfem-mgis/examples/ex3" TYPE FILE FILES
    "/tmp/opencode/wt-582/tests/TwoLayerCube.cxx"
    "/tmp/opencode/wt-582/tests/IsotropicLinearElasticity.mfront"
    "/tmp/opencode/wt-582/tests/cube_2mat_per.mesh"
    "/tmp/opencode/wt-582/tests/Box.med"
    "/tmp/opencode/wt-582/tests/Box.per"
    )
endif()

if("x${CMAKE_INSTALL_COMPONENT}x" STREQUAL "xUnspecifiedx" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/share/mfem-mgis/examples/ex3" TYPE FILE RENAME "CMakeLists.txt" FILES "/tmp/opencode/wt-582/tests/ex3CMakeLists.txt")
endif()

