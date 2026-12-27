#----------------------------------------------------------------
# Generated CMake target import file for configuration "Release".
#----------------------------------------------------------------

# Commands may need to know the format version.
set(CMAKE_IMPORT_FILE_VERSION 1)

# Import target "mfem-mgis::MFEMMGIS" for configuration "Release"
set_property(TARGET mfem-mgis::MFEMMGIS APPEND PROPERTY IMPORTED_CONFIGURATIONS RELEASE)
set_target_properties(mfem-mgis::MFEMMGIS PROPERTIES
  IMPORTED_LINK_INTERFACE_LANGUAGES_RELEASE "CXX"
  IMPORTED_LOCATION_RELEASE "${_IMPORT_PREFIX}/lib/libMFEMMGIS.a"
  )

list(APPEND _IMPORT_CHECK_TARGETS mfem-mgis::MFEMMGIS )
list(APPEND _IMPORT_CHECK_FILES_FOR_mfem-mgis::MFEMMGIS "${_IMPORT_PREFIX}/lib/libMFEMMGIS.a" )

# Commands beyond this point should not need to know the version.
set(CMAKE_IMPORT_FILE_VERSION)
