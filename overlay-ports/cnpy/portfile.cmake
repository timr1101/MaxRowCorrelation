# portfile.cmake for cnpy overlay

vcpkg_from_github(
    OUT_SOURCE_PATH SOURCE_PATH
    REPO rogersce/cnpy
    REF 4e8810b1a8637695171ed346ce68f6984e585ef4
    SHA512 fa19771d4cfc31edebf971ea89baf0242f2d8f2cba57fce0fd67e42378da169ac9872bdf3297ca1bb96f70358b0cbc3b36dfaba8bad9423776f75a7062cc824c
)

# Legacy helper
vcpkg_configure_cmake(
    SOURCE_PATH "${SOURCE_PATH}"
    PREFER_NINJA
)

vcpkg_install_cmake()
vcpkg_copy_pdbs()

# Generate package config file so find_package(cnpy CONFIG) works
file(MAKE_DIRECTORY "${CURRENT_PACKAGES_DIR}/share/${PORT}")
file(WRITE "${CURRENT_PACKAGES_DIR}/share/${PORT}/cnpy-config.cmake" [=[
include(CMakeFindDependencyMacro)

get_filename_component(_pkg_root "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
find_path(CNPY_INCLUDE_DIR NAMES cnpy.h
  PATHS "${_pkg_root}/include" NO_DEFAULT_PATH)
find_library(CNPY_LIBRARY NAMES cnpy libcnpy
  PATHS "${_pkg_root}/lib" "${_pkg_root}/lib/manual-link" NO_DEFAULT_PATH)

find_dependency(ZLIB)

add_library(cnpy::cnpy UNKNOWN IMPORTED)
set_target_properties(cnpy::cnpy PROPERTIES
  IMPORTED_LOCATION "${CNPY_LIBRARY}"
  INTERFACE_INCLUDE_DIRECTORIES "${CNPY_INCLUDE_DIR}"
  INTERFACE_LINK_LIBRARIES "ZLIB::ZLIB"
)
]=])

vcpkg_install_copyright(
    FILE_LIST "${SOURCE_PATH}/LICENSE"
)
file(WRITE "${CURRENT_PACKAGES_DIR}/share/${PORT}/usage"
"cnpy provides target: cnpy::cnpy\n"
"Example:\n"
"  find_package(cnpy CONFIG REQUIRED)\n"
"  target_link_libraries(your_app PRIVATE cnpy::cnpy)\n"
)
