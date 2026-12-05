# Dummy python3 port for MinGW: mark as empty so vcpkg doesn't try to build it
set(VCPKG_POLICY_EMPTY_PACKAGE enabled)
message(STATUS "Using overlay dummy python3 (empty package)")