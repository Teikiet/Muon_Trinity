set (MODEL_SOURCES_COMMON
  nuclib.f
  signuc.f
  gasdev.f
  sibyll2.3-private.cpp
)

set (
  MODEL_HEADERS_COMMON
  sibyll2.3-types.hpp
  nuclib-types.hpp
)

enable_language (Fortran)
add_library (SIBYLL23d_static STATIC
    sibyll2.3d.f
    ${MODEL_SOURCES_COMMON}
)

add_library (SIBYLL23e_static STATIC
    sibyll2.3e01.f
    ${MODEL_SOURCES_COMMON}
)

add_library (SIBYLL23estar_static STATIC
    sibyll2.3e-star.f
    ${MODEL_SOURCES_COMMON}
)

add_library (SIBYLL23d SHARED "sibyll2.3d-public.cpp" "nuclib23d-public.cpp")
add_library (SIBYLL23e SHARED "sibyll2.3e-public.cpp" "nuclib23e-public.cpp")
add_library (SIBYLL23estar SHARED "sibyll2.3estar-public.cpp" "nuclib23estar-public.cpp")

add_library(static_settings INTERFACE)
target_link_libraries(SIBYLL23d_static PUBLIC static_settings)
target_link_libraries(SIBYLL23e_static PUBLIC static_settings)
target_link_libraries(SIBYLL23estar_static PUBLIC static_settings)

set_target_properties (
  static_settings
  PROPERTIES
  INTERFACE_POSITION_INDEPENDENT_CODE 1
  INTERFACE_CXX_VISIBILITY_PRESET hidden
  # unfortunately ignored by gfortran:
  INTERFACE_Fortran_VISIBILITY_PRESET hidden
)

set_target_properties(SIBYLL23d PROPERTIES
  FRAMEWORK TRUE
  PUBLIC_HEADER "sibyll2.3d-public.hpp;nuclib23d-public.hpp;${MODEL_HEADERS_COMMON}"
)

set_target_properties(SIBYLL23e PROPERTIES
  FRAMEWORK TRUE
  PUBLIC_HEADER "sibyll2.3e-public.hpp;nuclib23e-public.hpp;${MODEL_HEADERS_COMMON}"
)

set_target_properties(SIBYLL23estar PROPERTIES
  FRAMEWORK TRUE
  PUBLIC_HEADER "sibyll2.3estar-public.hpp;nuclib23estar-public.hpp;${MODEL_HEADERS_COMMON}"
)

target_include_directories (
  static_settings
  INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
)

target_include_directories (
  SIBYLL23d
  INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/corsika_modules/sibyll23>
)

target_include_directories (
  SIBYLL23e
  INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/corsika_modules/sibyll23>
)

target_include_directories (
  SIBYLL23estar
  INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/corsika_modules/sibyll23>
)

# undefine CMake's NDEBUG because SIBYLL has a variable with that name
target_compile_options(static_settings INTERFACE "$<$<COMPILE_LANGUAGE:Fortran>:-UNDEBUG>")

target_link_libraries (
  static_settings
  INTERFACE
  gfortran
  modules_common
)

target_link_libraries(SIBYLL23d PRIVATE SIBYLL23d_static)
target_link_options(SIBYLL23d PRIVATE "LINKER:--exclude-libs,ALL") # hide symbols from static/private lib

target_link_libraries(SIBYLL23e PRIVATE SIBYLL23e_static)
target_link_options(SIBYLL23e PRIVATE "LINKER:--exclude-libs,ALL") # hide symbols from static/private lib

target_link_libraries(SIBYLL23estar PRIVATE SIBYLL23estar_static)
target_link_options(SIBYLL23estar PRIVATE "LINKER:--exclude-libs,ALL") # hide symbols from static/private lib

install (
  TARGETS SIBYLL23d SIBYLL23e SIBYLL23estar
  EXPORT CORSIKA8PublicTargets
  DESTINATION "${CMAKE_INSTALL_LIBDIR}/corsika"
  PUBLIC_HEADER DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/corsika_modules/sibyll23"
)

# add sibyll to corsika8 build
add_dependencies (CORSIKA8 SIBYLL23d SIBYLL23e SIBYLL23estar)
target_link_libraries (CORSIKA8 INTERFACE SIBYLL23d SIBYLL23e SIBYLL23estar)
