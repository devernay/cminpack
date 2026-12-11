# The name of our project is "CMINPACK". CMakeLists files in this project can
# refer to the root source directory of the project as ${CMINPACK_SOURCE_DIR} and
# to the root binary directory of the project as ${CMINPACK_BINARY_DIR}.
cmake_minimum_required (VERSION 3.14)

# FORCE replaces an empty cache entry (-DCMAKE_BUILD_TYPE=).
if (NOT CMAKE_BUILD_TYPE)
  set (CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif ()

project (CMINPACK C)
string (TOLOWER ${PROJECT_NAME} PROJECT_NAME_LOWER)

list (APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake)

include (${PROJECT_SOURCE_DIR}/cmake/cminpack_utils.cmake)
# Set version and OS-specific settings
set (CMINPACK_VERSION 1.3.16)
set (CMINPACK_SOVERSION 1) # CMinpack ABI version
DISSECT_VERSION ()
GET_OS_INFO ()

# Add an "uninstall" target
configure_file ("${PROJECT_SOURCE_DIR}/cmake/uninstall_target.cmake.in"
  "${PROJECT_BINARY_DIR}/uninstall_target.cmake" IMMEDIATE @ONLY)
add_custom_target (uninstall "${CMAKE_COMMAND}" -P
  "${PROJECT_BINARY_DIR}/uninstall_target.cmake")

enable_testing ()

option (BUILD_SHARED_LIBS "Build shared libraries instead of static." OFF)
option (USE_BLAS "Compile cminpack using Fortran BLAS library if possible" OFF)
option (USE_LAPACK "Compile cminpack using LAPACK for the QR factorization (qrfac) if possible" OFF)
set (CMINPACK_PRECISION "all" CACHE STRING "Library variants to build: a list of s (float), d (double), ld (long double), h (half), l (double with BLAS and LAPACK), or all (s, d and ld)")

#set (CMAKE_INSTALL_PREFIX ${PROJECT_SOURCE_DIR}/../build)

if (NOT "${CMAKE_PREFIX_PATH}" STREQUAL "")
  include_directories (${CMAKE_PREFIX_PATH}/include)
endif ()

set (cminpack_srcs
  include/cminpack.h src/cminpackP.h
  src/chkder.c  src/enorm.c   src/hybrd1.c  src/hybrj.c   src/lmdif1.c  src/lmstr1.c  src/qrfac.c   src/r1updt.c
  src/dogleg.c  src/fdjac1.c  src/hybrd.c   src/lmder1.c  src/lmdif.c   src/lmstr.c   src/qrsolv.c  src/rwupdt.c
  src/dpmpar.c  src/fdjac2.c  src/hybrj1.c  src/lmder.c   src/lmpar.c   src/qform.c   src/r1mpyq.c  src/covar.c src/covar1.c src/lmbc.c
  include/minpack.h src/minpackP.h
  src/f2c/chkder_.c src/f2c/enorm_.c  src/f2c/hybrd1_.c src/f2c/hybrj_.c  src/f2c/lmdif1_.c src/f2c/lmstr1_.c src/f2c/qrfac_.c  src/f2c/r1updt_.c
  src/f2c/dogleg_.c src/f2c/fdjac1_.c src/f2c/hybrd_.c  src/f2c/lmder1_.c src/f2c/lmdif_.c  src/f2c/lmstr_.c  src/f2c/qrsolv_.c src/f2c/rwupdt_.c
  src/f2c/dpmpar_.c src/f2c/fdjac2_.c src/f2c/hybrj1_.c src/f2c/lmder_.c  src/f2c/lmpar_.c  src/f2c/qform_.c  src/f2c/r1mpyq_.c src/f2c/covar_.c
  )
set (cminpack_hdrs
  include/cminpack.h include/cminpackcpp.hpp include/minpack.h)

include (CheckTypeSize)
check_type_size ("double" SIZEOF_DOUBLE)
check_type_size ("long double" SIZEOF_LONG_DOUBLE)

# Library variants, as in the Makefile: the library name is cminpack<v>,
# except for d (cminpack). l is double with USE_BLAS and USE_LAPACK; h is half
# precision (Imath or OpenEXR half), compiled as C++.
set (cminpack_libs)
foreach (v ${CMINPACK_PRECISION})
  if (v STREQUAL "all")
    if (${SIZEOF_LONG_DOUBLE} GREATER ${SIZEOF_DOUBLE})
      list (APPEND cminpack_libs cminpacks cminpack cminpackld)
    else ()
      list (APPEND cminpack_libs cminpacks cminpack)
    endif ()
  elseif (v STREQUAL "d")
    list (APPEND cminpack_libs cminpack)
  elseif (v MATCHES "^(s|ld|h|l)$")
    list (APPEND cminpack_libs cminpack${v})
  else ()
    message (FATAL_ERROR "CMINPACK_PRECISION items must be one of s, d, ld, h, l, all (got '${v}' in '${CMINPACK_PRECISION}')")
  endif ()
endforeach ()
list (REMOVE_DUPLICATES cminpack_libs)
if (NOT cminpack_libs)
  message (FATAL_ERROR "CMINPACK_PRECISION must be one of s, d, ld, h, l, all, or a list of them (got '${CMINPACK_PRECISION}')")
endif ()
if (cminpackld IN_LIST cminpack_libs AND NOT ${SIZEOF_LONG_DOUBLE} GREATER ${SIZEOF_DOUBLE})
  # Microsoft Visual C++ for x86 makes long double a synonym for double
  message (FATAL_ERROR "Compiler does not support long double, or long double is a synonym of double")
endif ()
message (STATUS "Building the libraries: ${cminpack_libs}")

# Compile definition of each variant, and whether it uses BLAS and LAPACK.
set (cminpack_define_s __cminpack_float__)
set (cminpack_define_ld __cminpack_long_double__)
set (cminpack_define_h __cminpack_half__)
foreach (lib ${cminpack_libs})
  set (cminpack_use_blas_${lib} ${USE_BLAS})
  set (cminpack_use_lapack_${lib} ${USE_LAPACK})
endforeach ()
set (cminpack_use_blas_cminpackl ON)
set (cminpack_use_lapack_cminpackl ON)

if (BUILD_SHARED_LIBS)
  message (STATUS "Building shared libraries.")
  if (NOT DEFINED CMAKE_DEBUG_POSTFIX)
    set (CMAKE_DEBUG_POSTFIX _d)
  endif ()
else ()
  message (STATUS "Building static libraries.")
  if (NOT DEFINED CMAKE_RELEASE_POSTFIX)
    set (CMAKE_RELEASE_POSTFIX _s)
  endif ()
  if (NOT DEFINED CMAKE_RELWITHDEBINFO_POSTFIX)
    set (CMAKE_RELWITHDEBINFO_POSTFIX _s)
  endif ()
  if (NOT DEFINED CMAKE_DEBUG_POSTFIX)
    set (CMAKE_DEBUG_POSTFIX _s_d)
  endif ()
  if (NOT DEFINED CMAKE_MINSIZEREL_POSTFIX)
    set (CMAKE_MINSIZEREL_POSTFIX _s)
  endif ()
endif ()
string (TOUPPER "${CMAKE_BUILD_TYPE}" _CMAKE_BUILD_TYPE_UPPER)
set(cminpack_suffix "${CMAKE_${_CMAKE_BUILD_TYPE_UPPER}_POSTFIX}")

if (cminpackl IN_LIST cminpack_libs)
  set (cminpack_blas_reason "CMINPACK_PRECISION contains l (double with BLAS and LAPACK)")
else ()
  set (cminpack_blas_reason "USE_BLAS is ON")
endif ()
if (USE_BLAS OR cminpackl IN_LIST cminpack_libs)
  find_package(BLAS)
  if (NOT BLAS_FOUND)
    message (FATAL_ERROR "${cminpack_blas_reason} but no BLAS library was found. "
      "Install one (e.g. OpenBLAS) or set BLA_VENDOR or BLAS_LIBRARIES.")
  endif ()
  # cminpack calls the C (CBLAS) interface (cblas_dnrm2, cblas_dtrsv, ...).
  # find_package(BLAS) locates a BLAS that may only provide the Fortran
  # interface, so the cblas_* symbols would be missing at link time
  # (undefined reference to `cblas_dnrm2', see issue #12). Detect whether the
  # located BLAS already provides CBLAS, and otherwise add a CBLAS library.
  include (CheckFunctionExists)
  set (CMAKE_REQUIRED_LIBRARIES ${BLAS_LIBRARIES})
  check_function_exists (cblas_dnrm2 CMINPACK_BLAS_HAS_CBLAS)
  unset (CMAKE_REQUIRED_LIBRARIES)
  if (NOT CMINPACK_BLAS_HAS_CBLAS)
    find_library (CBLAS_LIBRARY NAMES cblas openblas blis)
    if (CBLAS_LIBRARY)
      list (APPEND BLAS_LIBRARIES ${CBLAS_LIBRARY})
    else ()
      message (SEND_ERROR
        "${cminpack_blas_reason} but the BLAS found does not provide the CBLAS "
        "interface (cblas_dnrm2). Install a CBLAS library (e.g. libcblas or "
        "OpenBLAS) or point CBLAS_LIBRARY at one.")
    endif ()
  endif ()
  # Accelerate's Fortran BLAS returns double from sdot and snrm2 (the f2c
  # convention), the others return float (#245); see src/cminpackP.h.
  # -DCMINPACK_BLAS_F2C=0|1 overrides the detection.
  if (NOT DEFINED CMINPACK_BLAS_F2C)
    if (BLAS_LIBRARIES MATCHES "Accelerate\\.framework|-framework Accelerate")
      set (CMINPACK_BLAS_F2C 1)
    else ()
      set (CMINPACK_BLAS_F2C 0)
    endif ()
  endif ()
endif ()

if (USE_LAPACK OR cminpackl IN_LIST cminpack_libs)
  find_package(LAPACK)
  if (NOT LAPACK_FOUND)
    if (cminpackl IN_LIST cminpack_libs)
      set (cminpack_lapack_reason "${cminpack_blas_reason}")
    else ()
      set (cminpack_lapack_reason "USE_LAPACK is ON")
    endif ()
    message (FATAL_ERROR "${cminpack_lapack_reason} but no LAPACK library was found. "
      "Install one (e.g. liblapack-dev) or set BLA_VENDOR or LAPACK_LIBRARIES.")
  endif ()
endif ()

# Half precision: the half type of Imath 3 (Imath/half.h, the Imath::Imath
# target of its CMake package) or of OpenEXR 2 (OpenEXR/half.h, libHalf).
# The sources are compiled as C++.
if (cminpackh IN_LIST cminpack_libs)
  enable_language (CXX)
  # same preference as cminpack.h: OpenEXR 2 first, so that the header and
  # the library come from the same install. HALF_INCLUDE_DIR or HALF_LIBRARY
  # set by hand (or cached by an older cminpack: use cmake --fresh) selects
  # the find_path/find_library route. The route is cminpack_half_imath, not
  # Imath_FOUND, which a parent project may have set.
  set (cminpack_half_imath FALSE)
  find_path (HALF_INCLUDE_DIR NAMES OpenEXR/half.h)
  if (NOT HALF_INCLUDE_DIR AND NOT HALF_LIBRARY)
    find_package (Imath CONFIG QUIET)
    if (Imath_FOUND AND TARGET Imath::Imath)
      set (cminpack_half_imath TRUE)
      message (STATUS "Half precision: Imath ${Imath_VERSION} (Imath::Imath)")
    endif ()
  endif ()
  if (NOT cminpack_half_imath)
    find_path (HALF_INCLUDE_DIR NAMES OpenEXR/half.h Imath/half.h)
    find_library (HALF_LIBRARY NAMES Half Half-2_5 Half-2_4 Half-2_3
      Imath Imath-3_2 Imath-3_1 Imath-3_0)
    if (NOT HALF_INCLUDE_DIR OR NOT HALF_LIBRARY)
      message (FATAL_ERROR "CMINPACK_PRECISION contains h (half precision) but "
        "neither Imath nor OpenEXR 2 was found (HALF_INCLUDE_DIR=${HALF_INCLUDE_DIR}, "
        "HALF_LIBRARY=${HALF_LIBRARY}). Install Imath (e.g. libimath-dev), "
        "set Imath_DIR, or set HALF_INCLUDE_DIR and HALF_LIBRARY.")
    endif ()
    message (STATUS "Half precision: ${HALF_INCLUDE_DIR} and ${HALF_LIBRARY}")
  endif ()
  CMINPACK_CXX_SOURCES (cminpackh_srcs ${cminpack_srcs})
endif ()

foreach (cminpack_lib ${cminpack_libs})
  string (REPLACE cminpack "" cminpack_variant ${cminpack_lib})
  if (cminpack_lib STREQUAL cminpackh)
    add_library (${cminpack_lib} ${cminpackh_srcs})
    CMINPACK_HALF_WARNINGS (${cminpack_lib})
  else ()
    add_library (${cminpack_lib} ${cminpack_srcs})
  endif ()
  # the sources use C99 (// comments, sqrtf/sqrtl); the headers stay C89
  target_compile_features (${cminpack_lib} PRIVATE c_std_99)
  if (MSVC)
    # C4190 (C-linkage function returning a C++ class) is an error, so the
    # half variant cannot get extern "C" back (#265)
    target_compile_options (${cminpack_lib} PRIVATE /we4190)
  endif ()
  
  if (OS_WIN AND BUILD_SHARED_LIBS)
    add_custom_command(
      TARGET ${cminpack_lib} POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E copy $<TARGET_FILE:${cminpack_lib}>  ${CMAKE_CURRENT_BINARY_DIR}/examples
    )
  endif ()

  set(PC_CMINPACK_CFLAGS)
  set (cminpack_define ${cminpack_define_${cminpack_variant}})
  if (cminpack_define)
    target_compile_definitions (${cminpack_lib} PUBLIC ${cminpack_define})
    set(PC_CMINPACK_CFLAGS "-D${cminpack_define}")
  endif ()
  set (pc_libs)
  set (PC_CMINPACK_REQUIRES)
  if (cminpack_lib STREQUAL cminpackh AND cminpack_half_imath)
    target_link_libraries (${cminpack_lib} PUBLIC Imath::Imath)
    set (PC_CMINPACK_REQUIRES " Imath")
  elseif (cminpack_lib STREQUAL cminpackh)
    target_include_directories (${cminpack_lib} PUBLIC ${HALF_INCLUDE_DIR})
    target_link_libraries (${cminpack_lib} PUBLIC ${HALF_LIBRARY})
    string (APPEND PC_CMINPACK_CFLAGS " -I${HALF_INCLUDE_DIR}")
    list (APPEND pc_libs ${HALF_LIBRARY})
  endif ()

  if (BUILD_SHARED_LIBS)
    target_compile_definitions (${cminpack_lib} PRIVATE CMINPACK_DLL_EXPORTS)
  else ()
    target_compile_definitions (${cminpack_lib} PUBLIC CMINPACK_NO_DLL)
    string (APPEND PC_CMINPACK_CFLAGS " -DCMINPACK_NO_DLL")
  endif ()

  target_include_directories (${cminpack_lib}
    PUBLIC
      $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
      $<INSTALL_INTERFACE:${CMINPACK_INCLUDE_INSTALL_DIR}/>
    PRIVATE
      ${PROJECT_SOURCE_DIR}/src)

  if (${CMAKE_SYSTEM_NAME} STREQUAL "FreeBSD")
    target_link_libraries (${cminpack_lib} PUBLIC m)
  endif ()

  include (CheckLibraryExists)
  include (CheckFunctionExists)
  check_function_exists (sqrt HAVE_SQRT_NO_LIBM)
  if (NOT HAVE_SQRT_NO_LIBM)
    check_library_exists ("m" sqrt "" HAVE_LIBM)
    if (HAVE_LIBM)
      target_link_libraries (${cminpack_lib} PUBLIC m)
    endif ()
  endif ()

  # Link with BLAS library if requested
  if (cminpack_use_blas_${cminpack_lib})
    if (${cminpack_lib} MATCHES "^cminpack(ld|h)$")
      message (SEND_ERROR "BLAS cannot be used for the ${cminpack_lib} library")
    endif ()
    target_link_libraries (${cminpack_lib} PUBLIC ${BLAS_LIBRARIES})
    set_target_properties (${cminpack_lib} PROPERTIES LINK_FLAGS "${BLAS_LINKER_FLAGS}")
    target_compile_definitions (${cminpack_lib} PRIVATE USE_BLAS
      CMINPACK_BLAS_F2C=${CMINPACK_BLAS_F2C})
    list (APPEND pc_libs ${BLAS_LIBRARIES})
    set (pc_blas_ldflags "${BLAS_LINKER_FLAGS}")
  else ()
    set (pc_blas_ldflags "")
  endif ()

  # Link with LAPACK library if requested (used by qrfac)
  if (cminpack_use_lapack_${cminpack_lib})
    if (${cminpack_lib} MATCHES "^cminpack(ld|h)$")
      message (SEND_ERROR "LAPACK cannot be used for the ${cminpack_lib} library")
    endif ()
    target_link_libraries (${cminpack_lib} PUBLIC ${LAPACK_LIBRARIES})
    target_compile_definitions (${cminpack_lib} PRIVATE USE_LAPACK)
    list (APPEND pc_libs ${LAPACK_LIBRARIES})
    set (pc_lapack_ldflags "${LAPACK_LINKER_FLAGS}")
  else ()
    set (pc_lapack_ldflags "")
  endif ()

  install (TARGETS ${cminpack_lib} EXPORT CMinpackConfig
    LIBRARY DESTINATION ${CMINPACK_LIB_INSTALL_DIR} COMPONENT library
    ARCHIVE DESTINATION ${CMINPACK_LIB_INSTALL_DIR} COMPONENT library
    RUNTIME DESTINATION bin COMPONENT library)
  install (FILES ${cminpack_hdrs} DESTINATION ${CMINPACK_INCLUDE_INSTALL_DIR}
    COMPONENT cminpack_hdrs)

  set_target_properties (${cminpack_lib} PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    VERSION ${CMINPACK_VERSION}
    SOVERSION ${CMINPACK_SOVERSION}
    )

  set (pkg_conf_file ${CMAKE_CURRENT_BINARY_DIR}/${cminpack_lib}.pc)
  if (HAVE_LIBM)
    set (PC_CMINPACK_LIBM "-lm")
  endif ()
  # CMake gives full paths, frameworks, linker flags or bare library names.
  list (REMOVE_DUPLICATES pc_libs)
  set (PC_CMINPACK_LDFLAGS "${pc_blas_ldflags} ${pc_lapack_ldflags}")
  set (PC_CMINPACK_LIBBLAS "")
  foreach (lib ${pc_libs})
    if (lib MATCHES "([^/]+)\\.framework/?$")
      string (APPEND PC_CMINPACK_LIBBLAS " -framework ${CMAKE_MATCH_1}")
    elseif (lib MATCHES "^-" OR IS_ABSOLUTE "${lib}")
      string (APPEND PC_CMINPACK_LIBBLAS " ${lib}")
    else ()
      string (APPEND PC_CMINPACK_LIBBLAS " -l${lib}")
    endif ()
  endforeach ()
  # Make the .pc file relocatable: prefix is relative to its own directory.
  if (IS_ABSOLUTE "${CMINPACK_LIB_INSTALL_DIR}")
    set (PC_CMINPACK_PREFIX "${CMAKE_INSTALL_PREFIX}")
    set (PC_CMINPACK_LIBDIR "${CMINPACK_LIB_INSTALL_DIR}")
  else ()
    file (RELATIVE_PATH pc_to_prefix
      "${CMAKE_INSTALL_PREFIX}/${CMINPACK_LIB_INSTALL_DIR}/pkgconfig" "${CMAKE_INSTALL_PREFIX}")
    string (REGEX REPLACE "/$" "" pc_to_prefix "${pc_to_prefix}")
    set (PC_CMINPACK_PREFIX "\${pcfiledir}/${pc_to_prefix}")
    set (PC_CMINPACK_LIBDIR "\${prefix}/${CMINPACK_LIB_INSTALL_DIR}")
  endif ()
  configure_file (cmake/cminpack.pc.in ${pkg_conf_file} @ONLY)
  install (FILES ${pkg_conf_file}
    DESTINATION ${CMINPACK_LIB_INSTALL_DIR}/pkgconfig/ COMPONENT pkgconfig)

endforeach ()

# CMinpackConfig.cmake loads Imath, if cminpackh needs it, before the targets;
# its components are the installed variants (cminpack is d)
set (cminpack_components)
foreach (cminpack_lib ${cminpack_libs})
  string (REPLACE cminpack "" cminpack_variant ${cminpack_lib})
  if (cminpack_variant STREQUAL "")
    set (cminpack_variant d)
  endif ()
  list (APPEND cminpack_components ${cminpack_variant})
endforeach ()
if (NOT cminpackh IN_LIST cminpack_libs)
  set (cminpack_half_imath FALSE)
endif ()
include (CMakePackageConfigHelpers)
install (EXPORT CMinpackConfig DESTINATION share/cminpack NAMESPACE cminpack::
  FILE CMinpackTargets.cmake)
configure_package_config_file (cmake/CMinpackConfig.cmake.in
  ${CMAKE_CURRENT_BINARY_DIR}/cmake/CMinpackConfig.cmake
  INSTALL_DESTINATION share/cminpack)
# the ABI (SOVERSION 1) is that of every 1.x release
write_basic_package_version_file (
  ${CMAKE_CURRENT_BINARY_DIR}/cmake/CMinpackConfigVersion.cmake
  VERSION ${CMINPACK_VERSION} COMPATIBILITY SameMajorVersion)
install (FILES ${CMAKE_CURRENT_BINARY_DIR}/cmake/CMinpackConfig.cmake
  ${CMAKE_CURRENT_BINARY_DIR}/cmake/CMinpackConfigVersion.cmake
  DESTINATION share/cminpack)

add_subdirectory (examples)
