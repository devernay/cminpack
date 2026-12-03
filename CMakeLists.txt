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
set (CMINPACK_PRECISION "all" CACHE STRING "Precision variants to build ('s', 'd', 'ld', 'all')")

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

if ("${CMINPACK_PRECISION}" STREQUAL "s")
  message (STATUS "Building for single precision (float).")
  set (cminpack_libs cminpacks)
elseif ("${CMINPACK_PRECISION}" STREQUAL "d")
  message (STATUS "Building for double precision (double).")
  set (cminpack_libs cminpack)
elseif ("${CMINPACK_PRECISION}" STREQUAL "ld")
  if (${SIZEOF_LONG_DOUBLE} GREATER ${SIZEOF_DOUBLE})
    message (STATUS "Building for extended precision (long double).")
    set (cminpack_libs cminpackld)
  else ()
    # Microsoft Visual C++ for x86 makes long double a synonym for double
    message (FATAL_ERROR "Compiler does not support long double, or long double is a synonym of double")
  endif ()
elseif ("${CMINPACK_PRECISION}" STREQUAL "all")
  if (${SIZEOF_LONG_DOUBLE} GREATER ${SIZEOF_DOUBLE})
    message (STATUS "Building for single precision (float), double precision (double) and extended precision (long double).")
    set (cminpack_libs cminpacks;cminpack;cminpackld)
  else ()
    message (STATUS "Building for single precision (float) and double precision (double).")
    set (cminpack_libs cminpacks;cminpack)
  endif ()
else ()
  message (FATAL_ERROR "CMINPACK_PRECISION must be one of s, d, ld, all (got '${CMINPACK_PRECISION}')")
endif ()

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

if (USE_BLAS)
  find_package(BLAS REQUIRED)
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
        "USE_BLAS is ON but the BLAS found does not provide the CBLAS "
        "interface (cblas_dnrm2). Install a CBLAS library (e.g. libcblas or "
        "OpenBLAS) or point CBLAS_LIBRARY at one.")
    endif ()
  endif ()
endif ()

if (USE_LAPACK)
  find_package(LAPACK REQUIRED)
endif ()

foreach (cminpack_lib ${cminpack_libs})
  add_library (${cminpack_lib} ${cminpack_srcs})
  # the sources use C99 (// comments, sqrtf/sqrtl); the headers stay C89
  target_compile_features (${cminpack_lib} PRIVATE c_std_99)
  
  if (OS_WIN AND BUILD_SHARED_LIBS)
    add_custom_command(
      TARGET ${cminpack_lib} POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E copy $<TARGET_FILE:${cminpack_lib}>  ${CMAKE_CURRENT_BINARY_DIR}/examples
    )
  endif ()

  set(PC_CMINPACK_CFLAGS)
  if (${cminpack_lib} STREQUAL "cminpacks")
    target_compile_definitions (cminpacks PUBLIC __cminpack_float__)
    set(PC_CMINPACK_CFLAGS "-D__cminpack_float__")
  elseif (${cminpack_lib} STREQUAL "cminpackld")
    target_compile_definitions (cminpackld PUBLIC __cminpack_long_double__)
    set(PC_CMINPACK_CFLAGS "-D__cminpack_long_double__")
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
  if (USE_BLAS)
    if (${cminpack_lib} STREQUAL cminpackld)
      message (SEND_ERROR "BLAS cannot be used for the extended precision version")
    endif ()
    target_link_libraries (${cminpack_lib} PUBLIC ${BLAS_LIBRARIES})
    set_target_properties (${cminpack_lib} PROPERTIES LINK_FLAGS "${BLAS_LINKER_FLAGS}")
    target_compile_definitions (${cminpack_lib} PRIVATE USE_BLAS)
  endif ()

  # Link with LAPACK library if requested (used by qrfac)
  if (USE_LAPACK)
    if (${cminpack_lib} STREQUAL cminpackld)
      message (SEND_ERROR "LAPACK cannot be used for the extended precision version")
    endif ()
    target_link_libraries (${cminpack_lib} PUBLIC ${LAPACK_LIBRARIES})
    target_compile_definitions (${cminpack_lib} PRIVATE USE_LAPACK)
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
  set (pc_libs ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
  list (REMOVE_DUPLICATES pc_libs)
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
  set (PC_CMINPACK_LDFLAGS "${BLAS_LINKER_FLAGS} ${LAPACK_LINKER_FLAGS}")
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

install (EXPORT CMinpackConfig DESTINATION share/cminpack NAMESPACE cminpack::)

add_subdirectory (examples)
