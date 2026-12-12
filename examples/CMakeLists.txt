option (BUILD_EXAMPLES "Build the examples and tests." ON)
option (BUILD_EXAMPLES_FORTRAN "Build the FORTRAN examples and tests." OFF)

if (BUILD_EXAMPLES)
  # the test drivers define their own helpers and macros in each file
  set (CMAKE_UNITY_BUILD OFF)

  # MSVC: scanf, fopen, strcpy and strncpy in the test programs are fine
  # (C4996 deprecation warnings)
  if (MSVC)
    add_compile_definitions (_CRT_SECURE_NO_WARNINGS)
  endif ()

  # Make sure the compiler can find include files from our cminpack library.
  include_directories (${CMINPACK_SOURCE_DIR}/include)

  # Make sure the linker can find the cminpack library once it is built.
  link_directories (${CMINPACK_BINARY_DIR})

  set (FPGM tchkder thybrd thybrd1 thybrj thybrj1 tlmder tlmder1 tlmdif tlmdif1 tlmstr tlmstr1)
  set (CPGM ${FPGM} tfdjac2 tenorm)

  # cmpfiles is used by runtest.cmake to compare test output to the
  # reference with a numeric tolerance (portable across platforms).
  add_executable (cmpfiles cmpfiles.c)
  # Issue #151: FORTRAN D exponents must be compared as numbers.
  add_test (NAME cmpfiles_dexp
    COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:cmpfiles>
      ${CMINPACK_SOURCE_DIR}/examples/testdata/cmpfiles_d_a.txt
      ${CMINPACK_SOURCE_DIR}/examples/testdata/cmpfiles_d_b.txt)

  # Self-test of cmpfiles' default tolerances (see runcmpfilestest.cmake).
  add_test (NAME cmpfiles_selftest COMMAND "${CMAKE_COMMAND}"
    -DCMPFILES=$<TARGET_FILE:cmpfiles>
    -DDIR=${CMINPACK_BINARY_DIR}/examples
    -P "${CMINPACK_SOURCE_DIR}/examples/runcmpfilestest.cmake")

  # inspired by http://www.netlib.org/clapack/clapack-3.2.1-CMAKE/TESTING/CMakeLists.txt
  # except that here we have to compare the output to a reference
  macro(add_minpack_test testname reference)
    set(TEST_OUTPUT "${CMINPACK_BINARY_DIR}/examples/${testname}.out")
    set(TEST_REFERENCE "${CMINPACK_SOURCE_DIR}/examples/ref/${reference}.ref")
    add_test(NAME ${testname} COMMAND "${CMAKE_COMMAND}"
      -DCMAKE_CROSSCOMPILING_EMULATOR=${CMAKE_CROSSCOMPILING_EMULATOR}
      -DTEST=$<TARGET_FILE:${testname}>
      -DOUTPUT=${TEST_OUTPUT} 
      -DREFERENCE=${TEST_REFERENCE} 
      -DCMPFILES=$<TARGET_FILE:cmpfiles>
      -DINTDIR=${CMAKE_CFG_INTDIR}
      -P "${CMINPACK_SOURCE_DIR}/examples/runtest.cmake")
  endmacro()

  # Intensive driver tests: run cminpack on the difficult problems from More,
  # Garbow and Hillstrom, reading the problem set from stdin. Their detailed
  # output is platform/compiler-dependent (iteration counts and termination
  # codes vary), so these are smoke tests -- run to completion, exit 0, no NaN
  # -- rather than reference comparisons (see runsmoke.cmake).
  macro(add_minpack_driver_smoketest testname inputfile)
    add_test(NAME ${testname} COMMAND "${CMAKE_COMMAND}"
      -DCMAKE_CROSSCOMPILING_EMULATOR=${CMAKE_CROSSCOMPILING_EMULATOR}
      -DTEST=$<TARGET_FILE:${testname}>
      -DOUTPUT=${CMINPACK_BINARY_DIR}/examples/${testname}.out
      -DINPUT=${CMINPACK_SOURCE_DIR}/examples/testdata/${inputfile}
      -DINTDIR=${CMAKE_CFG_INTDIR}
      -P "${CMINPACK_SOURCE_DIR}/examples/runsmoke.cmake")
    add_minpack_driver_eoftest(${testname} ${inputfile})
  endmacro()

  # Two tests of a driver's input checks, which must exit with status 1 and
  # the matching message: <driver>_eof, with an empty input (no terminating
  # line of zeros), instead of looping forever; and <driver>_toolarge (below).
  # The driver is killed after 5 s.
  macro(add_minpack_driver_eoftest testname inputfile)
    add_test(NAME ${testname}_eof COMMAND "${CMAKE_COMMAND}"
      -DCMAKE_CROSSCOMPILING_EMULATOR=${CMAKE_CROSSCOMPILING_EMULATOR}
      -DTEST=$<TARGET_FILE:${testname}>
      -DOUTPUT=${CMINPACK_BINARY_DIR}/examples/${testname}_eof.out
      -DINPUT=${CMINPACK_SOURCE_DIR}/examples/testdata/empty.data
      -DEXPECTED_STATUS=1
      "-DEXPECTED_ERROR=bad or missing input line"
      -DTIMEOUT=5
      -DINTDIR=${CMAKE_CFG_INTDIR}
      -P "${CMINPACK_SOURCE_DIR}/examples/runsmoke.cmake")
    set_tests_properties(${testname}_eof PROPERTIES TIMEOUT 30)
    # A problem larger than the driver's arrays (n = 41, or 11 for chkdrv)
    # must also be rejected with exit status 1 (#213); toolarge_<input> has
    # the input format of <input>.
    add_test(NAME ${testname}_toolarge COMMAND "${CMAKE_COMMAND}"
      -DCMAKE_CROSSCOMPILING_EMULATOR=${CMAKE_CROSSCOMPILING_EMULATOR}
      -DTEST=$<TARGET_FILE:${testname}>
      -DOUTPUT=${CMINPACK_BINARY_DIR}/examples/${testname}_toolarge.out
      -DINPUT=${CMINPACK_SOURCE_DIR}/examples/testdata/toolarge_${inputfile}
      -DEXPECTED_STATUS=1
      "-DEXPECTED_ERROR=problem out of range"
      -DTIMEOUT=5
      -DINTDIR=${CMAKE_CFG_INTDIR}
      -P "${CMINPACK_SOURCE_DIR}/examples/runsmoke.cmake")
    set_tests_properties(${testname}_toolarge PROPERTIES TIMEOUT 30)
  endmacro()

  # chkdrv on problems 8 (n = 5), 3, 8 (n = 10) (testdata/subset_chkder.data):
  # the summary must count 2 problems and list problems 3 and 8 only, in that
  # order, with the last results of problem 8 (n = 10) (#220).
  # The output is lowercased before matching.
  set(CHKDRV_SUBSET_SUMMARY "summary of +2 tests of chkder[^0-9]+3 +2 +f +[-+0-9.e]+ +[-+0-9.e]+[^0-9]+8 +10 +t +[-+0-9.e]+ +[-+0-9.e]+[^0-9]*$")
  macro(add_chkdrv_subsettest testname)
    add_test(NAME ${testname}_subset COMMAND "${CMAKE_COMMAND}"
      -DCMAKE_CROSSCOMPILING_EMULATOR=${CMAKE_CROSSCOMPILING_EMULATOR}
      -DTEST=$<TARGET_FILE:${testname}>
      -DOUTPUT=${CMINPACK_BINARY_DIR}/examples/${testname}_subset.out
      -DINPUT=${CMINPACK_SOURCE_DIR}/examples/testdata/subset_chkder.data
      "-DEXPECTED_OUTPUT=${CHKDRV_SUBSET_SUMMARY}"
      -DTIMEOUT=5
      -DINTDIR=${CMAKE_CFG_INTDIR}
      -P "${CMINPACK_SOURCE_DIR}/examples/runsmoke.cmake")
    set_tests_properties(${testname}_subset PROPERTIES TIMEOUT 30)
  endmacro()

  # The C++ wrapper tests are only built if a C++ compiler is available,
  # since cminpack itself is C.
  include (CheckLanguage)
  check_language (CXX)
  if (CMAKE_CXX_COMPILER)
    enable_language (CXX)
    include (CheckCCompilerFlag)
    check_c_compiler_flag ("-fno-unwind-tables -fno-asynchronous-unwind-tables"
      CMINPACK_C_NO_UNWIND_TABLES)
  endif ()

  # The tests below are defined for each library built, with the prefix of
  # the Makefile and of the reference files: tlmdifc, stlmdifc, ldtlmdifc,
  # htlmdifc, ltlmdifc.
  find_package (OpenMP COMPONENTS C QUIET)

  # The long double references ref/ld*.ref come from the x86 80-bit format
  # (64-bit mantissa). Where long double is IEEE quad precision (113 bits,
  # e.g. Linux on aarch64 or s390x), the solvers take other paths, and the
  # references are in ref/quad: quad is computed in software, so it gives the
  # same results everywhere. Other formats have no long double references.
  include (CheckCSourceCompiles)
  foreach (digits 64 113)
    check_c_source_compiles ("#include <float.h>
      #if LDBL_MANT_DIG != ${digits}
      #error
      #endif
      int main (void) { return 0; }" LDBL_MANT_DIG_${digits})
  endforeach ()

  # A test program linked with the library lib. For the half precision
  # library, the program is compiled as C++, like the library.
  function (add_cminpack_executable name lib)
    set (srcs ${ARGN})
    if (lib STREQUAL cminpackh)
      CMINPACK_CXX_SOURCES (srcs ${srcs})
    endif ()
    add_executable (${name} ${srcs})
    if (lib STREQUAL cminpackh)
      CMINPACK_HALF_WARNINGS (${name})
    elseif (lib STREQUAL cminpacks AND MSVC)
      # The tests share their sources with the double ones: their double
      # constants (C4305) and double expressions (C4244) assigned to float are
      # rounded once to float, which is what the single precision tests mean.
      target_compile_options (${name} PRIVATE /wd4305 /wd4244)
    endif ()
    target_link_libraries (${name} ${lib})
  endfunction ()

  foreach (lib ${cminpack_libs})
    string (REPLACE cminpack "" p ${lib})
    set (ref ${p})
    set (with_ref TRUE)
    if (lib STREQUAL cminpackld AND LDBL_MANT_DIG_113)
      set (ref quad/ld)
    elseif (lib STREQUAL cminpackld AND NOT LDBL_MANT_DIG_64)
      message (STATUS "No ld reference outputs for this long double format: the ld tests that compare with a reference are not run")
      set (with_ref FALSE)
    endif ()

    foreach (source ${CPGM})
      foreach (test ${source}_ ${source}c)
        add_cminpack_executable (${p}${test} ${lib} ${test}.c)
        if (with_ref)
          add_minpack_test(${p}${test} ${ref}${source}c)
        endif ()
      endforeach ()
    endforeach()

    # The box variants, and the IBM driver (both use the ibmdpdrc reference).
    add_cminpack_executable (${p}tchkderc_box ${lib} tchkderc_box.c)
    add_cminpack_executable (${p}tlmderc_box ${lib} tlmderc_box.c)
    add_cminpack_executable (${p}thybrjc_box ${lib} thybrjc_box.c)
    add_cminpack_executable (${p}ibmdpdrc ${lib} ibmdpdr.c machar.c)
    add_cminpack_executable (${p}ibmdpdr_ ${lib} ibmdpdr_.c machar.c)
    foreach (test tchkderc_box tlmderc_box thybrjc_box ibmdpdrc ibmdpdr_)
      string (REPLACE ibmdpdr_ ibmdpdrc reference ${test})
      if (with_ref)
        add_minpack_test (${p}${test} ${ref}${reference})
      endif ()
    endforeach ()

    # Half precision skips a few of the tests below, each with its reason.
    set (half FALSE)
    if (lib STREQUAL cminpackh)
      set (half TRUE)
    endif ()

    # lmder and hybrj with a parallel finite-difference Jacobian (OpenMP if
    # available)
    add_cminpack_executable (${p}tlmderfd ${lib} tlmderfd.c)
    if (OpenMP_C_FOUND AND NOT half) # h is C++: no OpenMP_C, runs serially
      target_link_libraries (${p}tlmderfd OpenMP::OpenMP_C)
    endif ()
    add_test (NAME ${p}tlmderfd
      COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}tlmderfd>)
    add_cminpack_executable (${p}thybrjfd ${lib} thybrjfd.c)
    if (OpenMP_C_FOUND AND NOT half) # h is C++: no OpenMP_C, runs serially
      target_link_libraries (${p}thybrjfd OpenMP::OpenMP_C)
    endif ()
    add_test (NAME ${p}thybrjfd
      COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}thybrjfd>)

    # Bounded solvers lmder_bc, lmdif_bc and lmstr_bc (issue #204):
    # self-checking API tests and bound-constrained test problems. See
    # tlmbcc.c.
    add_cminpack_executable (${p}tlmbcc ${lib} tlmbcc.c ssqfcn.c ssqjac.c
      ssqipt.c vecfcn.c vecjac.c)
    add_test (NAME ${p}tlmbcc
      COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}tlmbcc>)

    # Non-finite function and Jacobian values (#215): info = 0 at the start,
    # a failed step later. See tnonfinite.c.
    add_cminpack_executable (${p}tnonfinite ${lib} tnonfinite.c)
    add_test (NAME ${p}tnonfinite
      COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}tnonfinite>)

    # dpmpar(1) must be the machine precision. See tissue198.c.
    if (NOT half) # its expected dpmpar(1) has no half case (DBL_MANT_DIG)
      add_cminpack_executable (${p}tissue198 ${lib} tissue198.c)
      add_test (NAME ${p}tissue198
        COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}tissue198>)
    endif ()

    # Self-checking regression test for issue #76 (non-convergence / NaN in
    # lmpar on a zero-residual problem). It needs no reference file: it exits
    # non-zero if any solver fails to converge, produces NaN/Inf, or runs up to
    # maxfev. See tissue76.c.
    add_cminpack_executable (${p}tissue76 ${lib} tissue76.c)
    add_test (NAME ${p}tissue76
      COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}tissue76>)

    # Self-checking test for the branch order of enorm (#210): enorm and
    # enorm_ must give the result of the previous three-bucket loop on
    # random, boundary and special vectors, within the rounding differences
    # that FMA contraction can cause (#235), and exactly where no rounding
    # can differ. With USE_BLAS, enorm is nrm2 and only enorm_ is checked.
    # See tenormfast.c.
    add_cminpack_executable (${p}tenormfast ${lib} tenormfast.c)
    if (cminpack_use_blas_${lib})
      target_compile_definitions (${p}tenormfast PRIVATE USE_BLAS)
    endif ()
    add_test (NAME ${p}tenormfast
      COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}tenormfast>)

    # Self-checking regression test for issue #81: a negative value returned by
    # the user function while lmstr computes a Jacobian row must be returned as
    # info (it was reported as 0). See tissue81.c.
    add_cminpack_executable (${p}tissue81 ${lib} tissue81.c)
    add_test (NAME ${p}tissue81
      COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}tissue81>)

    add_cminpack_executable (${p}tissue88 ${lib} tissue88.c)
    add_test (NAME ${p}tissue88
      COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}tissue88>)

    add_cminpack_executable (${p}tissue87 ${lib} tissue87.c)
    add_test (NAME ${p}tissue87
      COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}tissue87>)

    # Issue #84: qrfac must not read past the end of a when m < n.
    add_cminpack_executable (${p}tissue84 ${lib} tissue84.c)
    add_test (NAME ${p}tissue84
      COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}tissue84>)

    # Issue #85: qrfac with pivot=0 must allow wa to coincide with rdiag.
    add_cminpack_executable (${p}tissue85 ${lib} tissue85.c)
    add_test (NAME ${p}tissue85
      COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}tissue85>)

    # The low-level routines must be exported from a Windows DLL (issue #91).
    add_cminpack_executable (${p}tlowlevel ${lib} tlowlevel.c)
    add_test (NAME ${p}tlowlevel
      COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}tlowlevel>)

    # A shared library must export exactly the API, not the internal
    # functions of cminpackP.h (issue #301). See checksymbols.cmake. Only
    # ELF and Mach-O: Cygwin (no WIN32) auto-exports every global of a DLL,
    # and nm cannot list the exports of a PE DLL.
    if (BUILD_SHARED_LIBS AND CMAKE_EXECUTABLE_FORMAT MATCHES "^(ELF|MACHO)$"
        AND CMAKE_NM)
      set (func_prefix ${p})
      if (lib STREQUAL cminpackl)
        set (func_prefix "") # double precision, the names of cminpack
      endif ()
      add_test (NAME ${p}checksymbols COMMAND "${CMAKE_COMMAND}"
        "-DNM=${CMAKE_NM}" "-DLIB=$<TARGET_FILE:${lib}>"
        "-DINCLUDE_DIR=${CMINPACK_SOURCE_DIR}/include"
        "-DPREFIX=${func_prefix}" "-DAPPLE=${APPLE}"
        -P "${CMINPACK_SOURCE_DIR}/examples/checksymbols.cmake")
    endif ()

    add_cminpack_executable (${p}tissue89 ${lib} tissue89.c)
    add_test (NAME ${p}tissue89
      COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}tissue89>)

    if (CMAKE_CXX_COMPILER)
      # C++ wrapper test (issue #74): accept lambdas/functors/std::function.
      if (NOT half) # its tolerances assume at least float precision
        add_cminpack_executable (${p}tcppwrap ${lib} tcppwrap.cpp)
        add_test (NAME ${p}tcppwrap
          COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}tcppwrap>)
      endif ()

      # Issue #94: link this test with a copy of cminpack built without unwind
      # tables, so that an exception unwinding through C calls std::terminate.
      get_target_property (_lib_srcs ${lib} SOURCES)
      set (_srcs) # relative to the top source directory, except for h
      foreach (_src ${_lib_srcs})
        if (NOT IS_ABSOLUTE ${_src})
          set (_src ${CMINPACK_SOURCE_DIR}/${_src})
        endif ()
        list (APPEND _srcs ${_src})
      endforeach ()
      add_library (${p}cminpack_nounwind STATIC EXCLUDE_FROM_ALL ${_srcs})
      target_include_directories (${p}cminpack_nounwind PUBLIC
        ${CMINPACK_SOURCE_DIR}/include PRIVATE ${CMINPACK_SOURCE_DIR}/src)
      if (half)
        CMINPACK_HALF_WARNINGS (${p}cminpack_nounwind)
      endif ()
      if (MSVC)
        target_compile_options (${p}cminpack_nounwind PRIVATE /we4190)
      endif ()
      if (half AND NOT cminpack_half_imath)
        target_include_directories (${p}cminpack_nounwind PUBLIC
          ${HALF_INCLUDE_DIR})
      endif ()
      target_compile_definitions (${p}cminpack_nounwind PUBLIC CMINPACK_NO_DLL
        $<TARGET_PROPERTY:${lib},INTERFACE_COMPILE_DEFINITIONS>)
      target_link_libraries (${p}cminpack_nounwind PUBLIC
        $<TARGET_PROPERTY:${lib},LINK_LIBRARIES>)
      if (CMINPACK_C_NO_UNWIND_TABLES)
        target_compile_options (${p}cminpack_nounwind PRIVATE
          -fno-unwind-tables -fno-asynchronous-unwind-tables)
      endif ()
      add_executable (${p}tcppwrap_except tcppwrap_except.cpp)
      if (half)
        CMINPACK_HALF_WARNINGS (${p}tcppwrap_except)
      endif ()
      target_link_libraries (${p}tcppwrap_except ${p}cminpack_nounwind)
      add_test (NAME ${p}tcppwrap_except
        COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:${p}tcppwrap_except>)
    endif ()

    add_cminpack_executable (${p}lmddrvc ${lib} lmddrv.c ssqipt.c ssqfcn.c ssqjac.c)
    add_cminpack_executable (${p}lmfdrvc ${lib} lmfdrv.c ssqipt.c ssqfcn.c)
    add_cminpack_executable (${p}lmsdrvc ${lib} lmsdrv.c ssqipt.c ssqfcn.c ssqjac.c)
    add_cminpack_executable (${p}hyjdrvc ${lib} hyjdrv.c neqipt.c vecfcn.c vecjac.c)
    add_cminpack_executable (${p}hybdrvc ${lib} hybdrv.c neqipt.c vecfcn.c)
    add_cminpack_executable (${p}chkdrvc ${lib} chkdrv.c neqipt.c vecfcn.c errjac.c)
    if (half) # the driver problems overflow half (NaN): input checks only
      foreach (drv lmddrvc lmfdrvc lmsdrvc)
        add_minpack_driver_eoftest (${p}${drv} ssq.data)
      endforeach ()
      foreach (drv hyjdrvc hybdrvc)
        add_minpack_driver_eoftest (${p}${drv} neq.data)
      endforeach ()
      add_minpack_driver_eoftest (${p}chkdrvc chkder.data)
    else ()
      add_minpack_driver_smoketest (${p}lmddrvc ssq.data)
      add_minpack_driver_smoketest (${p}lmfdrvc ssq.data)
      add_minpack_driver_smoketest (${p}lmsdrvc ssq.data)
      add_minpack_driver_smoketest (${p}hyjdrvc neq.data)
      add_minpack_driver_smoketest (${p}hybdrvc neq.data)
      add_minpack_driver_smoketest (${p}chkdrvc chkder.data)
    endif ()
    add_chkdrv_subsettest (${p}chkdrvc)
  endforeach ()

  # built from the enorm sources: cminpackld is not built everywhere
  add_executable (tissue82 tissue82.c
    ${CMINPACK_SOURCE_DIR}/src/enorm.c ${CMINPACK_SOURCE_DIR}/src/f2c/enorm_.c)
  target_compile_definitions (tissue82 PRIVATE __cminpack_long_double__ CMINPACK_NO_DLL)
  target_include_directories (tissue82 PRIVATE ${CMINPACK_SOURCE_DIR}/src)
  if (HAVE_LIBM)
    target_link_libraries (tissue82 m)
  endif ()
  add_test (NAME tissue82
    COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:tissue82>)

  # BLAS calls must pass __cminpack_blasint__ (here long), not int: compile only
  if (CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    # a target, so that CMake passes the SDK and flags, as for the libraries
    file (GLOB CMINPACK_C_SOURCES ${CMINPACK_SOURCE_DIR}/src/*.c)
    add_library (blasint_types OBJECT EXCLUDE_FROM_ALL ${CMINPACK_C_SOURCES})
    target_compile_definitions (blasint_types PRIVATE
      USE_BLAS __cminpack_blasint__=long CMINPACK_NO_DLL)
    target_compile_features (blasint_types PRIVATE c_std_99)
    target_compile_options (blasint_types PRIVATE
      -Werror=incompatible-pointer-types)
    target_include_directories (blasint_types PRIVATE
      ${CMINPACK_SOURCE_DIR}/include ${CMINPACK_SOURCE_DIR}/src)
    add_test (NAME blasint_types
      COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR}
        --target blasint_types --config $<CONFIG>)
  endif ()

  # checks the test helpers with double precision reference values
  if (TARGET cminpack)
    add_executable (tissue95 tissue95.c vecfcn.c vecjac.c errjac.c)
    target_link_libraries (tissue95 cminpack)
    add_test (NAME tissue95
      COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:tissue95>)

    add_executable (tissue96 tissue96.c errjac.c)
    target_link_libraries (tissue96 cminpack)
    add_test (NAME tissue96
      COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} $<TARGET_FILE:tissue96>)
  endif ()

  if (CMAKE_CXX_COMPILER)
    # Issue #93: a const functor with a non-const operator() must not compile.
    add_library (tcppwrap_const OBJECT EXCLUDE_FROM_ALL tcppwrap_const.cpp)
    add_test (NAME tcppwrap_const
      COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR}
        --target tcppwrap_const --config $<CONFIG>)
    set_tests_properties (tcppwrap_const PROPERTIES WILL_FAIL TRUE)
    # and the same file with a const operator() must compile
    add_library (tcppwrap_const_ok OBJECT EXCLUDE_FROM_ALL tcppwrap_const.cpp)
    target_compile_definitions (tcppwrap_const_ok PRIVATE CONST_OPERATOR)
    add_test (NAME tcppwrap_const_ok
      COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR}
        --target tcppwrap_const_ok --config $<CONFIG>)
  endif ()

  # Cross-check: run each cminpack driver (pure-C and f2c) and require, via
  # examples/driver_check.py, that it converges on every problem the committed
  # FORTRAN reference (examples/ref/*.fortran.ref) converges on. Where FORTRAN
  # itself does not converge -- the deliberately-extreme problems -- a different
  # result is accepted (both are valid). This is a real regression gate against
  # the original FORTRAN MINPACK, and needs NO Fortran compiler (the reference is
  # checked in). Iteration-count / last-digit differences, and differences on
  # problems FORTRAN does not converge, are ignored (see README.md, "Numerical
  # differences from FORTRAN MINPACK"). Needs Python 3; if none is found the
  # cross-check tests are skipped (the rest of the build is unaffected). The
  # FORTRAN reference is double precision, so only the double library is checked.
  option (CMINPACK_CROSSCHECK "Add the FORTRAN-reference cross-check tests (needs Python 3)." ON)
  find_package (Python3 COMPONENTS Interpreter QUIET)
  if (CMINPACK_CROSSCHECK AND Python3_Interpreter_FOUND AND TARGET cminpack)
    add_executable (lmddrv_ lmddrv_.c ssqipt.c ssqfcn.c ssqjac.c)
    add_executable (lmfdrv_ lmfdrv_.c ssqipt.c ssqfcn.c)
    add_executable (lmsdrv_ lmsdrv_.c ssqipt.c ssqfcn.c ssqjac.c)
    add_executable (hyjdrv_ hyjdrv_.c neqipt.c vecfcn.c vecjac.c)
    add_executable (hybdrv_ hybdrv_.c neqipt.c vecfcn.c)
    add_executable (chkdrv_ chkdrv_.c neqipt.c vecfcn.c errjac.c)
    foreach (drv lmddrv_ lmfdrv_ lmsdrv_ hyjdrv_ hybdrv_ chkdrv_)
      target_link_libraries (${drv} cminpack)
    endforeach ()
    foreach (drv lmddrv_ lmfdrv_ lmsdrv_)
      add_minpack_driver_eoftest (${drv} ssq.data)
    endforeach ()
    foreach (drv hyjdrv_ hybdrv_)
      add_minpack_driver_eoftest (${drv} neq.data)
    endforeach ()
    add_minpack_driver_eoftest (chkdrv_ chkder.data)
    add_chkdrv_subsettest (chkdrv_)

    # Extra exclusions applied ONLY to BLAS/LAPACK builds. Those use a different
    # numeric path (cblas_dnrm2 in enorm, LAPACK qrfac/qrsolv) that can flip a
    # different set of extreme coin-flip problems than the plain build, and the
    # exact set depends on the BLAS/LAPACK implementation. Kept separate from
    # crosscheck_exclude.txt so the plain-build gate stays strict on problems
    # that only BLAS/LAPACK flips.
    set (CROSSCHECK_BLAS_EXCLUDE "")
    if (USE_BLAS OR USE_LAPACK)
      set (CROSSCHECK_BLAS_EXCLUDE
        -DEXCLUDE_FILE_BLAS=${CMINPACK_SOURCE_DIR}/examples/crosscheck_exclude_blas.txt)
    endif ()

    # name : driver target : input data : committed FORTRAN reference
    macro (add_crosscheck name exe inputfile ref)
      add_test (NAME ${name} COMMAND "${CMAKE_COMMAND}"
        -DCMAKE_CROSSCOMPILING_EMULATOR=${CMAKE_CROSSCOMPILING_EMULATOR}
        -DDRIVER=$<TARGET_FILE:${exe}>
        -DINPUT=${CMINPACK_SOURCE_DIR}/examples/testdata/${inputfile}
        -DOUTPUT=${CMINPACK_BINARY_DIR}/examples/${name}.out
        -DREF=${CMINPACK_SOURCE_DIR}/examples/ref/${ref}
        -DPYTHON=${Python3_EXECUTABLE}
        -DDRIVER_CHECK=${CMINPACK_SOURCE_DIR}/examples/driver_check.py
        -DEXCLUDE_FILE=${CMINPACK_SOURCE_DIR}/examples/crosscheck_exclude.txt
        ${CROSSCHECK_BLAS_EXCLUDE}
        -DINTDIR=${CMAKE_CFG_INTDIR}
        -P "${CMINPACK_SOURCE_DIR}/examples/runcrosscheck.cmake")
    endmacro ()

    # Gate both the pure-C (...c) and f2c (..._) builds against the FORTRAN ref.
    add_crosscheck (crosscheck_lmddrvc lmddrvc ssq.data    lmddrv.fortran.ref)
    add_crosscheck (crosscheck_lmddrv_ lmddrv_ ssq.data    lmddrv.fortran.ref)
    add_crosscheck (crosscheck_lmfdrvc lmfdrvc ssq.data    lmfdrv.fortran.ref)
    add_crosscheck (crosscheck_lmfdrv_ lmfdrv_ ssq.data    lmfdrv.fortran.ref)
    add_crosscheck (crosscheck_lmsdrvc lmsdrvc ssq.data    lmsdrv.fortran.ref)
    add_crosscheck (crosscheck_lmsdrv_ lmsdrv_ ssq.data    lmsdrv.fortran.ref)
    add_crosscheck (crosscheck_hyjdrvc hyjdrvc neq.data    hyjdrv.fortran.ref)
    add_crosscheck (crosscheck_hyjdrv_ hyjdrv_ neq.data    hyjdrv.fortran.ref)
    add_crosscheck (crosscheck_hybdrvc hybdrvc neq.data    hybdrv.fortran.ref)
    add_crosscheck (crosscheck_hybdrv_ hybdrv_ neq.data    hybdrv.fortran.ref)
    add_crosscheck (crosscheck_chkdrvc chkdrvc chkder.data chkdrv.fortran.ref)
    add_crosscheck (crosscheck_chkdrv_ chkdrv_ chkder.data chkdrv.fortran.ref)
    add_test (NAME test_driver_check COMMAND ${Python3_EXECUTABLE}
      "${CMINPACK_SOURCE_DIR}/examples/test_driver_check.py")
    message (STATUS "cminpack tests: FORTRAN-reference cross-check ENABLED (Python 3 found).")
  elseif (CMINPACK_CROSSCHECK AND NOT Python3_Interpreter_FOUND)
    # Python 3 is NOT required to build cminpack, nor for the standard tests
    # (which use the C tool cmpfiles) or the driver smoke tests (pure CMake). It
    # is only needed for the FORTRAN-reference cross-check, so we skip just that
    # part and let everything else run.
    message (WARNING
      "Python 3 was not found: the FORTRAN-reference cross-check tests are "
      "SKIPPED. The build and the rest of the test suite (standard tests + "
      "driver smoke tests) are unaffected, but `ctest` coverage is INCOMPLETE "
      "-- it will not verify that cminpack converges wherever FORTRAN MINPACK "
      "does. Install Python 3 (or use the Makefile's `make check`) for full "
      "coverage.")
  endif ()
endif ()

if (BUILD_EXAMPLES_FORTRAN AND TARGET cminpack)
  enable_language (Fortran OPTIONAL)
  if (CMAKE_Fortran_COMPILER_WORKS)
    foreach (FPGM_item ${FPGM})
      list (APPEND FPGM_SRCS ${CMINPACK_SOURCE_DIR}/examples/${FPGM_item}.f)
    endforeach (FPGM_item ${FPGM})

    # add the executable that will do the generation
    add_executable (genf77tests genf77tests.c)
    add_custom_command (
      OUTPUT ${FPGM_SRCS}
      COMMAND $<TARGET_FILE:genf77tests> ${CMINPACK_SOURCE_DIR}/docs/minpack-documentation.txt
      WORKING_DIRECTORY ${CMINPACK_SOURCE_DIR}/examples
      DEPENDS genf77tests
      MAIN_DEPENDENCY ${CMINPACK_SOURCE_DIR}/docs/minpack-documentation.txt
      )
    foreach (source ${FPGM})
      add_executable (${source} ${source}.f)
      target_link_libraries (${source} cminpack)
      add_minpack_test(${source} ${source})
    endforeach ()
    # Pure-FORTRAN lmsdrv: lmsdrv.f with FORTRAN MINPACK
    set (_f ${CMINPACK_SOURCE_DIR}/fortran)
    add_executable (lmsdrv lmsdrv.f ssqipt.f ssqfcn.f ssqjac.f ${_f}/lmstr1.f
      ${_f}/lmstr.f ${_f}/lmpar.f ${_f}/qrfac.f ${_f}/qrsolv.f ${_f}/rwupdt.f
      ${_f}/enorm.f ${_f}/dpmpar.f)
    # start locals as NaN, so a value lost between calls cannot pass by luck
    if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
      target_compile_options (lmsdrv PRIVATE -finit-real=snan)
    endif ()
    if (COMMAND add_crosscheck)
      add_crosscheck (crosscheck_lmsdrv lmsdrv ssq.data lmsdrv.fortran.ref)
    endif ()
  endif ()
endif ()

