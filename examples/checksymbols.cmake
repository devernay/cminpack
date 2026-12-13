# Check that a shared library exports exactly the documented API (issue
# #301): the functions exported from LIB must be those declared in
# cminpack.h, as __cminpack_func__(name), and in minpack.h, as
# __minpack_func__(name).
# Usage: cmake -DNM=<nm> -DLIB=<shared library> -DINCLUDE_DIR=<include>
#   -DPREFIX=<"", s, ld or h> -DAPPLE=<ON|OFF> -P checksymbols.cmake
# Only functions (nm type T) are compared. Data and weak symbols are
# deliberately not: the library exports no data, and the weak symbols of
# the h library are Imath's inline instantiations, not cminpack's.

cmake_minimum_required (VERSION 3.14) # the project's; if (IN_LIST) needs it

# The API names, with the precision prefix of the library.
set (api)
foreach (header cminpack minpack)
  file (READ "${INCLUDE_DIR}/${header}.h" text)
  string (REGEX MATCHALL "__${header}_func__\\([a-z0-9_]+\\)" decls "${text}")
  foreach (decl ${decls})
    string (REGEX REPLACE ".*\\(([a-z0-9_]+)\\)" "\\1" name "${decl}")
    if (NOT name STREQUAL "func") # the macro definition itself
      if (header STREQUAL "minpack")
        set (name "${name}_")
      endif ()
      list (APPEND api "${PREFIX}${name}")
    endif ()
  endforeach ()
endforeach ()
list (REMOVE_DUPLICATES api)
list (LENGTH api napi)
if (napi LESS 50)
  message (FATAL_ERROR "found only ${napi} API names in ${INCLUDE_DIR}")
endif ()

# The exported functions (type T), in the POSIX format "name type value".
if (APPLE)
  set (flags -g -U -P)
else ()
  set (flags -D -g --defined-only -P)
endif ()
execute_process (COMMAND "${NM}" ${flags} "${LIB}"
  OUTPUT_VARIABLE out RESULT_VARIABLE result)
if (NOT result EQUAL 0)
  message (FATAL_ERROR "${NM} ${flags} ${LIB} failed")
endif ()
string (REPLACE "\n" ";" lines "${out}")
set (exported)
set (extra)
foreach (line ${lines})
  if (line MATCHES "^([^ ]+) T ")
    set (sym "${CMAKE_MATCH_1}")
    if (sym MATCHES "^_(init|fini)$")
      continue () # ELF
    endif ()
    if (APPLE) # Mach-O prefixes the C names with _
      string (SUBSTRING "${sym}" 1 -1 sym)
    endif ()
    # The h library is C++: the name of a mangled function is _Z<length><name>.
    if (sym MATCHES "^_Z([0-9]+)")
      string (LENGTH "_Z${CMAKE_MATCH_1}" start)
      string (SUBSTRING "${sym}" ${start} ${CMAKE_MATCH_1} sym)
    endif ()
    list (APPEND exported "${sym}")
    if (NOT sym IN_LIST api)
      list (APPEND extra "${sym}")
    endif ()
  endif ()
endforeach ()
set (missing ${api})
if (exported)
  list (REMOVE_ITEM missing ${exported})
endif ()
if (extra OR missing)
  message (FATAL_ERROR "${LIB}: exported functions not in the API: ${extra}; "
    "API functions not exported: ${missing}")
endif ()
message (STATUS "${LIB}: exports exactly the ${napi} API functions")
