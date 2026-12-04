# Smoke test for the intensive driver programs (lmddrvc, lmfdrvc, lmsdrvc,
# hyjdrvc, hybdrvc, chkdrvc). They run cminpack on the difficult test problems
# from More, Garbow and Hillstrom, reading the problem set from stdin (INPUT).
#
# Their detailed numeric output is platform- and compiler-dependent (iteration
# counts, termination codes and borderline results differ from machine to
# machine, as the documentation warns), so it is NOT compared against a
# reference. Instead this checks that the driver runs the whole problem set to
# completion, exits successfully, and produces no NaN -- catching crashes,
# hangs (via the ctest timeout) and NaN propagation regressions portably.
#
# Optional variables:
#   EXPECTED_STATUS  exit status the driver must return (default 0). When it is
#                    not 0 (e.g. 1 for a bad input), only the status and
#                    EXPECTED_ERROR are checked.
#   EXPECTED_ERROR   regular expression the driver's stderr must match (unset by
#                    default: stderr is not checked). It ties a non-zero
#                    EXPECTED_STATUS to the check that is meant to fail.
#   EXPECTED_OUTPUT  regular expression the driver's stdout must match (unset
#                    by default).
#   TIMEOUT          seconds after which the driver itself is killed (and the
#                    test fails). Unset by default: the full problem sets are
#                    slow under emulators and in Debug builds, so they rely on
#                    the ctest timeout. Set it for short tests, because ctest
#                    kills this script on timeout but not the driver under it.

# Handle multi-config generators (e.g. Visual Studio): replace the INTDIR
# placeholder in the test path with the actual configuration, as runtest.cmake
# does.
if(NOT "${INTDIR}" STREQUAL ".")
  string(REPLACE "${INTDIR}" "$ENV{CMAKE_CONFIG_TYPE}" TEST "${TEST}")
endif()

if("${EXPECTED_STATUS}" STREQUAL "")
  set(EXPECTED_STATUS 0)
endif()

set(_args)
if(INPUT AND NOT "${INPUT}" STREQUAL "")
  list(APPEND _args INPUT_FILE ${INPUT})
endif()
if(TIMEOUT)
  list(APPEND _args TIMEOUT ${TIMEOUT})
endif()
execute_process(COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${TEST}
  ${_args}
  OUTPUT_FILE ${OUTPUT}
  ERROR_FILE ${OUTPUT}.err
  RESULT_VARIABLE RET)

if(NOT "${RET}" STREQUAL "${EXPECTED_STATUS}")
  message(FATAL_ERROR
    "Driver ${TEST} exited with status ${RET}, expected ${EXPECTED_STATUS}")
endif()
if(NOT "${EXPECTED_ERROR}" STREQUAL "")
  file(READ "${OUTPUT}.err" _err)
  if(NOT _err MATCHES "${EXPECTED_ERROR}")
    message(FATAL_ERROR "Driver ${TEST} exited with status ${RET}, but its "
      "stderr does not match \"${EXPECTED_ERROR}\":\n${_err}")
  endif()
endif()
if(NOT "${EXPECTED_STATUS}" STREQUAL "0")
  message("Driver ${TEST} exited with status ${RET} as expected")
  return()
endif()

file(READ "${OUTPUT}" _out)
string(TOLOWER "${_out}" _out)
# match a standalone nan token (optionally signed), not a substring of a word
if(_out MATCHES "(^|[^a-z])[-+]?nan([^a-z]|$)")
  message(FATAL_ERROR "Driver ${TEST} produced NaN in its output")
endif()

if(NOT "${EXPECTED_OUTPUT}" STREQUAL "" AND NOT _out MATCHES "${EXPECTED_OUTPUT}")
  message(FATAL_ERROR "Driver ${TEST} output does not match "
    "\"${EXPECTED_OUTPUT}\" (see ${OUTPUT})")
endif()

message("Driver ${TEST} ran to completion (no crash, no NaN)")
