macro(GET_OS_INFO)
    string(REGEX MATCH "Linux" OS_LINUX ${CMAKE_SYSTEM_NAME})
    string(REGEX MATCH "BSD" OS_BSD ${CMAKE_SYSTEM_NAME})
    if(WIN32)
        set(OS_WIN TRUE)
    endif(WIN32)

    if(NOT DEFINED CMINPACK_LIB_INSTALL_DIR)
        set(CMINPACK_LIB_INSTALL_DIR "lib")
        if(OS_LINUX)
            include(GNUInstallDirs)
            set(CMINPACK_LIB_INSTALL_DIR ${CMAKE_INSTALL_LIBDIR})
            message (STATUS "Operating system is Linux")
        elseif(OS_BSD)
            message (STATUS "Operating system is BSD")
        elseif(OS_WIN)
            message (STATUS "Operating system is Windows")
        else(OS_LINUX)
            message (STATUS "Operating system is generic Unix")
        endif(OS_LINUX)
    endif(NOT DEFINED CMINPACK_LIB_INSTALL_DIR)
    set(CMINPACK_INCLUDE_INSTALL_DIR
        "include/${PROJECT_NAME_LOWER}-${CMINPACK_MAJOR_VERSION}")
endmacro(GET_OS_INFO)


macro(DISSECT_VERSION)
    # Find version components
    string(REGEX REPLACE "^([0-9]+).*" "\\1"
        CMINPACK_MAJOR_VERSION "${CMINPACK_VERSION}")
    string(REGEX REPLACE "^[0-9]+\\.([0-9]+).*" "\\1"
        CMINPACK_MINOR_VERSION "${CMINPACK_VERSION}")
    string(REGEX REPLACE "^[0-9]+\\.[0-9]+\\.([0-9]+)" "\\1"
        CMINPACK_REVISION_VERSION ${CMINPACK_VERSION})
    string(REGEX REPLACE "^[0-9]+\\.[0-9]+\\.[0-9]+(.*)" "\\1"
        CMINPACK_CANDIDATE_VERSION ${CMINPACK_VERSION})
endmacro(DISSECT_VERSION)


# Set out_var to C++ files that each include one of the C sources given
# (relative to the current source directory; other files are kept as they
# are), to compile them as C++ (the half precision library and its
# tests) while the other targets compile the same sources as C.
function(CMINPACK_CXX_SOURCES out_var)
    set(cxx_srcs)
    foreach(src ${ARGN})
        if(src MATCHES "\\.c$")
            get_filename_component(src_abs "${src}" ABSOLUTE)
            string(REPLACE "/" "_" cxx_name "${src}")
            string(REGEX REPLACE "\\.c$" ".cpp" cxx_name "${cxx_name}")
            set(cxx_src "${CMAKE_CURRENT_BINARY_DIR}/cxx/${cxx_name}")
            set(content "#include \"${src_abs}\"\n")
            set(old "")
            if(EXISTS "${cxx_src}")
                file(READ "${cxx_src}" old)
            endif()
            if(NOT old STREQUAL content)
                file(WRITE "${cxx_src}" "${content}")
            endif()
            list(APPEND cxx_srcs "${cxx_src}")
        else()
            list(APPEND cxx_srcs "${src}")
        endif()
    endforeach()
    set(${out_var} ${cxx_srcs} PARENT_SCOPE)
endfunction()

# MSVC only: silence C4305 and C4244 on a target compiled as C++ for the half
# precision. They flag the double constants and the ints converted to float
# to construct a half (half has a float constructor); the value is rounded to
# half right after, so the conversion to float loses nothing that half keeps.
function(CMINPACK_HALF_WARNINGS target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /wd4305 /wd4244)
    endif()
endfunction()
