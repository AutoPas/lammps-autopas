option(PKG_USER-AUTOPAS "Enable AutoPas support" ON)

if (PKG_USER-AUTOPAS)

    if (CMAKE_VERSION VERSION_LESS "3.16")
        message(FATAL_ERROR "For the AutoPas package you need at least cmake-3.16")
    endif ()

    enable_language(C)
    set(CMAKE_CXX_STANDARD 17)
    set(CMAKE_CXX_STANDARD_REQUIRED ON)

    ######### 1. Clone and build AutoPas library #########

    # Enable FetchContent CMake module
    include(FetchContent)

    # Select https (default) or ssh path.
    set(autopasRepoPath https://github.com/AutoPas/AutoPas.git)
    if (GIT_SUBMODULES_SSH)
        set(autopasRepoPath git@github.com:AutoPas/AutoPas.git)
    endif ()

    # Final version of 2 Body AutoPas
    set(AUTOPAS_TAG v2.0.0 CACHE STRING "AutoPas Git tag or commit id to use")

    # spdlog must use LAMMPS's own fmt library (src/fmt).
    # AutoPas includes spdlog in its public headers, and every AUTOPAS package file
    # includes LAMMPS's fmt first (through pointers.h). spdlog's bundled copy of fmt
    # has the same include guards and namespace, so the two copies cannot be used in
    # the same file. spdlog 1.9.2, which AutoPas v2.0.0 bundles, does not work with
    # fmt 10, so spdlog 1.17.0 is declared here: FetchContent uses the first
    # declaration of a name, so AutoPas builds this spdlog instead of its own.
    # The fmt functions are compiled into the lammps target (fmtlib_format.cpp).

    # Remove this block, the spdlog declaration and the PATCH_COMMAND below (with
    # AutoPasFmtPatch.cmake) once AutoPas keeps spdlog and fmt out of its public
    # headers and links spdlog as a PRIVATE dependency (planned for AutoPas v3).
    file(COPY ${LAMMPS_SOURCE_DIR}/fmt DESTINATION ${CMAKE_BINARY_DIR}/autopas_fmt/include)
    add_library(autopas_lammps_fmt INTERFACE)
    target_include_directories(autopas_lammps_fmt INTERFACE ${CMAKE_BINARY_DIR}/autopas_fmt/include)
    add_library(fmt::fmt ALIAS autopas_lammps_fmt)
    set(SPDLOG_FMT_EXTERNAL ON CACHE BOOL "Use external fmt library instead of bundled" FORCE)

    SetDownloadSettings(SPDLOG spdlog
            "https://github.com/gabime/spdlog/archive/refs/tags/v1.17.0.tar.gz"
            d8862955c6d74e5846b3f580b1605d2428b11d97a410d86e2fb13e857cd3a744)
    FetchContent_Declare(
            spdlog
            URL ${SPDLOG_URL}
            URL_HASH SHA256=${SPDLOG_SHA256}
    )

    # Download and install autopas
    # The patch makes AutoPas v2.0.0 work with fmt 10, see AutoPasFmtPatch.cmake
    FetchContent_Declare(
            autopas
            GIT_REPOSITORY ${autopasRepoPath}
            GIT_TAG ${AUTOPAS_TAG}
            PATCH_COMMAND ${CMAKE_COMMAND} -D SOURCE_DIR=<SOURCE_DIR>
                          -P ${LAMMPS_DIR}/cmake/Modules/AutoPasFmtPatch.cmake
    )

    option(AUTOPAS_BUILD_TESTS "" OFF)
    option(AUTOPAS_BUILD_EXAMPLES "" OFF)
    option(AUTOPAS_BUILD_TARGET_DOC "" OFF)
    option(AUTOPAS_ENABLE_ADDRESS_SANITIZER "" OFF)
    option(AUTOPAS_OPENMP "" ${BUILD_OMP})
    option(spdlog_ForceBundled "" ON)
    option(Eigen3_ForceBundled "" ON)
    option(yaml-cpp_ForceBundled "" ON)

    mark_as_advanced(AUTOPAS_BUILD_TESTS)
    mark_as_advanced(AUTOPAS_BUILD_EXAMPLES)
    mark_as_advanced(AUTOPAS_ENABLE_ADDRESS_SANITIZER)
    mark_as_advanced(AUTOPAS_OPENMP)

    FetchContent_MakeAvailable(autopas)

    list(APPEND LAMMPS_LINK_LIBS "autopas")
    # Link detached library which contains the particle properties library
    list(APPEND LAMMPS_LINK_LIBS "molecularDynamicsLibrary")


    ######### 2. AutoPas package settings #########

    set(USER-AUTOPAS_SOURCES_DIR ${LAMMPS_SOURCE_DIR}/USER-AUTOPAS)

    add_definitions(-DLMP_AUTOPAS)

    # Sources that are not a style
    set(USER-AUTOPAS_SOURCES
            ${USER-AUTOPAS_SOURCES_DIR}/autopas.cpp
            ${USER-AUTOPAS_SOURCES_DIR}/atom_autopas.cpp
            ${USER-AUTOPAS_SOURCES_DIR}/atom_vec_autopas.cpp
            ${USER-AUTOPAS_SOURCES_DIR}/comm_autopas.cpp
            ${USER-AUTOPAS_SOURCES_DIR}/domain_autopas.cpp
            ${USER-AUTOPAS_SOURCES_DIR}/modify_autopas.cpp
            #${USER-AUTOPAS_SOURCES_DIR}/nbin_autopas.cpp
            ${USER-AUTOPAS_SOURCES_DIR}/neighbor_autopas.cpp
            ${USER-AUTOPAS_SOURCES_DIR}/output_autopas.cpp
            )

    set_property(GLOBAL PROPERTY "AUTOPAS_SOURCES" "${USER-AUTOPAS_SOURCES}")

    # detects styles which have USER-AUTOPAS version
    RegisterStylesExt(${USER-AUTOPAS_SOURCES_DIR} autopas AUTOPAS_SOURCES)

    # register autopas-only styles
    # RegisterNBinStyle(${USER-AUTOPAS_SOURCES_DIR}/nbin_autopas.h)

    get_property(USER-AUTOPAS_SOURCES GLOBAL PROPERTY AUTOPAS_SOURCES)

    list(APPEND LIB_SOURCES ${USER-AUTOPAS_SOURCES})
    include_directories(${USER-AUTOPAS_SOURCES_DIR})
endif ()
