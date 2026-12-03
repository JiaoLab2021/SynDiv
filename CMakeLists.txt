cmake_minimum_required(VERSION 3.15)

project(SynDiv LANGUAGES C CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(ZLIB REQUIRED)
find_package(Threads REQUIRED)
find_program(MAKE_EXE NAMES gmake make)
if(NOT MAKE_EXE)
    message(FATAL_ERROR "make is needed to build minimap2 and htslib")
endif()

# ------ minimap2 and htslib ------
# Each is copied from external/ to <build>/ext/ and built there by its own Makefile, so external/ stays clean.
set(EXT_SRC ${PROJECT_SOURCE_DIR}/external)
foreach(dep minimap2/Makefile htslib/bgzf.c htslib/htscodecs/htscodecs/rANS_static.c)
    if(NOT EXISTS ${EXT_SRC}/${dep})
        message(FATAL_ERROR "external/${dep} missing. Run: git submodule update --init --recursive")
    endif()
endforeach()
set(EXT_DIR ${CMAKE_BINARY_DIR}/ext)
set(MM2_LIB ${EXT_DIR}/minimap2/libminimap2.a)
set(HTS_LIB ${EXT_DIR}/htslib/libhts.a)
set(EXT_MAKE ${CMAKE_COMMAND} -E env MAKEFLAGS= ${MAKE_EXE} -j4 CC=${CMAKE_C_COMPILER} AR=${CMAKE_AR} RANLIB=${CMAKE_RANLIB})
string(REPLACE ";" " -I" ZLIB_CPPFLAGS "-I${ZLIB_INCLUDE_DIRS}")

file(GLOB MM2_SRC ${EXT_SRC}/minimap2/*.[ch] ${EXT_SRC}/minimap2/Makefile)
set(MM2_VARS INCLUDES=${ZLIB_CPPFLAGS} "CFLAGS=-g -Wall -O2 -Wc++-compat -DNDEBUG")
if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(aarch64|arm64)")
    set(MM2_VARS "INCLUDES=${ZLIB_CPPFLAGS} -Isse2neon" "CFLAGS=-g -Wall -O2 -Wc++-compat -DNDEBUG" arm_neon=1 aarch64=1)
endif()
add_custom_command(OUTPUT ${MM2_LIB}
    COMMAND ${CMAKE_COMMAND} -E remove_directory ${EXT_DIR}/minimap2
    COMMAND ${CMAKE_COMMAND} -E copy_directory ${EXT_SRC}/minimap2 ${EXT_DIR}/minimap2
    COMMAND ${EXT_MAKE} -C ${EXT_DIR}/minimap2 ${MM2_VARS} libminimap2.a
    DEPENDS ${MM2_SRC}
    COMMENT "Building minimap2"
    VERBATIM)

# htslib gets a hand-written config.h without bz2, lzma and libcurl, so it needs only zlib, m and pthread.
file(GLOB HTS_SRC ${EXT_SRC}/htslib/*.[ch] ${EXT_SRC}/htslib/cram/*.[ch] ${EXT_SRC}/htslib/htslib/*.h
    ${EXT_SRC}/htslib/htscodecs/htscodecs/*.[ch] ${EXT_SRC}/htslib/Makefile ${EXT_SRC}/htslib/version.sh)
file(STRINGS ${EXT_SRC}/htslib/htscodecs/configure.ac HTSCODECS_AC_INIT REGEX "^AC_INIT\\(htscodecs,")
string(REGEX MATCH "[0-9]+(\\.[0-9]+)+" HTSCODECS_VERSION "${HTSCODECS_AC_INIT}")
file(GENERATE OUTPUT ${EXT_DIR}/htslib_config.h CONTENT
"/* config.h of SynDiv: no bz2, lzma or libcurl */
#ifndef _XOPEN_SOURCE
#define _XOPEN_SOURCE 600
#endif
#define HAVE_DRAND48 1
")
file(GENERATE OUTPUT ${EXT_DIR}/htscodecs_version.h CONTENT "#define HTSCODECS_VERSION_TEXT \"${HTSCODECS_VERSION}\"\n")
add_custom_command(OUTPUT ${HTS_LIB}
    COMMAND ${CMAKE_COMMAND} -E remove_directory ${EXT_DIR}/htslib
    COMMAND ${CMAKE_COMMAND} -E copy_directory ${EXT_SRC}/htslib ${EXT_DIR}/htslib
    COMMAND ${CMAKE_COMMAND} -E remove -f ${EXT_DIR}/htslib/.git ${EXT_DIR}/htslib/htscodecs/.git
    COMMAND ${CMAKE_COMMAND} -E remove_directory ${EXT_DIR}/htslib/.git ${EXT_DIR}/htslib/htscodecs/.git
    COMMAND ${CMAKE_COMMAND} -E copy ${EXT_DIR}/htslib_config.h ${EXT_DIR}/htslib/config.h
    COMMAND ${CMAKE_COMMAND} -E copy ${EXT_DIR}/htscodecs_version.h ${EXT_DIR}/htslib/htscodecs/htscodecs/version.h
    COMMAND ${EXT_MAKE} -C ${EXT_DIR}/htslib CPPFLAGS=${ZLIB_CPPFLAGS} NONCONFIGURE_OBJS= lib-static
    DEPENDS ${HTS_SRC} ${EXT_DIR}/htslib_config.h ${EXT_DIR}/htscodecs_version.h
    COMMENT "Building htslib"
    VERBATIM)
add_custom_target(ext_libs DEPENDS ${MM2_LIB} ${HTS_LIB})

# ------ SynDiv ------
add_executable(SynDiv
    SynDiv.cpp
    src/options.cpp
    src/io.cpp
    src/map.cpp
    src/synteny.cpp
    src/liftover.cpp
    src/cal.cpp
    src/group.cpp
    src/region.cpp
    src/window.cpp
    src/fst.cpp
    src/html.cpp
)
target_include_directories(SynDiv PRIVATE include ${EXT_SRC}/minimap2 ${EXT_SRC}/htslib)
target_compile_options(SynDiv PRIVATE -Wall -Wextra -ffp-contract=off)  # find_synal must match SyRI's doubles bit for bit
add_dependencies(SynDiv ext_libs)
target_link_libraries(SynDiv PRIVATE ${MM2_LIB} ${HTS_LIB} ZLIB::ZLIB Threads::Threads m)

# ------ Install ------
install(TARGETS SynDiv DESTINATION bin)
install(CODE "set(L \"\$ENV{DESTDIR}\${CMAKE_INSTALL_PREFIX}/bin/syndiv\")
    if(IS_SYMLINK \${L} OR NOT EXISTS \${L})  # a regular file is left alone: on a case-insensitive file system it is SynDiv
        file(REMOVE \${L})
        file(CREATE_LINK SynDiv \${L} SYMBOLIC)
    endif()")
install(FILES completion/syndiv.bash DESTINATION bin/completion)
