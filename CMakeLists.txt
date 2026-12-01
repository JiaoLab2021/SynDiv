cmake_minimum_required(VERSION 3.15)

project(SynDiv_c CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# ------ SynDiv_c ------
add_executable(SynDiv_c
    SynDiv_c.cpp
    src/options.cpp
    src/save.cpp
    src/strip_split_join.cpp
    src/multiinter.cpp
    src/coor.cpp
    src/no_syn.cpp
    src/cal.cpp
)
target_include_directories(SynDiv_c PRIVATE include)
target_compile_options(SynDiv_c PRIVATE -O3)
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    target_compile_options(SynDiv_c PRIVATE -Wall -Wextra)
endif()

find_package(Threads REQUIRED)
find_package(ZLIB REQUIRED)
target_link_libraries(SynDiv_c PRIVATE Threads::Threads ZLIB::ZLIB)

# ------ Install ------
# The Python scripts find SynDiv_c, src/syndiv_pipeline/ and include/ProgramMetadata.hpp next to themselves.
install(TARGETS SynDiv_c DESTINATION bin)
install(PROGRAMS SynDiv.py SynDiv_p.py genome2SynDiv_config.py DESTINATION bin)
install(DIRECTORY src/syndiv_pipeline/ DESTINATION bin/src/syndiv_pipeline FILES_MATCHING PATTERN "*.py" PATTERN "__pycache__" EXCLUDE)
install(FILES include/ProgramMetadata.hpp DESTINATION bin/include)
install(FILES completion/syndiv.bash DESTINATION bin/completion)
foreach(script SynDiv SynDiv_p genome2SynDiv_config)
    execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${script}.py ${CMAKE_CURRENT_BINARY_DIR}/${script})
    install(FILES ${CMAKE_CURRENT_BINARY_DIR}/${script} DESTINATION bin)
endforeach()
