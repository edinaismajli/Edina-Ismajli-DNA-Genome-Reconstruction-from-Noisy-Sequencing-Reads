cmake_minimum_required(VERSION 3.12)
project(DNA_Genome_Reconstruction LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Pa tip ndërtimi të zgjedhur, ndërtohet versioni i optimizuar.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

find_package(Threads REQUIRED)

add_library(dna_core STATIC
    Algorithms.cpp
    assembler.cpp
    consensus.cpp
    dna_utils.cpp
    evaluate.cpp
    kmer_index.cpp
    mapper.cpp
    output.cpp
    overlap.cpp
    overlap_graph.cpp
    read_parser.cpp
    simulator.cpp
    stats.cpp
    variants.cpp
)
target_include_directories(dna_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(dna_core PUBLIC Threads::Threads)
if(WIN32)
    target_link_libraries(dna_core PUBLIC psapi)
endif()

if(MSVC)
    target_compile_options(dna_core PUBLIC /W4 /utf-8 /permissive- /EHsc)
    target_compile_definitions(dna_core PUBLIC NOMINMAX _CRT_SECURE_NO_WARNINGS)
else()
    target_compile_options(dna_core PUBLIC -Wall -Wextra -Wpedantic)
endif()

add_executable(dna_assembler main.cpp)
target_link_libraries(dna_assembler PRIVATE dna_core)

add_executable(dna_tests tests.cpp)
target_link_libraries(dna_tests PRIVATE dna_core)

enable_testing()
add_test(NAME dna_tests COMMAND dna_tests ${CMAKE_CURRENT_SOURCE_DIR} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
