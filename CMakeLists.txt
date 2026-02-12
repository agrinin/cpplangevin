cmake_minimum_required(VERSION 3.12)
project(cpplangevin VERSION 1.1.0 LANGUAGES CXX)

# C++17 required for filesystem
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find required packages
find_package(MPI REQUIRED)
find_package(Eigen3 REQUIRED)

# Common source files
set(COMMON_SOURCES
    gaussian_beam.cpp
    particle.cpp
)

# Compiler flags
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -march=native")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -g -Wall -Wextra")

# Include directories
include_directories(
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${EIGEN3_INCLUDE_DIR}
    ${MPI_CXX_INCLUDE_DIRS}
)

# ============ Executables ============

# 1. Equilibrium simulation
add_executable(equilibrium
    main_equilibrium.cpp
    ${COMMON_SOURCES}
)
target_link_libraries(equilibrium
    ${MPI_CXX_LIBRARIES}
    Eigen3::Eigen
)

# 2. Modulation to first well
add_executable(modulation_first
    main_modulation_first_well.cpp
    ${COMMON_SOURCES}
)
target_link_libraries(modulation_first
    ${MPI_CXX_LIBRARIES}
    Eigen3::Eigen
)

# 3. Modulation to second well  
add_executable(modulation_second
    main_modulation_second_well.cpp
    ${COMMON_SOURCES}
)
target_link_libraries(modulation_second
    ${MPI_CXX_LIBRARIES}
    Eigen3::Eigen
)

# 4. Bidirectional control
add_executable(bidirectional
    main_bidirectional.cpp
    ${COMMON_SOURCES}
)
target_link_libraries(bidirectional
    ${MPI_CXX_LIBRARIES}
    Eigen3::Eigen
)

# Install targets
install(TARGETS equilibrium modulation_first modulation_second bidirectional
    RUNTIME DESTINATION bin
)

message(STATUS "=== cpplangevin Build Configuration ===")
message(STATUS "C++ Standard: ${CMAKE_CXX_STANDARD}")
message(STATUS "Compiler: ${CMAKE_CXX_COMPILER_ID}")
message(STATUS "Build Type: ${CMAKE_BUILD_TYPE}")