cmake_minimum_required(VERSION 4.0.0)
project(C_CASOPT VERSION 1.0.0 LANGUAGES CXX)


if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build." FORCE)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED OFF)
set(CMAKE_CXX_EXTENSIONS OFF)

set(TARGET_EXE "elec")

set(SOURCES
    src/main.cpp
    src/IO.cpp
    src/ComputeModel.cpp
    src/integrator.cpp
    src/Geometry.cpp
    src/solver.cpp
)



add_executable(${TARGET_EXE} ${SOURCES})



# CLI11 (header-only)
include(FetchContent)
FetchContent_Declare(
  cli11
  GIT_REPOSITORY https://github.com/CLIUtils/CLI11.git
  GIT_TAG        v2.4.2
)
FetchContent_MakeAvailable(cli11)
target_link_libraries(${TARGET_EXE} PRIVATE CLI11::CLI11)



target_include_directories(${TARGET_EXE} PRIVATE ${PROJECT_SOURCE_DIR})

# Add debug flags explicitly if you want extra info, though CMAKE_BUILD_TYPE=Debug handles most
target_compile_options(${TARGET_EXE} PRIVATE 
    -Wall -Wextra -Wpedantic
    $<$<CONFIG:Debug>:-O0 -g3>
    $<$<CONFIG:Release>:-O3 -DNDEBUG>
)

set_target_properties(${TARGET_EXE} PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}
)

#file(COPY ${PROJECT_SOURCE_DIR}/data DESTINATION ${CMAKE_BINARY_DIR})

# --- 2. Add the "hook" (Custom Debug Target)
# This looks for GDB and creates a command "make debug"
find_program(GDB_EXECUTABLE gdb)

if(GDB_EXECUTABLE)
    add_custom_target(debug
        COMMAND ${GDB_EXECUTABLE} -ex run --args $<TARGET_FILE:${TARGET_EXE}>
        DEPENDS ${TARGET_EXE}
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
        COMMENT "Building and starting GDB for ${TARGET_EXE}..."
        USES_TERMINAL
    )
else()
    message(STATUS "GDB not found. The 'make debug' target will not be available.")
endif()

# --- Add tests
include(CTest) 
add_subdirectory(test)
