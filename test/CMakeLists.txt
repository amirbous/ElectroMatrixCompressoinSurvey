include(FetchContent)


FetchContent_Declare(
  googletest
  URL "https://github.com/google/googletest/archive/refs/tags/release-1.12.1.zip"
)

set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)

FetchContent_MakeAvailable(googletest)

enable_testing()

set(TARGET_INPUT test_input)
set(TARGET_KERNEL kernel_test)


add_executable(${TARGET_INPUT}
    ${CMAKE_SOURCE_DIR}/src/IO.cpp
    ${CMAKE_SOURCE_DIR}/test/input_test.cpp
)

add_executable(${TARGET_KERNEL}
    ${CMAKE_SOURCE_DIR}/src/IO.cpp
    ${CMAKE_SOURCE_DIR}/src/ComputeModel.cpp
    ${CMAKE_SOURCE_DIR}/src/integrator.cpp
    ${CMAKE_SOURCE_DIR}/test/kernel_test.cpp
)


target_include_directories(${TARGET_INPUT}
    PRIVATE
        ${CMAKE_SOURCE_DIR}
)



target_include_directories(${TARGET_KERNEL}
    PRIVATE
        ${CMAKE_SOURCE_DIR}
)
target_link_libraries(${TARGET_INPUT} gtest_main)
target_link_libraries(${TARGET_KERNEL} gtest_main)

add_test(NAME ${TARGET_INPUT} COMMAND ${TARGET_INPUT})
