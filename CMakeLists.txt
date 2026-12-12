cmake_minimum_required(VERSION 3.16)
project(integration LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if (NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Debug CACHE STRING "Build type" FORCE)
endif()

add_library(core STATIC
    src/experiments.cpp
    src/extrema.cpp
    src/nonlinear_solver.cpp
)

target_include_directories(core PUBLIC include)
target_include_directories(
    core SYSTEM PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/third_party
)


add_executable(app src/main.cpp src/function.cpp src/io.cpp)
target_link_libraries(app PRIVATE core)
target_compile_definitions(app PRIVATE LAB4_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data")


target_compile_options(core PRIVATE -Wall -Wextra -Wpedantic)
target_compile_options(app PRIVATE -Wall -Wextra -Wpedantic)

target_compile_options(core PRIVATE $<$<NOT:$<CONFIG:Debug>>:-Werror>)
target_compile_options(app PRIVATE $<$<NOT:$<CONFIG:Debug>>:-Werror>)

target_compile_options(core PRIVATE $<$<CONFIG:Debug>:-fno-omit-frame-pointer>)
target_compile_options(app PRIVATE $<$<CONFIG:Debug>:-fno-omit-frame-pointer>)

target_compile_options(core PRIVATE $<$<CONFIG:Release>:-march=native>)
target_compile_options(app PRIVATE $<$<CONFIG:Release>:-march=native>)
