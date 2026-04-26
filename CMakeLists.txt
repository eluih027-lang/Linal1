cmake_minimum_required(VERSION 3.16)
project(GaussLU C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)

add_executable(gauss_lu
        src/main.c
        src/linalg.c
        src/experiments.c)

target_include_directories(gauss_lu PRIVATE include)
if(UNIX)
    target_link_libraries(gauss_lu PRIVATE m)
endif()
