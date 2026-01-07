cmake_minimum_required(VERSION 3.29)
project(pccmb-takehome-exam)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_executable(q4 src/q4.gillespie.cpp)
add_executable(q6 src/q6.cpp)
