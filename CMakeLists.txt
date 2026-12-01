cmake_minimum_required(VERSION 3.16)
project(mo01_horseshoe CXX)
set(CMAKE_CXX_STANDARD 17)
# Point capd_DIR at the CAPD build directory containing capd-config.cmake:
#   cmake -S . -B b -Dcapd_DIR=/path/to/CAPD/build -DCMAKE_BUILD_TYPE=Release
find_package(capd REQUIRED)
add_executable(cover cover.cpp)
target_link_libraries(cover capd::capd)
add_executable(cover3 cover3.cpp)
target_link_libraries(cover3 capd::capd)
