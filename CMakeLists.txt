cmake_minimum_required(VERSION 3.30)

project(subseq VERSION 1.0.0 LANGUAGES CXX)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

include(FindPkgConfig)

find_package(bamtools)
find_package(libmcfp REQUIRED)
pkg_check_modules(HDF5 hdf5-serial REQUIRED IMPORTED_TARGET)

# Create a revision file, containing the current git version info, if any
include(VersionString)
write_version_header(${PROJECT_SOURCE_DIR}/src)

add_executable(subseq_analysis
	${PROJECT_SOURCE_DIR}/src/subseq-analysis.cpp)

target_include_directories(subseq_analysis PRIVATE ${bamtools_INCLUDE_DIR})
target_link_libraries(subseq_analysis bamtools PkgConfig::HDF5 libmcfp::libmcfp)
