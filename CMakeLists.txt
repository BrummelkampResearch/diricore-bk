cmake_minimum_required(VERSION 3.29)

project(subseq VERSION 1.0.0 LANGUAGES CXX)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

set(CXX_EXTENSIONS OFF)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include(FindPkgConfig)
include(GNUInstallDirs)

find_package(bamtools)
find_package(libmcfp REQUIRED)
find_package(HDF5 REQUIRED COMPONENTS C CXX)
find_package(zeep REQUIRED)
find_package(Mrc REQUIRED)
find_package(gxrio REQUIRED)

set(CONFIG_PATH "${CMAKE_INSTALL_FULL_SYSCONFDIR}")

configure_file(${PROJECT_SOURCE_DIR}/src/config.hpp.in
	${PROJECT_SOURCE_DIR}/src/config.hpp)

# Create a revision file, containing the current git version info, if any
include(VersionString)
write_version_header(${PROJECT_SOURCE_DIR}/src)

# Resources

mrc_write_header(${CMAKE_SOURCE_DIR}/src/mrsrc.hpp)

# 

add_executable(diricore
	${PROJECT_SOURCE_DIR}/src/diricore.cpp
	${PROJECT_SOURCE_DIR}/src/subseq-analysis.cpp)

target_include_directories(diricore PRIVATE ${bamtools_INCLUDE_DIR})
target_link_libraries(diricore bamtools hdf5::hdf5 hdf5::hdf5_cpp libmcfp::libmcfp zeep::zeep gxrio::gxrio)

mrc_target_resources(diricore ${CMAKE_SOURCE_DIR}/scripts)

install(TARGETS diricore DESTINATION ${CMAKE_INSTALL_BINDIR})

# yarn rules for javascripts

find_program(YARN yarn REQUIRED)

set(webpack_input
	${CMAKE_CURRENT_SOURCE_DIR}/webapp/index.js
	${CMAKE_CURRENT_SOURCE_DIR}/webapp/project.js
	${CMAKE_CURRENT_SOURCE_DIR}/webapp/statistics.js
	${CMAKE_CURRENT_SOURCE_DIR}/webapp/style.scss
	${CMAKE_CURRENT_SOURCE_DIR}/webpack.config.js
)

set(webpack_output ${CMAKE_CURRENT_SOURCE_DIR}/docroot/scripts/index.js)

add_custom_command(
	OUTPUT ${CMAKE_CURRENT_SOURCE_DIR}/docroot/scripts/index.js
	BYPRODUCTS 
	DEPENDS ${webpack_input}
	COMMAND ${YARN} run $<IF:$<CONFIG:Debug>,build,build-production>
	WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
	VERBATIM)

add_custom_target(webpack DEPENDS ${webpack_output})

add_executable(diricored
	${PROJECT_SOURCE_DIR}/src/diricored.cpp
	${PROJECT_SOURCE_DIR}/src/subseq-analysis.cpp)

target_include_directories(diricored PRIVATE ${bamtools_INCLUDE_DIR})
target_link_libraries(diricored bamtools hdf5::hdf5 hdf5::hdf5_cpp libmcfp::libmcfp zeep::zeep)

add_dependencies(diricored webpack)

mrc_target_resources(diricored
	${PROJECT_SOURCE_DIR}/docroot/
	)

install(TARGETS diricored DESTINATION ${CMAKE_INSTALL_SBINDIR})

# #

# add_executable(calculate-subsequence-shifts
# 	${PROJECT_SOURCE_DIR}/src/calculate-subsequence-shifts.cpp)

# target_include_directories(calculate-subsequence-shifts PRIVATE ${bamtools_INCLUDE_DIR})
# target_link_libraries(calculate-subsequence-shifts bamtools hdf5::hdf5 hdf5::hdf5_cpp libmcfp::libmcfp zeep::zeep)
