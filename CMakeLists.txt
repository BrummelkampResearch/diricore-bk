cmake_minimum_required(VERSION 3.29)

project(subseq VERSION 1.1.1 LANGUAGES CXX)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

set(CXX_EXTENSIONS OFF)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include(CPM)
include(FindPkgConfig)
include(GNUInstallDirs)

find_package(nlohmann_json REQUIRED)

CPMAddPackage("gh:HowardHinnant/date@3.0.3")
CPMAddPackage("https://codeberg.org/mlhekkelman/mcfp.git@1.4.2")
CPMFindPackage(NAME zeep
	GIT_REPOSITORY "https://codeberg.org/mlhekkelman/zeep.git"
	VERSION 8.4.0
	EXCLUDE_FROM_ALL YES)
CPMAddPackage("https://codeberg.org/mlhekkelman/gxrio.git@1.0.2")
CPMFindPackage(NAME libpqxx
	GIT_REPOSITORY https://github.com/jtv/libpqxx.git
	VERSION 7.10.0
	EXCLUDE_FROM_ALL YES)

find_package(bamtools REQUIRED)
find_package(HDF5 REQUIRED COMPONENTS C CXX)
find_package(mrc REQUIRED)

pkg_check_modules(PKG_PQ REQUIRED IMPORTED_TARGET libpq)

set(CONFIG_PATH "${CMAKE_INSTALL_FULL_SYSCONFDIR}")
set(DIRICORED_EXE "${CMAKE_INSTALL_FULL_SBINDIR}/diricored")
set(DIRICORED_PID "/var/run/diricore/diricore.pid")

configure_file(${PROJECT_SOURCE_DIR}/src/config.hpp.in
	${PROJECT_SOURCE_DIR}/src/config.hpp @ONLY)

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
target_link_libraries(diricore bamtools hdf5::hdf5 hdf5::hdf5_cpp mcfp::mcfp zeep::zeep gxrio::gxrio nlohmann_json::nlohmann_json)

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
	${PROJECT_SOURCE_DIR}/src/db-connection.cpp
	${PROJECT_SOURCE_DIR}/src/diricored.cpp
	${PROJECT_SOURCE_DIR}/src/subseq-analysis.cpp
	${PROJECT_SOURCE_DIR}/src/user-service.cpp)

target_include_directories(diricored PRIVATE ${bamtools_INCLUDE_DIR})
target_link_libraries(diricored bamtools hdf5::hdf5 hdf5::hdf5_cpp mcfp::mcfp zeep::zeep
	PkgConfig::PKG_PQ libpqxx::pqxx)

add_dependencies(diricored webpack)

mrc_target_resources(diricored
	${PROJECT_SOURCE_DIR}/docroot/
)

install(TARGETS diricored DESTINATION ${CMAKE_INSTALL_SBINDIR})

configure_file(diricore.service.in ${CMAKE_CURRENT_BINARY_DIR}/diricore.service @ONLY)

install(FILES "${CMAKE_CURRENT_BINARY_DIR}/diricore.service" DESTINATION "/etc/systemd/system")

# --------------------------------------------------------------------

enable_testing()

add_executable(diricore-test
	${PROJECT_SOURCE_DIR}/tests/transcript-test.cpp)

target_include_directories(diricore-test PRIVATE ${PROJECT_SOURCE_DIR}/src)

add_test(NAME transcript COMMAND diricore-test)
