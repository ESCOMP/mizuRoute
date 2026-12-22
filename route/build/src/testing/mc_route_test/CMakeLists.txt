# CMake build configuration for the Muskingum-Cunge routing unit test
cmake_minimum_required(VERSION 3.20)

project(mc_route_test LANGUAGES Fortran)

add_executable(test.exe)

target_sources(test.exe
  PRIVATE
    "src/main.f90"
    "src/globalData.f90"
    "src/mpi_utils.f90"
    "../../nrtype.f90"
    "../../public_var.f90"
    "../../ascii_utils.f90"
    "../../nr_utils.f90"
    "../../datetime_data.f90"
    "../../dataTypes.f90"
    "../../base_route.f90"
    "../../hydraulic.f90"
    "../../data_assimilation.f90"
    "../../water_balance.f90"
    "../../mc_route.f90"
)

set_target_properties(test.exe PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod"
  RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  target_compile_options(test.exe PRIVATE
    -g
    -Wall
    -ffree-line-length-none
    -fmax-errors=0
    -fbacktrace
    -fcheck=bounds
  )
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
  target_compile_options(test.exe PRIVATE
    -p
    -g
    -debug
    -warn
    all
    -check
    bounds
    -noerror_limit
    -O0
    -fpe0
    -traceback
    -fltconsistency
  )
  target_link_options(test.exe PRIVATE
    -check bounds
  )
endif()

enable_testing()

add_test(
  NAME mc_route_unit_test
  COMMAND $<TARGET_FILE:test.exe>
)
