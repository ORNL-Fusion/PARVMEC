#  Copy input file from the source to the build directory.
configure_file (${CMAKE_CURRENT_SOURCE_DIR}/input.test.vmec
                ${CMAKE_CURRENT_BINARY_DIR}/input.test_serial.vmec
                COPYONLY)
configure_file (${CMAKE_CURRENT_SOURCE_DIR}/input.test.vmec
                ${CMAKE_CURRENT_BINARY_DIR}/input.test_parallel.vmec
                COPYONLY)

#  An initial axis outside the boundary triggers bad_jacobian_flag on the first
#  grid, retries through the 3-surface mesh (running multi_ns_grid + 1 grids),
#  and re-initializes the block-tridiagonal solver across changing row counts.
add_test (NAME    vmec_jacobian_retry_serial_test
          COMMAND $<TARGET_PROPERTY:xvmec,BINARY_DIR>/xvmec input.test_serial.vmec)
set_tests_properties (vmec_jacobian_retry_serial_test
                      PROPERTIES
                      RESOURCE_LOCK jacobian_retry_test)

add_test (NAME    vmec_jacobian_retry_parallel_test
          COMMAND $<TARGET_PROPERTY:stell,MPIEXEC_EXECUTABLE> $<TARGET_PROPERTY:stell,MPIEXEC_NUMPROC_FLAG> $<TARGET_PROPERTY:stell,MPIEXEC_MAX_NUMPROCS> $<TARGET_PROPERTY:xvmec,BINARY_DIR>/xvmec input.test_parallel.vmec)
set_tests_properties (vmec_jacobian_retry_parallel_test
                      PROPERTIES
                      PROCESSORS $<TARGET_PROPERTY:stell,MPIEXEC_MAX_NUMPROCS>
                      RESOURCE_LOCK jacobian_retry_test)

foreach (check rmnc:1.0E-12 zmns:1.0E-12 lmns:1.0E-11 bmnc:1.0E-12 iotaf:1.0E-14 wb:1.0E-14)
    string (REPLACE ":" ";" check ${check})
    list (GET check 0 quantity)
    list (GET check 1 tolerance)
    add_test (NAME    vmec_jacobian_retry_check_${quantity}_test
              COMMAND $<TARGET_PROPERTY:xnetcdf_diff,BINARY_DIR>/xnetcdf_diff -netcdf_file1=wout_test_serial.vmec.nc -netcdf_file2=wout_test_parallel.vmec.nc -quantity=${quantity} -tol=${tolerance})
    set_tests_properties (vmec_jacobian_retry_check_${quantity}_test
                          PROPERTIES
                          DEPENDS "vmec_jacobian_retry_serial_test;vmec_jacobian_retry_parallel_test")
endforeach ()
