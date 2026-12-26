#  Build a library-caller test driver that invokes runvmec four times in a
#  single MPI process with readin_flag set on each call.
add_executable (xmultiple_readin_test multiple_readin_test.f90)
target_link_libraries (xmultiple_readin_test PUBLIC vmec)

configure_file (${CMAKE_CURRENT_SOURCE_DIR}/coils.test
                ${CMAKE_CURRENT_BINARY_DIR}/coils.test
                COPYONLY)
foreach (name test_small test_large test_free1 test_free2)
    configure_file (${CMAKE_CURRENT_SOURCE_DIR}/input.${name}.vmec
                    ${CMAKE_CURRENT_BINARY_DIR}/input.${name}.vmec
                    COPYONLY)
endforeach ()
configure_file (${CMAKE_CURRENT_SOURCE_DIR}/input.test_free2.vmec
                ${CMAKE_CURRENT_BINARY_DIR}/input.test_free2_ref.vmec
                COPYONLY)

add_test (NAME    vmec_multiple_readin_mgrid_test
          COMMAND $<TARGET_PROPERTY:mgrid,BINARY_DIR>/mgrid coils.test)

add_test (NAME    vmec_multiple_readin_sequence_test
          COMMAND $<TARGET_PROPERTY:stell,MPIEXEC_EXECUTABLE> $<TARGET_PROPERTY:stell,MPIEXEC_NUMPROC_FLAG> $<TARGET_PROPERTY:stell,MPIEXEC_MAX_NUMPROCS> $<TARGET_FILE:xmultiple_readin_test>)
set_tests_properties (vmec_multiple_readin_sequence_test
                      PROPERTIES
                      DEPENDS vmec_multiple_readin_mgrid_test
                      PROCESSORS $<TARGET_PROPERTY:stell,MPIEXEC_MAX_NUMPROCS>
                      RESOURCE_LOCK multiple_readin_test)

add_test (NAME    vmec_multiple_readin_reference_test
          COMMAND $<TARGET_PROPERTY:stell,MPIEXEC_EXECUTABLE> $<TARGET_PROPERTY:stell,MPIEXEC_NUMPROC_FLAG> $<TARGET_PROPERTY:stell,MPIEXEC_MAX_NUMPROCS> $<TARGET_PROPERTY:xvmec,BINARY_DIR>/xvmec input.test_free2_ref.vmec)
set_tests_properties (vmec_multiple_readin_reference_test
                      PROPERTIES
                      DEPENDS vmec_multiple_readin_mgrid_test
                      PROCESSORS $<TARGET_PROPERTY:stell,MPIEXEC_MAX_NUMPROCS>
                      RESOURCE_LOCK multiple_readin_test)

foreach (check rmnc:1.0E-13 zmns:1.0E-13 lmns:1.0E-12 bmnc:1.0E-13 iotaf:1.0E-14 wb:1.0E-14)
    string (REPLACE ":" ";" check ${check})
    list (GET check 0 quantity)
    list (GET check 1 tolerance)
    add_test (NAME    vmec_multiple_readin_check_${quantity}_test
              COMMAND $<TARGET_PROPERTY:xnetcdf_diff,BINARY_DIR>/xnetcdf_diff -netcdf_file1=wout_test_free2.vmec.nc -netcdf_file2=wout_test_free2_ref.vmec.nc -quantity=${quantity} -tol=${tolerance})
    set_tests_properties (vmec_multiple_readin_check_${quantity}_test
                          PROPERTIES
                          DEPENDS "vmec_multiple_readin_sequence_test;vmec_multiple_readin_reference_test")
endforeach ()
