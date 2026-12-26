#  Copy input files from the source to the build directory.
foreach (name test_direct test_step test_multigrid
               test_asym_direct test_asym_multigrid)
    configure_file (${CMAKE_CURRENT_SOURCE_DIR}/input.${name}.vmec
                    ${CMAKE_CURRENT_BINARY_DIR}/input.${name}.vmec
                    COPYONLY)
    add_test (NAME    vmec_constrain_m1_${name}
              COMMAND $<TARGET_PROPERTY:xvmec,BINARY_DIR>/xvmec input.${name}.vmec)
#  Runs in one directory share parvmecinfo.txt and timings.txt.
    set_tests_properties (vmec_constrain_m1_${name}
                          PROPERTIES
                          RESOURCE_LOCK constrain_m1_test)
endforeach ()

#  With the m = 1 polar constraint held throughout the iterations, a 3D
#  equilibrium is independent of the time step and the multigrid schedule.
foreach (second test_step test_multigrid)
    foreach (check rmnc:1.0E-8 zmns:1.0E-8 lmns:1.0E-7 bmnc:1.0E-8)
        string (REPLACE ":" ";" check ${check})
        list (GET check 0 quantity)
        list (GET check 1 tolerance)
        add_test (NAME    vmec_constrain_m1_${second}_check_${quantity}_test
                  COMMAND $<TARGET_PROPERTY:xnetcdf_diff,BINARY_DIR>/xnetcdf_diff -netcdf_file1=wout_test_direct.vmec.nc -netcdf_file2=wout_${second}.vmec.nc -quantity=${quantity} -tol=${tolerance})
        set_tests_properties (vmec_constrain_m1_${second}_check_${quantity}_test
                              PROPERTIES
                              DEPENDS "vmec_constrain_m1_test_direct;vmec_constrain_m1_${second}")
    endforeach ()
endforeach ()

#  An asymmetric equilibrium likewise converges to the same state from a direct
#  solve and through a coarser grid at another time step.
foreach (check rmnc:1.0E-8 zmns:1.0E-8 lmns:1.0E-7
               rmns:1.0E-8 zmnc:1.0E-8 lmnc:1.0E-7 bmnc:1.0E-8)
    string (REPLACE ":" ";" check ${check})
    list (GET check 0 quantity)
    list (GET check 1 tolerance)
    add_test (NAME    vmec_constrain_m1_asym_check_${quantity}_test
              COMMAND $<TARGET_PROPERTY:xnetcdf_diff,BINARY_DIR>/xnetcdf_diff -netcdf_file1=wout_test_asym_direct.vmec.nc -netcdf_file2=wout_test_asym_multigrid.vmec.nc -quantity=${quantity} -tol=${tolerance})
    set_tests_properties (vmec_constrain_m1_asym_check_${quantity}_test
                          PROPERTIES
                          DEPENDS "vmec_constrain_m1_test_asym_direct;vmec_constrain_m1_test_asym_multigrid")
endforeach ()
