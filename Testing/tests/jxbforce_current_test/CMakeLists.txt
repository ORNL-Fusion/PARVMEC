#  Copy input files from the source to the build directory.
foreach (name test_sym_metric test_sym_pde
               test_asym_metric test_asym_pde test_asym_pde_odd)
    configure_file (${CMAKE_CURRENT_SOURCE_DIR}/input.${name}.vmec
                    ${CMAKE_CURRENT_BINARY_DIR}/input.${name}.vmec
                    COPYONLY)
    add_test (NAME    vmec_jxbforce_${name}
              COMMAND $<TARGET_PROPERTY:stell,MPIEXEC_EXECUTABLE> $<TARGET_PROPERTY:stell,MPIEXEC_NUMPROC_FLAG> $<TARGET_PROPERTY:stell,MPIEXEC_MAX_NUMPROCS> $<TARGET_PROPERTY:xvmec,BINARY_DIR>/xvmec input.${name}.vmec)
    set_tests_properties (vmec_jxbforce_${name}
                          PROPERTIES
                          PROCESSORS $<TARGET_PROPERTY:stell,MPIEXEC_MAX_NUMPROCS>
                          RESOURCE_LOCK jxbforce_current_test)
endforeach ()

#  With sqrt(s)-regularized radial averaging and differentiation of the odd-m
#  covariant field harmonics, metric B_s (LBSUBS = F) and force-balance B_s
#  (LBSUBS = T) agree on Mercier stability and exported current spectra.
foreach (check DMerc:1.5E-1 DGeod:1.5E-1 DCurr:1.0E-3 jdotb:1.0E-5
               bsubsmns:5.0E-4 currumnc:5.0E+2 currvmnc:3.0E+2)
    string (REPLACE ":" ";" check ${check})
    list (GET check 0 quantity)
    list (GET check 1 tolerance)
    add_test (NAME    vmec_jxbforce_sym_check_${quantity}_test
              COMMAND $<TARGET_PROPERTY:xnetcdf_diff,BINARY_DIR>/xnetcdf_diff -netcdf_file1=wout_test_sym_metric.vmec.nc -netcdf_file2=wout_test_sym_pde.vmec.nc -quantity=${quantity} -tol=${tolerance})
    set_tests_properties (vmec_jxbforce_sym_check_${quantity}_test
                          PROPERTIES
                          DEPENDS "vmec_jxbforce_test_sym_metric;vmec_jxbforce_test_sym_pde")
endforeach ()

#  The non-stellarator-symmetric collocation solve retains full rank and
#  matches the parity-regularized metric reconstruction on both parities.
foreach (check DMerc:1.5E-1 DGeod:1.5E-1 DCurr:1.0E-3 jdotb:1.0E-5
               bsubsmns:5.0E-4 bsubsmnc:2.0E-4
               currumnc:5.0E+2 currvmnc:3.0E+2
               currumns:2.5E+2 currvmns:5.0E+1)
    string (REPLACE ":" ";" check ${check})
    list (GET check 0 quantity)
    list (GET check 1 tolerance)
    add_test (NAME    vmec_jxbforce_asym_check_${quantity}_test
              COMMAND $<TARGET_PROPERTY:xnetcdf_diff,BINARY_DIR>/xnetcdf_diff -netcdf_file1=wout_test_asym_metric.vmec.nc -netcdf_file2=wout_test_asym_pde.vmec.nc -quantity=${quantity} -tol=${tolerance})
    set_tests_properties (vmec_jxbforce_asym_check_${quantity}_test
                          PROPERTIES
                          DEPENDS "vmec_jxbforce_test_asym_metric;vmec_jxbforce_test_asym_pde")
endforeach ()

#  An odd toroidal grid (NZETA = 15) solves the same force-balance collocation
#  system without endpoint dimension mismatch and agrees with NZETA = 16.
foreach (check DMerc:1.0E-5 DGeod:1.0E-5 DCurr:1.0E-6 jdotb:1.0E-4)
    string (REPLACE ":" ";" check ${check})
    list (GET check 0 quantity)
    list (GET check 1 tolerance)
    add_test (NAME    vmec_jxbforce_odd_nzeta_check_${quantity}_test
              COMMAND $<TARGET_PROPERTY:xnetcdf_diff,BINARY_DIR>/xnetcdf_diff -netcdf_file1=wout_test_asym_pde.vmec.nc -netcdf_file2=wout_test_asym_pde_odd.vmec.nc -quantity=${quantity} -tol=${tolerance})
    set_tests_properties (vmec_jxbforce_odd_nzeta_check_${quantity}_test
                          PROPERTIES
                          DEPENDS "vmec_jxbforce_test_asym_pde;vmec_jxbforce_test_asym_pde_odd")
endforeach ()
