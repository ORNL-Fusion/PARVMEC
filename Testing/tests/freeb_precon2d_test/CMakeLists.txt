#  Copy coil and input files from the source to the build directory.
foreach (coil coils.tokamak coils.stellarator)
    configure_file (${CMAKE_CURRENT_SOURCE_DIR}/${coil}
                    ${CMAKE_CURRENT_BINARY_DIR}/${coil}
                    COPYONLY)
endforeach ()

foreach (name tokamak_ref tokamak_cg tokamak_gmres stell_ref stell_cg stell_gmres)
    configure_file (${CMAKE_CURRENT_SOURCE_DIR}/input.${name}.vmec
                    ${CMAKE_CURRENT_BINARY_DIR}/input.${name}.vmec
                    COPYONLY)
endforeach ()

configure_file (${CMAKE_CURRENT_SOURCE_DIR}/input.stell_cg.vmec
                ${CMAKE_CURRENT_BINARY_DIR}/input.stell_cg_serial.vmec
                COPYONLY)
configure_file (${CMAKE_CURRENT_SOURCE_DIR}/input.stell_gmres.vmec
                ${CMAKE_CURRENT_BINARY_DIR}/input.stell_gmres_serial.vmec
                COPYONLY)

#  Generate vacuum magnetic field grids for the axisymmetric tokamak and 3D stellarator.
add_test (NAME    vmec_freeb_precon2d_mgrid_tokamak
          COMMAND $<TARGET_PROPERTY:mgrid,BINARY_DIR>/mgrid coils.tokamak)
add_test (NAME    vmec_freeb_precon2d_mgrid_stellarator
          COMMAND $<TARGET_PROPERTY:mgrid,BINARY_DIR>/mgrid coils.stellarator)

#  Axisymmetric free-boundary net-current tokamak (NTOR = 0, NZETA = 1).
add_test (NAME    vmec_freeb_precon2d_tokamak_ref
          COMMAND $<TARGET_PROPERTY:xvmec,BINARY_DIR>/xvmec input.tokamak_ref.vmec)
set_tests_properties (vmec_freeb_precon2d_tokamak_ref
                      PROPERTIES
                      DEPENDS vmec_freeb_precon2d_mgrid_tokamak
                      RESOURCE_LOCK freeb_precon2d_test)

foreach (mode cg gmres)
    add_test (NAME    vmec_freeb_precon2d_tokamak_${mode}
              COMMAND $<TARGET_PROPERTY:stell,MPIEXEC_EXECUTABLE> $<TARGET_PROPERTY:stell,MPIEXEC_NUMPROC_FLAG> $<TARGET_PROPERTY:stell,MPIEXEC_MAX_NUMPROCS> $<TARGET_PROPERTY:xvmec,BINARY_DIR>/xvmec input.tokamak_${mode}.vmec)
    set_tests_properties (vmec_freeb_precon2d_tokamak_${mode}
                          PROPERTIES
                          DEPENDS vmec_freeb_precon2d_mgrid_tokamak
                          PROCESSORS $<TARGET_PROPERTY:stell,MPIEXEC_MAX_NUMPROCS>
                          RESOURCE_LOCK freeb_precon2d_test)

    foreach (check fsqr:1.0E-13 fsqz:1.0E-13 fsql:1.0E-13 ctor:1.0E-7 volume_p:2.0E-3 wb:1.0E-6 iotaf:1.0E-3 rmnc:5.0E-4 zmns:5.0E-4)
        string (REPLACE ":" ";" check ${check})
        list (GET check 0 quantity)
        list (GET check 1 tolerance)
        add_test (NAME    vmec_freeb_precon2d_tokamak_${mode}_check_${quantity}
                  COMMAND $<TARGET_PROPERTY:xnetcdf_diff,BINARY_DIR>/xnetcdf_diff -netcdf_file1=wout_tokamak_ref.vmec.nc -netcdf_file2=wout_tokamak_${mode}.vmec.nc -quantity=${quantity} -tol=${tolerance})
        set_tests_properties (vmec_freeb_precon2d_tokamak_${mode}_check_${quantity}
                              PROPERTIES
                              DEPENDS "vmec_freeb_precon2d_tokamak_ref;vmec_freeb_precon2d_tokamak_${mode}")
    endforeach ()
endforeach ()

#  3D free-boundary finite-beta net-current stellarator (NFP = 5, NTOR = 4, MPOL = 5).
add_test (NAME    vmec_freeb_precon2d_stell_ref
          COMMAND $<TARGET_PROPERTY:xvmec,BINARY_DIR>/xvmec input.stell_ref.vmec)
set_tests_properties (vmec_freeb_precon2d_stell_ref
                      PROPERTIES
                      DEPENDS vmec_freeb_precon2d_mgrid_stellarator
                      RESOURCE_LOCK freeb_precon2d_test)

foreach (mode cg gmres)
    add_test (NAME    vmec_freeb_precon2d_stell_${mode}_serial
              COMMAND $<TARGET_PROPERTY:xvmec,BINARY_DIR>/xvmec input.stell_${mode}_serial.vmec)
    set_tests_properties (vmec_freeb_precon2d_stell_${mode}_serial
                          PROPERTIES
                          DEPENDS vmec_freeb_precon2d_mgrid_stellarator
                          ENVIRONMENT "PARVMEC=FALSE"
                          RESOURCE_LOCK freeb_precon2d_test)

    add_test (NAME    vmec_freeb_precon2d_stell_${mode}
              COMMAND $<TARGET_PROPERTY:stell,MPIEXEC_EXECUTABLE> $<TARGET_PROPERTY:stell,MPIEXEC_NUMPROC_FLAG> $<TARGET_PROPERTY:stell,MPIEXEC_MAX_NUMPROCS> $<TARGET_PROPERTY:xvmec,BINARY_DIR>/xvmec input.stell_${mode}.vmec)
    set_tests_properties (vmec_freeb_precon2d_stell_${mode}
                          PROPERTIES
                          DEPENDS vmec_freeb_precon2d_mgrid_stellarator
                          PROCESSORS $<TARGET_PROPERTY:stell,MPIEXEC_MAX_NUMPROCS>
                          RESOURCE_LOCK freeb_precon2d_test)
endforeach ()

foreach (target cg cg_serial gmres gmres_serial)
    foreach (check fsqr:1.0E-13 fsqz:1.0E-13 fsql:1.0E-13 ctor:1.0E-7 volume_p:5.0E-5 wb:1.0E-8 iotaf:5.0E-4 rmnc:5.0E-4 zmns:5.0E-4 bmnc:5.0E-4)
        string (REPLACE ":" ";" check ${check})
        list (GET check 0 quantity)
        list (GET check 1 tolerance)
        add_test (NAME    vmec_freeb_precon2d_stell_${target}_check_${quantity}
                  COMMAND $<TARGET_PROPERTY:xnetcdf_diff,BINARY_DIR>/xnetcdf_diff -netcdf_file1=wout_stell_ref.vmec.nc -netcdf_file2=wout_stell_${target}.vmec.nc -quantity=${quantity} -tol=${tolerance})
        set_tests_properties (vmec_freeb_precon2d_stell_${target}_check_${quantity}
                              PROPERTIES
                              DEPENDS "vmec_freeb_precon2d_stell_ref;vmec_freeb_precon2d_stell_${target}")
    endforeach ()
endforeach ()
