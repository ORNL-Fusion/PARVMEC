!*******************************************************************************
!>  @file multiple_readin_test.f90
!>  @brief Regression test calling runvmec on four inputs in one MPI process.
!>
!>  Exercises a partial numsteps run that exits with more_iter_flag followed by
!>  a larger multi-grid fixed-boundary solve, a fixed-to-free boundary switch,
!>  and a second free-boundary solve with a larger angular grid.
!*******************************************************************************
      PROGRAM multiple_readin_test
      USE vmec_params, ONLY: restart_flag, readin_flag, timestep_flag,         &
                             output_flag, cleanup_flag, reset_jacdt_flag,      &
                             more_iter_flag, norm_term_flag,                   &
                             successful_term_flag
      USE parallel_include_module, ONLY: MPI_COMM_WORLD, MPI_ERR
      USE parallel_vmec_module, ONLY: MyEnvVariables, InitializeParallel,      &
                                      FinalizeParallel

      IMPLICIT NONE

      INTERFACE
         SUBROUTINE runvmec(ictrl_array, input_file0, lscreen, RVC_COMM,       &
                            reset_file_name)
         IMPLICIT NONE
         INTEGER, DIMENSION(5), INTENT(INOUT), TARGET :: ictrl_array
         LOGICAL, INTENT(IN)                          :: lscreen
         CHARACTER(LEN=*), INTENT(IN)                 :: input_file0
         INTEGER, INTENT(IN), OPTIONAL                :: RVC_COMM
         CHARACTER(LEN=*), OPTIONAL                   :: reset_file_name
         END SUBROUTINE
      END INTERFACE

!  Local Variables
!>  Reverse-communication control vector passed to runvmec.
      INTEGER, DIMENSION(5) :: ictrl
!>  Duplicated MPI communicator passed to runvmec.
      INTEGER               :: rvc_comm

!  Local Parameters
!>  Control flag mask running a full readin, solve, output, and cleanup cycle.
      INTEGER, PARAMETER    :: full_flags = restart_flag + readin_flag +       &
                                            timestep_flag + output_flag +      &
                                            cleanup_flag + reset_jacdt_flag

!  Start of executable code
      CALL MyEnvVariables
      CALL InitializeParallel
      CALL MPI_Comm_dup(MPI_COMM_WORLD, rvc_comm, MPI_ERR)

!  1. Partial 3D fixed-boundary run stopping at numsteps = 15 (more_iter_flag).
      ictrl(1) = full_flags
      ictrl(2) = 0
      ictrl(3) = 15
      ictrl(4) = 0
      ictrl(5) = 0
      CALL runvmec(ictrl, 'input.test_small.vmec', .FALSE., rvc_comm)
      IF (ictrl(2) .NE. more_iter_flag .AND.                                   &
          ictrl(2) .NE. norm_term_flag .AND.                                   &
          ictrl(2) .NE. successful_term_flag) THEN
         STOP 1
      END IF

!  2. Larger 2-grid 3D fixed-boundary run with readin_flag after more_iter_flag.
      ictrl(1) = full_flags
      ictrl(2) = 0
      ictrl(3) = 0
      ictrl(4) = 0
      ictrl(5) = 1
      CALL runvmec(ictrl, 'input.test_large.vmec', .FALSE., rvc_comm)
      IF (ictrl(2) .NE. norm_term_flag .AND.                                   &
          ictrl(2) .NE. successful_term_flag) THEN
         STOP 2
      END IF

!  3. Free-boundary run after a fixed-boundary solve in the same process.
      ictrl(1) = full_flags
      ictrl(2) = 0
      ictrl(3) = 0
      ictrl(4) = 0
      ictrl(5) = 2
      CALL runvmec(ictrl, 'input.test_free1.vmec', .FALSE., rvc_comm)
      IF (ictrl(2) .NE. norm_term_flag .AND.                                   &
          ictrl(2) .NE. successful_term_flag) THEN
         STOP 3
      END IF

!  4. Second free-boundary run with a larger vacuum and radial grid.
      ictrl(1) = full_flags
      ictrl(2) = 0
      ictrl(3) = 0
      ictrl(4) = 0
      ictrl(5) = 3
      CALL runvmec(ictrl, 'input.test_free2.vmec', .FALSE., rvc_comm)
      IF (ictrl(2) .NE. norm_term_flag .AND.                                   &
          ictrl(2) .NE. successful_term_flag) THEN
         STOP 4
      END IF

      CALL MPI_Comm_free(rvc_comm, MPI_ERR)
      CALL FinalizeParallel

      END PROGRAM
