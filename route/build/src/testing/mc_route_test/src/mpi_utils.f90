! Lightweight serial mpi_utils for isolating mc_route in a unit test
MODULE mpi_utils
  USE nrtype
  implicit none
  public :: shr_mpi_reduce
  INTERFACE shr_mpi_reduce ; module procedure shr_mpi_reduceRealV ; END INTERFACE
CONTAINS
  SUBROUTINE shr_mpi_reduceRealV(local, op, global, ierr, message)
    real(dp),     intent(in)  :: local(:)
    character(*), intent(in)  :: op
    real(dp),     intent(out) :: global(:)
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message
    ierr=0; message=''
    global=local
  END SUBROUTINE shr_mpi_reduceRealV
END MODULE mpi_utils
