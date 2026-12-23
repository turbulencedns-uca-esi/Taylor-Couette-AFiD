!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: HdfRoutines.F90                                !
!    CONTAINS: subroutines MPI*                           !
!                                                         ! 
!    PURPOSE: Wrappers for MPI Routines                   !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine MpiBcastInt(n)
      use mpih
      implicit none
      integer, intent(inout) :: n
      
      call MPI_BCAST(n,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)

      return
      end subroutine MpiBcastInt

!==============================================================================

      subroutine MpiBcastReal(n)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: n
      
      call MPI_BCAST(n,1,MDP,0,MPI_COMM_WORLD,ierr)

      return
      end subroutine MpiBcastReal
!==============================================================================

      subroutine MpiBarrier
      use mpih
      implicit none
      
      call MPI_BARRIER(MPI_COMM_WORLD,ierr)

      return
      end subroutine MpiBarrier

!==============================================================================

!RO   All reductions return the result on every rank. (The ones without "All"
!RO   in the name used MPI_REDUCE and left var undefined on ranks other than 0.)

      subroutine MpiSumRealScalar(var)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: var
      real(dp) :: buf
      
       call MPI_ALLREDUCE(var,buf,1, &
        MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)

       var = buf

      return
      end subroutine MpiSumRealScalar
!==============================================================================

      subroutine MpiMaxRealScalar(var)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: var
      real(dp) :: buf
      
       call MPI_ALLREDUCE(var,buf,1, &
        MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 
       var = buf

      return
      end subroutine MpiMaxRealScalar
!==============================================================================

      subroutine MpiAllMaxRealScalar(var)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: var
      real(dp) :: buf
      
       call MPI_ALLREDUCE(var,buf,1, &
        MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 
       var = buf

      return
      end subroutine MpiAllMaxRealScalar
!==============================================================================

      subroutine MpiMinRealScalar(var)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: var
      real(dp) :: buf
      
       call MPI_ALLREDUCE(var,buf,1, &
        MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierr)
 
       var = buf

      return
      end subroutine MpiMinRealScalar
!==============================================================================

      subroutine MpiSumReal1D(var,sz)
      use precision_mod, only: dp
      use mpih
      implicit none
      integer, intent(in) :: sz
      real(dp), intent(inout), dimension(1:sz) :: var
      real(dp), dimension(1:sz) :: buf
      
       call MPI_ALLREDUCE(var,buf,sz, &
        MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 
       var = buf

      return
      end subroutine MpiSumReal1D
!==============================================================================
      subroutine MpiAllSumReal1D(var,sz)
      use precision_mod, only: dp
      use mpih
      implicit none
      integer, intent(in) :: sz
      real(dp), intent(inout), dimension(1:sz) :: var
      real(dp), dimension(1:sz) :: buf
      
       call MPI_ALLREDUCE(var,buf,sz, &
        MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 
       var = buf

      return
      end subroutine MpiAllSumReal1D
!==============================================================================

      subroutine MpiAbort
      use mpih
      implicit none
      call MPI_ABORT(MPI_COMM_WORLD,1,ierr)

      return
      end subroutine MpiAbort
!==============================================================================

      subroutine SnapshotTag(probe,tag)
!RO   Name tag for snapshot/slice files: the time in units of 1e-3 as 8 digits
!RO   (e.g. 00012340 for t = 12.34), wider once t >= 1e5. If the file
!RO   probe//tag//'.h5' already exists (a run restarted with IRESET=1, or two
!RO   dumps less than 1e-3 apart), _1, _2, ... is appended, so a dump never
!RO   overwrites an earlier one. Collective: call it on all ranks.
      use param, only: time, ismaster
      use mpih
      implicit none
      character(len=*), intent(in) :: probe
      character(len=24), intent(out) :: tag
      character(len=24) :: base
      integer(kind=8) :: itime
      integer :: n
      logical :: ex

      itime = nint(1000.d0*time, kind=8)
      if (itime.lt.100000000_8) then
        write(base,'(i8.8)') itime
      else
        write(base,'(i0)') itime
      endif
      tag = base
      if (ismaster) then
        n = 0
        inquire(file=trim(probe)//trim(tag)//'.h5', exist=ex)
        do while (ex)
          n = n+1
          write(tag,'(a,"_",i0)') trim(base), n
          inquire(file=trim(probe)//trim(tag)//'.h5', exist=ex)
        enddo
      endif
      call MPI_BCAST(tag,len(tag),MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)

      return
      end subroutine SnapshotTag
