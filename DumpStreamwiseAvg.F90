!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: DumpStreamwiseAvg.F90                          !
!    CONTAINS: subroutine DumpStreamwiseAvg               !
!                                                         ! 
!    PURPOSE: Write down streamwise averages of the       !
!     velocity fields.                                    !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine DumpStreamwiseAvg
      use mpih
      use param
      use local_arrays, only: qt,qr,qz
      use decomp_2d, only: xstart,xend,nrank
      implicit none
      integer :: k,j,itime,i
      real(dp) :: vtcc(nrm,nzm)
      real(dp) :: vrcc(nrm,nzm)
      real(dp) :: vzcc(nrm,nzm)
      real(dp) :: usnthm
      character*70 :: filnamvt
      character*70 :: filnamvr
      character*70 :: filnamvz
      character*30 :: dsetnam
      character*24 ipfi
      character*70 :: filnamxmf

      vtcc = 0.0d0
      vrcc = 0.0d0
      vzcc = 0.0d0
      usnthm = 1.0d0 / real(nthm,dp)

       do i=xstart(3),xend(3)
        do j=xstart(2),xend(2)
         do k=1,nrm
           vtcc(k,j) = vtcc(k,j)+qt(k,j,i)*usnthm
           vrcc(k,j) = vrcc(k,j)+qr(k,j,i)*usrc(k)*usnthm
           vzcc(k,j) = vzcc(k,j)+qz(k,j,i)*usnthm
          enddo
         enddo
        end do

      call MpiSumReal1D(vtcc,nrm*nzm)
      call MpiSumReal1D(vrcc,nrm*nzm)
      call MpiSumReal1D(vzcc,nrm*nzm)

!RO   unique name tag (collective; never overwrites an earlier dump)
      call SnapshotTag('stave/slabvt_ax_',ipfi)

      if (ismaster) then


      filnamvt='stave/slabvt_ax_'//trim(ipfi)//'.h5'
      filnamvr='stave/slabvr_ax_'//trim(ipfi)//'.h5'
      filnamvz='stave/slabvz_ax_'//trim(ipfi)//'.h5'

      dsetnam='vt'
      call HdfWriteSerialReal2D(filnamvt,dsetnam,nrm,nzm,vtcc)
      dsetnam='vr'
      call HdfWriteSerialReal2D(filnamvr,dsetnam,nrm,nzm,vrcc)
      dsetnam='vz'
      call HdfWriteSerialReal2D(filnamvz,dsetnam,nrm,nzm,vzcc)

      endif


      return
      end subroutine DumpStreamwiseAvg

      
