!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: ReadInputFile.F90                              !
!    CONTAINS: subroutine ReadInputFile                   !
!                                                         ! 
!    PURPOSE: Read parameters from bou.in file            !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ReadInputFile
      use param
      use mpih
      implicit none
      logical :: fexist
      character(len=4) :: dummy
      integer :: ios

       open(unit=15,file='bou.in',status='old')
        read(15,301) dummy
        read(15,*) nthm,nzm,nrm,nsst,idtv,nread
        read(15,301) dummy
        read(15,*) ntst,tout,tmax,ireset,walltimemax
        read(15,301) dummy
        read(15,*) alx3,rint,rext,istr,str,lamb
        read(15,301) dummy
        read(15,*) virotint,virotext,sizepert,omegapert
        read(15,301) dummy
        read(15,*) ren,romeg,resid,limitCFL
        read(15,301) dummy
        read(15,*) tsta,starea
        read(15,301) dummy       
        read(15,*) dtmin,dtmax,limitVel,cfllim  
        read(15,301) dummy       
        read(15,*) nslabr, dpthcut, dpstave, tframe2d
        read(15,301) dummy       
        read(15,*) dpfullf, tframe3d
        read(15,301) dummy       
        read(15,*) minstrt, minstrz, multmin
!RO   Optional last block: rotating-frame formulation. If the block is
!RO   absent (old bou.in files) or IROTFRAME=0, everything is as before.
!RO   IROTFRAME=1: the frame rotates with Omega_rf such that the cylinders
!RO   move with equal and opposite speeds, inner +U/2, outer -U/2.
!RO   Units: length r_i (so d = rext-rint), velocity U. Then
!RO     Re_s    = U d / nu            -> 1/NU = Re_s/d
!RO     R_Omega = 2 Omega_rf d / U    -> ROTP = 2 Omega_rf = R_Omega/d
!RO   and VIROTINT, VIROTEXT, 1/NU and ROTP given above are overridden.
!RO   (Dubrulle et al. 2005 convention: pure ICR R_Omega = 1-eta, Rayleigh
!RO    line R_Omega = 1, pure OCR R_Omega = (eta-1)/eta.)
        read(15,301,iostat=ios) dummy
        if(ios.eq.0) read(15,*,iostat=ios) irotframe,res_in,romega_in
        if(ios.ne.0) irotframe=0
301     format(a4)
      close(15)

      if(irotframe.eq.1) then
        virotint =  0.5d0
        virotext = -0.5d0
        ren   = res_in/(rext-rint)
        romeg = romega_in/(rext-rint)
      else if(irotframe.ne.0) then
        write(6,*) 'IROTFRAME must be 0 or 1, got ',irotframe
        stop
      endif

!RO   Only these radial grids are implemented in CreateGrid
      if(istr.ne.0.and.istr.ne.4.and.istr.ne.6) then
        write(6,*) 'ISTR must be 0, 4 or 6, got ',istr
        stop
      endif

      nth=nthm+1
      nz=nzm+1                                                          
      nr=nrm+1

      if(idtv.eq.0) variabletstep = .false.
      if(nread.ne.0) readflow = .true.
      if(ireset.ne.0) resetlogstime = .true.

      if(nslabr.ne.0) then
       inquire(file='./rcuts.in', exist=fexist) 
       if(fexist) then
        dumpslabr = .true.
       else
        write(6,*) "rcuts.in not found turning off slab dump"
       end if
      endif

      if(dpthcut.ne.0) dumpslabt = .true.
      if(dpstave.ne.0) dumpstave = .true.
      if(dpfullf.ne.0) dumpfullf = .true.

      if(starea.ne.0) then 
       inquire(file='stats/stafield_master.h5', exist=fexist) 
       if(fexist) then
        readstats = .true.
        if (.not. readflow) write(6,*) 'Warning: Restarting', &
         ' flowfield with statistics read'
       else
        write(6,*) "stats data not found"
       end if
      endif

      return
      end
