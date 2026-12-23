!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: ReadInputFile.F90                              !
!    CONTAINS: subroutine ReadInputFile, ReadBouFile,     !
!     ReadNamelistFile                                    !
!                                                         ! 
!    PURPOSE: Read parameters from the namelist file      !
!     input.nml if present, or else from bou.in           !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ReadInputFile
      use param
      use mpih
      implicit none
      logical :: fexist

!RO   input.nml (Fortran namelist) is used if it exists, bou.in otherwise
      inquire(file='input.nml', exist=fexist)
      if(fexist) then
        inputfile = 'input.nml'
        call ReadNamelistFile
      else
        inputfile = 'bou.in'
        call ReadBouFile
      endif

      if(irotframe.eq.1) then
        virotint =  0.5d0
        virotext = -0.5d0
        ren   = res_in/(rext-rint)
        romeg = romega_in/(rext-rint)
      else if(irotframe.ne.0) then
        write(6,*) 'IROTFRAME must be 0 or 1, got ',irotframe
        stop 1
      endif

!RO   Only these radial grids are implemented in CreateGrid
      if(istr.ne.0.and.istr.ne.4.and.istr.ne.6) then
        write(6,*) 'ISTR must be 0, 4 or 6, got ',istr
        stop 1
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

!***********************************************************************

      subroutine ReadBouFile
      use param
      implicit none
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

      return
      end subroutine ReadBouFile

!***********************************************************************
!RO   Namelist input: one group, &input ... /, with the parameter names of
!RO   bou.in (1/NU is called INV_NU), in any order. Parameters without a
!RO   default below must be given; an unknown name stops the run.

      subroutine ReadNamelistFile
      use param, only: dp,nthm,nzm,nrm,nsst,idtv,nread,ntst,tout,tmax, &
          ireset,walltimemax,alx3,rint,rext,istr,str,lamb,virotint, &
          virotext,sizepert,omegapert,ren,romeg,resid,limitCFL,tsta, &
          starea,dtmin,dtmax,limitVel,cfllim,nslabr,dpthcut,dpstave, &
          tframe2d,dpfullf,tframe3d,minstrt,minstrz,multmin,irotframe, &
          res_in,romega_in
      implicit none
      integer, parameter  :: iunset = -huge(1)
      real(dp), parameter :: runset = -huge(1.d0)
      integer  :: ntm,staread
      integer  :: nout_rcut,out_thcut,out_stwave,out_3dfield
      real(dp) :: alx3d,str3,ampl_pert,freq_pert,inv_nu,rotp,cflmax
      real(dp) :: vmax,re_s,r_omega
      integer  :: ios
      logical  :: ok
      character(len=256) :: msg

      namelist /input/ ntm,nzm,nrm,nsst,idtv,nread, &
          ntst,tout,tmax,ireset,walltimemax, &
          alx3d,rint,rext,istr,str3,lamb, &
          virotint,virotext,ampl_pert,freq_pert, &
          inv_nu,rotp,resid,cflmax, tsta,staread, &
          dtmin,dtmax,vmax,cfllim, &
          nout_rcut,out_thcut,out_stwave,tframe2d, &
          out_3dfield,tframe3d, minstrt,minstrz,multmin, &
          irotframe,re_s,r_omega

!     required
      ntm=iunset; nzm=iunset; nrm=iunset
      tout=runset; tmax=runset; walltimemax=runset
      alx3d=runset; rext=runset; str3=runset; lamb=runset
      dtmax=runset
!     required, depending on other parameters
      virotint=runset; virotext=runset; inv_nu=runset
      re_s=runset; r_omega=runset
      tframe2d=runset; tframe3d=runset
!     defaults
      nsst=3; idtv=1; nread=0; ireset=0; ntst=1000000000
      rint=1.d0; istr=6
      ampl_pert=0.d0; freq_pert=1.d0; rotp=0.d0
      resid=1.d-2; cflmax=1.d0; cfllim=1.d0; dtmin=1.d-8; vmax=1.d3
      tsta=0.d0; staread=0
      nout_rcut=0; out_thcut=0; out_stwave=0; out_3dfield=0
      minstrt=0; minstrz=0; multmin=0
      irotframe=0

      open(unit=15,file='input.nml',status='old',action='read')
      read(15,nml=input,iostat=ios,iomsg=msg)
      close(15)
      if(ios.ne.0) then
        write(6,*) 'Error in input.nml (group &input): ',trim(msg)
        stop 1
      endif

      ok = .true.
      call need('NTM',ntm.ne.iunset)
      call need('NZM',nzm.ne.iunset)
      call need('NRM',nrm.ne.iunset)
      call need('TOUT',tout.ne.runset)
      call need('TMAX',tmax.ne.runset)
      call need('WALLTIMEMAX',walltimemax.ne.runset)
      call need('ALX3D',alx3d.ne.runset)
      call need('REXT',rext.ne.runset)
      call need('LAMB',lamb.ne.runset)
      call need('DTMAX',dtmax.ne.runset)
      call need('STR3 (ISTR is not 0)',istr.eq.0.or.str3.ne.runset)
      if(irotframe.eq.1) then
        call need('RE_S (IROTFRAME=1)',re_s.ne.runset)
        call need('R_OMEGA (IROTFRAME=1)',r_omega.ne.runset)
      else
        call need('VIROTINT',virotint.ne.runset)
        call need('VIROTEXT',virotext.ne.runset)
        call need('INV_NU',inv_nu.ne.runset)
      endif
      call need('TFRAME2D (2D output is on)',tframe2d.ne.runset.or. &
         (nout_rcut.eq.0.and.out_thcut.eq.0.and.out_stwave.eq.0))
      call need('TFRAME3D (3D output is on)',tframe3d.ne.runset.or. &
          out_3dfield.eq.0)
      if(.not.ok) stop 1

!     names that differ inside the code
      nthm=ntm
      alx3=alx3d
      str=0.d0
      if(str3.ne.runset) str=str3
      sizepert=ampl_pert; omegapert=freq_pert
      ren=inv_nu; romeg=rotp; limitCFL=cflmax; limitVel=vmax
      starea=staread
      nslabr=nout_rcut; dpthcut=out_thcut; dpstave=out_stwave
      dpfullf=out_3dfield
      res_in=re_s; romega_in=r_omega

      return

      contains

      subroutine need(name,given)
      character(len=*), intent(in) :: name
      logical, intent(in) :: given
      if(.not.given) then
        write(6,*) 'input.nml: missing required parameter ',name
        ok = .false.
      endif
      end subroutine need

      end subroutine ReadNamelistFile
