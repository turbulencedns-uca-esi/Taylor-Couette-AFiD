!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: ReadInputFile.F90                              !
!    CONTAINS: subroutine ReadInputFile, ReadNamelistFile,!
!     ReadBouFile, WriteInputUsed                         !
!                                                         !
!    PURPOSE: Read the run parameters from input.nml      !
!     (Fortran namelist), or from the older bou.in and    !
!     rcuts.in                                            !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!     input.nml holds the groups below, in any order; inside a group
!     the entries are name = value, in any order, and "!" starts a
!     comment. Entries left out keep the default given here. A misspelt
!     name stops the run with a message.
!
!       &grid      nth, nr, nz, rint, rext, height, lamb, istr_r, str_r
!       &timestep  dt, ntst, tmax, walltimemax, tout, idtv, dtmin,
!                  dtmax, cflmax, cfllim, resid, vmax, nsst
!       &physics   inv_nu, rotp, irotframe, re_s, r_omega
!       &walls     v_inner, v_outer, ampl_pert, freq_pert,
!                  minstrt, minstrz, multmin
!       &run       nread, ireset
!       &output    tsta, staread, r_cuts, out_thcut, out_stwave,
!                  tframe2d, out_3dfield, tframe3d
!
!     Without input.nml the code reads bou.in in the old fixed layout,
!     and rcuts.in for the radial cuts. Either way rank 0 writes the
!     values used to input_used.nml, which can be renamed to input.nml
!     (this converts an old bou.in).

      subroutine ReadInputFile
      use param, only: inputfile,nthm,nzm,nrm,nthp=>nth,nzp=>nz,nrp=>nr, &
          alx3,str,istr,limitCFL,limitVel,starea,virotint,virotext, &
          omegapert,sizepert,ren,romeg,res_in,romega_in,dtfirst, &
          wallsec=>walltimemax,nslabr,dpthcut,dpstave,dpfullf, &
          variabletstep,readflow,resetlogstime,readstats, &
          dumpslabr,dumpslabt,dumpstave,dumpfullf
      use stat3_param, only: rslab
      use input_nml
      implicit none
      logical :: fexist

!     defaults (-1: required)
      nth = -1; nr = -1; nz = -1
      rint = 1.d0; rext = -1.d0; height = -1.d0; lamb = -1.d0
      istr_r = 0; str_r = 0.d0
      dt = -1.d0
      ntst = huge(1)/2
      tmax = 1.d30
      walltimemax = 1.d10        ! hours
      tout = 1.d0
      idtv = 1
      dtmin = 1.d-8
      dtmax = -1.d0              ! -1: same as dt
      cflmax = 1.d0
      cfllim = 1.d0
      resid = 1.d-2
      vmax = 1.d3
      nsst = 3
      inv_nu = -1.d0
      rotp = 0.d0
      irotframe = 0
      re_s = -1.d0
      r_omega = 0.d0
      v_inner = 0.d0; v_outer = 0.d0
      ampl_pert = 0.d0; freq_pert = 1.d0
      minstrt = 0; minstrz = 0; multmin = 0
      nread = 0; ireset = 0
      tsta = 0.d0
      staread = 0
      r_cuts = -1.d0             ! -1: no cut
      out_thcut = 0; out_stwave = 0; out_3dfield = 0
      tframe2d = 1.d30; tframe3d = 1.d30

      inquire(file='input.nml', exist=fexist)
      if(fexist) then
        inputfile = 'input.nml'
        call ReadNamelistFile
      else
        inquire(file='bou.in', exist=fexist)
        call Require(fexist,'neither input.nml nor bou.in found')
        inputfile = 'bou.in'
        call ReadBouFile
      endif

      call Require(nth.gt.0.and.nr.gt.0.and.nz.gt.0.and.rext.gt.rint &
         .and.height.gt.0.d0.and.lamb.gt.0.d0, &
         '&grid needs nth, nr, nz, rext (> rint), height and lamb')
      call Require(dt.gt.0.d0,'dt (&timestep) is required')
      if(dtmax.le.0.d0) dtmax = dt
!     fixed time step: dt is used throughout
      if(idtv.eq.0) dtmax = dt
      call Require(tout.gt.0.d0.and.tframe2d.gt.0.d0.and. &
         tframe3d.gt.0.d0,'tout, tframe2d and tframe3d must be positive')
      call Require(nsst.eq.1.or.nsst.eq.3,'nsst must be 1 or 3')
!RO   Only these radial grids are implemented in CreateGrid
      call Require(istr_r.eq.0.or.istr_r.eq.4.or.istr_r.eq.6, &
         'istr_r must be 0, 4 or 6')
      call Require(istr_r.ne.4.or.str_r.gt.0.d0, &
         'istr_r = 4 needs str_r > 0')
      call Require(irotframe.eq.0.or.irotframe.eq.1, &
         'irotframe must be 0 or 1')

!RO   IROTFRAME=1: the frame rotates with Omega_rf such that the cylinders
!RO   move with equal and opposite speeds, inner +U/2, outer -U/2.
!RO   Units: length r_i (so d = rext-rint), velocity U. Then
!RO     Re_s    = U d / nu            -> 1/NU = Re_s/d
!RO     R_Omega = 2 Omega_rf d / U    -> ROTP = 2 Omega_rf = R_Omega/d
!RO   and v_inner, v_outer, inv_nu and rotp are overridden.
!RO   (Dubrulle et al. 2005 convention: pure ICR R_Omega = 1-eta, Rayleigh
!RO    line R_Omega = 1, pure OCR R_Omega = (eta-1)/eta.)
      if(irotframe.eq.1) then
        call Require(re_s.gt.0.d0,'irotframe = 1 needs re_s (and r_omega)')
        virotint =  0.5d0
        virotext = -0.5d0
        ren   = re_s/(rext-rint)
        romeg = r_omega/(rext-rint)
      else
        call Require(inv_nu.gt.0.d0,'inv_nu (&physics) is required')
        virotint = v_inner
        virotext = v_outer
        ren   = inv_nu
        romeg = rotp
      endif
      res_in = re_s; romega_in = r_omega

!     copy to the internal names
      nthm = nth; nrm = nr; nzm = nz
      nthp = nthm+1
      nzp = nzm+1
      nrp = nrm+1
      alx3 = height
      istr = istr_r; str = str_r
      dtfirst = dt
      limitCFL = cflmax; limitVel = vmax
      wallsec = walltimemax*3600.d0
      sizepert = ampl_pert; omegapert = freq_pert
      starea = staread
      dpthcut = out_thcut; dpstave = out_stwave; dpfullf = out_3dfield

!     radial cuts: the entries of r_cuts that were given
      nslabr = count(r_cuts.gt.0.d0)
      rslab(1:nslabr) = pack(r_cuts,r_cuts.gt.0.d0)

      if(idtv.eq.0) variabletstep = .false.
      if(nread.ne.0) readflow = .true.
      if(ireset.ne.0) resetlogstime = .true.
      if(nslabr.ne.0) dumpslabr = .true.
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

      contains

!     stop with a message if a condition does not hold (MPI has not
!     started yet, so every process prints it)
      subroutine Require(ok,text)
      logical, intent(in) :: ok
      character(len=*), intent(in) :: text
      if(ok) return
      write(6,*) 'Input error (',trim(inputfile),'): ',text
      stop 1
      end subroutine Require

      end subroutine ReadInputFile

!***********************************************************************

      subroutine ReadNamelistFile
      use input_nml
      implicit none
      integer :: u,ios
      character(len=256) :: msg

      open(newunit=u,file='input.nml',status='old',action='read')
      msg = ' '
!     a missing group keeps its defaults (ios<0), a bad entry stops the run
      read(u,nml=grid,iostat=ios,iomsg=msg);     call Check('grid')
      read(u,nml=timestep,iostat=ios,iomsg=msg); call Check('timestep')
      read(u,nml=physics,iostat=ios,iomsg=msg);  call Check('physics')
      read(u,nml=walls,iostat=ios,iomsg=msg);    call Check('walls')
      read(u,nml=run,iostat=ios,iomsg=msg);      call Check('run')
      read(u,nml=output,iostat=ios,iomsg=msg);   call Check('output')
      close(u)

      return

      contains

      subroutine Check(name)
      character(len=*), intent(in) :: name
      if(ios.gt.0) then
        write(6,*) 'input.nml, group &',name,': ',trim(msg)
        stop 1
      endif
      rewind(u)
      end subroutine Check

      end subroutine ReadNamelistFile

!***********************************************************************
!     The old fixed layout: header lines alternate with value lines.
!     The wall-time limit is in seconds there, and hours in input.nml.

      subroutine ReadBouFile
      use input_nml
      implicit none
      character(len=4) :: dummy
      integer :: u,ios,ncut
      real(dp) :: wtsec
      logical :: fexist

      open(newunit=u,file='bou.in',status='old',action='read')
        read(u,301) dummy
        read(u,*) nth,nz,nr,nsst,idtv,nread
        read(u,301) dummy
        read(u,*) ntst,tout,tmax,ireset,wtsec
        read(u,301) dummy
        read(u,*) height,rint,rext,istr_r,str_r,lamb
        read(u,301) dummy
        read(u,*) v_inner,v_outer,ampl_pert,freq_pert
        read(u,301) dummy
        read(u,*) inv_nu,rotp,resid,cflmax
        read(u,301) dummy
        read(u,*) tsta,staread
        read(u,301) dummy
        read(u,*) dtmin,dtmax,vmax,cfllim
        read(u,301) dummy
        read(u,*) ncut,out_thcut,out_stwave,tframe2d
        read(u,301) dummy
        read(u,*) out_3dfield,tframe3d
        read(u,301) dummy
        read(u,*) minstrt,minstrz,multmin
!RO   Optional last block: rotating-frame formulation
        read(u,301,iostat=ios) dummy
        if(ios.eq.0) read(u,*,iostat=ios) irotframe,re_s,r_omega
        if(ios.ne.0) then
          irotframe = 0; re_s = -1.d0; r_omega = 0.d0
        endif
301     format(a4)
      close(u)

      walltimemax = wtsec/3600.d0
!     there, a variable step starts from dtmin and a fixed one is dtmax
      dt = dtmin
      if(idtv.eq.0) dt = dtmax

      if(ncut.ne.0) then
       inquire(file='rcuts.in',exist=fexist)
       if(fexist) then
        ncut = min(ncut,9)
        open(newunit=u,file='rcuts.in',status='old',action='read')
        read(u,301) dummy
        read(u,*) r_cuts(1:ncut)
        close(u)
       else
        write(6,*) "rcuts.in not found turning off slab dump"
       endif
      endif

      return
      end subroutine ReadBouFile

!***********************************************************************
!     Record the parameters of the run (called by rank 0 only)

      subroutine WriteInputUsed
      use input_nml
      implicit none
      integer :: u

      open(newunit=u,file='input_used.nml',status='replace')
      write(u,'(a)') '! parameters of this run (rename to input.nml to reuse)'
      write(u,nml=grid)
      write(u,nml=timestep)
      write(u,nml=physics)
      write(u,nml=walls)
      write(u,nml=run)
      write(u,nml=output)
      close(u)

      return
      end subroutine WriteInputUsed
