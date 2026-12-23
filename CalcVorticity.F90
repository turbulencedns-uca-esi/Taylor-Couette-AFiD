!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: CalcVorticity.F90                              !
!    CONTAINS: subroutine CalcVorticity, WallGradients    !
!                                                         ! 
!    PURPOSE: Calculates the three components of          !
!     vorticity using the instantaneous velocity          !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CalcVorticity
      use param
      use local_arrays, only: vortt,vortr,vortz,qr,qz,qt
      use decomp_2d, only: xstart,xend
      implicit none
      integer :: kc,kp,jp,jm,jc,ic,im,ip
      integer :: kmm,kpp
      real(dp) :: durdz,duzdr,dutdr,durdt,duzdt,dutdz
      real(dp), dimension(xstart(2):xend(2),xstart(3):xend(3)) :: &
               domi,domo,duzi,duzo

!RO   radial derivatives in the first and last cells, using the wall
      call WallGradients(domi,domo,duzi,duzo)


!$OMP  PARALLEL DO &
!$OMP& DEFAULT(none) &
!$OMP& SHARED(qt,qr,qz,usrc,usrm,dxz,udx2mm) &
!$OMP& SHARED(dxt,rm,nrm,kmv,kpv) &
!$OMP& SHARED(vortt,vortr,vortz,xstart,xend) &
!$OMP& SHARED(domi,domo,duzi,duzo) &
!$OMP& PRIVATE(im,ip,ic,jm,jp,jc,kc,kmm,kp,kpp) &
!$OMP& PRIVATE(duzdr,duzdt,dutdz,dutdr,durdt,durdz)
      do ic=xstart(3),xend(3)
       im=ic-1
       ip=ic+1
       do jc=xstart(2),xend(2)
        jm=jc-1
        jp=jc+1
        do kc=1,nrm
         kmm=kmv(kc)
         kpp=kpv(kc)
         kp=kc+1

!     Azimuthal Vorticity
!     d u_r    d u_z
!     ----  - -----
!      d z      d r


      durdz  = ((qr(kp,jp,ic)*usrc(kp)+qr(kc,jp,ic)*usrc(kc)) & 
               -(qr(kp,jm,ic)*usrc(kp)+qr(kc,jm,ic)*usrc(kc)))*dxz*0.25d0

      duzdr  = ((qz(kpp,jc,ic)+qz(kpp,jp,ic)) & 
               -(qz(kmm,jc,ic)+qz(kmm,jp,ic)))*0.5d0*udx2mm(kc)
      if(kc.eq.1)   duzdr = duzi(jc,ic)
      if(kc.eq.nrm) duzdr = duzo(jc,ic)

      vortt(kc,jc,ic) = durdz - duzdr

!     Radial Vorticity
!     1 d uz    d ut
!     ------  - ------
!     r d t     d z

      duzdt  = ((qz(kc,jc,ip)+qz(kc,jp,ip)) & 
               -(qz(kc,jc,im)+qz(kc,jp,im)))*0.25d0*dxt*usrm(kc)

      dutdz  = ((qt(kc,jp,ic)+qt(kc,jp,ip)) & 
               -(qt(kc,jm,ic)+qt(kc,jm,ip)))*0.25d0*dxz 

      vortr(kc,jc,ic) = duzdt - dutdz

!     Axial Vorticity
!  1  d (r u_t)      1 d u_r
!  -  ---------   -  - -----
!  r     d r         r  dt


       dutdr = ((qt(kpp,jc,ic)+qt(kpp,jc,ip))*rm(kpp) & 
               -(qt(kmm,jc,ic)+qt(kmm,jc,ip))*rm(kmm)) & 
               *0.5d0*udx2mm(kc)*usrm(kc)
!RO   wall cells: (1/r) d(r u_t)/dr = r d(u_t/r)/dr + 2 u_t/r
       if(kc.eq.1)   dutdr = rm(kc)*domi(jc,ic) &
               + (qt(kc,jc,ic)+qt(kc,jc,ip))*usrm(kc)
       if(kc.eq.nrm) dutdr = rm(kc)*domo(jc,ic) &
               + (qt(kc,jc,ic)+qt(kc,jc,ip))*usrm(kc)

!RO   (1/r) d u_r/d t: the 1/r factor was missing
       durdt = ((qr(kc,jc,ip)*usrc(kc)+qr(kp,jc,ip)*usrc(kp)) & 
               -(qr(kc,jc,im)*usrc(kc)+qr(kp,jc,im)*usrc(kp)))*dxt*0.25d0*usrm(kc)

       vortz(kc,jc,ic) = dutdr - durdt


      enddo
      enddo
      enddo
!$OMP END PARALLEL DO

      return
      end

!***********************************************************************
!RO   Radial derivatives at the centres of the two wall cells (k=1, nrm):
!RO     domi, domo = d(u_t/r)/dr     duzi, duzo = d u_z/dr
!RO   averaged to the cell centre (tm,zm) like in the interior.
!RO   No-slip points: second-order formula on the three unequally spaced
!RO   points wall, first and second cell centre (exact for a parabola).
!RO   Free-slip points: the wall value is unknown but the wall shear is
!RO   zero, so the parabola has zero slope at the wall.

      subroutine WallGradients(domi,domo,duzi,duzo)
      use param
      use local_arrays, only: qt,qz
      use decomp_2d, only: xstart,xend
      implicit none
      real(dp), dimension(xstart(2):xend(2),xstart(3):xend(3)), &
            intent(out) :: domi,domo,duzi,duzo
      real(dp) :: cwi,c1i,c2i,csi,cwo,c1o,c2o,cso,omwi,omwo
      integer :: ic,jc,ip,jp,ipw,jpw

      call WallCoefficients(rm(1)-rc(1),rm(2)-rm(1),cwi,c1i,c2i,csi)
      call WallCoefficients(rc(nr)-rm(nrm),rm(nrm)-rm(nrm-1), &
                            cwo,c1o,c2o,cso)

!RO   wall angular velocities (inner one including the modulation)
      omwi = (virotint+sizepert*sin(2.d0*pi*omegapert*time))*usrc(1)
      omwo = virotext*usrc(nr)

!$OMP  PARALLEL DO DEFAULT(SHARED) &
!$OMP& PRIVATE(ic,jc,ip,jp,ipw,jpw)
      do ic=xstart(3),xend(3)
       ip=ic+1
       ipw=mod(ic,nthm)+1
       do jc=xstart(2),xend(2)
        jp=jc+1
        jpw=mod(jc,nzm)+1

        domi(jc,ic) = 0.5d0*( &
          grad(omwi,qt(1,jc,ic)*usrm(1),qt(2,jc,ic)*usrm(2), &
               cwi,c1i,c2i,csi,icylsl(jc,ic)) &
         +grad(omwi,qt(1,jc,ip)*usrm(1),qt(2,jc,ip)*usrm(2), &
               cwi,c1i,c2i,csi,icylsl(jc,ipw)))
        duzi(jc,ic) = 0.5d0*( &
          grad(0.d0,qz(1,jc,ic),qz(2,jc,ic), &
               cwi,c1i,c2i,csi,icylsl(jc,ic)) &
         +grad(0.d0,qz(1,jp,ic),qz(2,jp,ic), &
               cwi,c1i,c2i,csi,icylsl(jpw,ic)))

!RO     the outer wall is the mirror image, hence the minus sign
        domo(jc,ic) = -0.5d0*( &
          grad(omwo,qt(nrm,jc,ic)*usrm(nrm),qt(nrm-1,jc,ic)*usrm(nrm-1), &
               cwo,c1o,c2o,cso,ocylsl(jc,ic)) &
         +grad(omwo,qt(nrm,jc,ip)*usrm(nrm),qt(nrm-1,jc,ip)*usrm(nrm-1), &
               cwo,c1o,c2o,cso,ocylsl(jc,ipw)))
        duzo(jc,ic) = -0.5d0*( &
          grad(0.d0,qz(nrm,jc,ic),qz(nrm-1,jc,ic), &
               cwo,c1o,c2o,cso,ocylsl(jc,ic)) &
         +grad(0.d0,qz(nrm,jp,ic),qz(nrm-1,jp,ic), &
               cwo,c1o,c2o,cso,ocylsl(jpw,ic)))
       enddo
      enddo
!$OMP END PARALLEL DO

      return

      contains

!RO   h1 = wall to first centre, h2 = first to second centre
      subroutine WallCoefficients(h1,h2,cw,c1,c2,cs)
      real(dp), intent(in)  :: h1,h2
      real(dp), intent(out) :: cw,c1,c2,cs
      cw = -h2/(h1*(h1+h2))
      c1 = (h2-h1)/(h1*h2)
      c2 = h1/(h2*(h1+h2))
      cs = 2.d0*h1/(h2*(2.d0*h1+h2))
      end subroutine WallCoefficients

      pure real(dp) function grad(fw,f1,f2,cw,c1,c2,cs,noslip)
      real(dp), intent(in) :: fw,f1,f2,cw,c1,c2,cs
      integer, intent(in) :: noslip
      if(noslip.eq.1) then
        grad = cw*fw+c1*f1+c2*f2
      else
        grad = cs*(f2-f1)
      endif
      end function grad

      end subroutine WallGradients
