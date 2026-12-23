!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: CalcTorque.F90                                 !
!    CONTAINS: subroutine CalcTorque                      !
!                                                         ! 
!    PURPOSE: Calculates the torque at both inner and     !
!     outer cylinders and writes it in torquenu.out       !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
       

      subroutine CalcTorque
      use param
      use local_arrays, only: qt
      use decomp_2d, only: xstart,xend, nrank, DECOMP_2D_COMM_CART_X
      use mpih
 
      IMPLICIT none
      integer i,j
 
      real(dp) reninv, my_surface
      real(dp) anusslow, grtlow
      real(dp) anussup, grtup
      real(dp) del, deln,jlam, jlami
      real(dp) rlow, rup, omwi, omwo
 
!RO   Torque from the wall shear, -nu r^3 d(u_t/r)/dr, using the one-sided
!RO   difference between the wall and the first cell centre, evaluated with
!RO   r^3 at their midpoint. This is exact for a linear viscous sublayer and
!RO   accurate to O(dr^2) for the laminar profile. (The previous formula
!RO   differenced the wall value against the average of the first two cells and
!RO   used rc(2)^3: on stretched grids that point is not where the formula
!RO   assumed, which overestimated Nu by ~1% (ISTR=6) at any resolution.)

      reninv = 1.0d0/ren
      anusslow = 0.d0
      del  = -1.0d0/(rm(1)-rc(1))
      rlow = 0.5d0*(rc(1)+rm(1))
      anussup = 0.d0
      deln = -1.0d0/(rc(nr)-rm(nrm))
      rup  = 0.5d0*(rc(nr)+rm(nrm))

!RO   wall angular velocities (inner one including the modulation)
      omwi = (virotint+sizepert*sin(2.d0*pi*omegapert*time))*usrc(1)
      omwo = virotext*usrc(nr)

      jlam=2.0d0*rint*rint*rext*rext*(virotint/rint & 
            -virotext/rext)/(rext*rext-rint*rint)*reninv
      jlami=1.0d0/jlam

      do i=xstart(3),xend(3)
      do j = xstart(2),xend(2)
          grtlow = (qt(1,j,i)*usrm(1)-omwi)*del
          anusslow = anusslow + grtlow*icylsl(j,i)
          grtup = (omwo-qt(nrm,j,i)*usrm(nrm))*deln
          anussup = anussup + grtup*ocylsl(j,i)
       end do
      end do

      anusslow = anusslow * rlow**3 * reninv * jlami
      anussup = anussup * rup**3 * reninv * jlami
 
      call MpiSumRealScalar(anusslow)
      call MpiSumRealScalar(anussup)

      my_surface = 1.0d0/(nthm*nzm)
      anusslow = anusslow * my_surface
      anussup = anussup * my_surface

      if(ismaster) write(97,546) time, anusslow, anussup

!RO   es..e3: e14.6 dropped the "E" for exponents below -99 (e.g. 0.17-279)
 546  format(3(1x,es16.8e3))

      return
      end
