!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: InnerCylVelocity.F90                           !
!    CONTAINS: subroutine InnerCylVelocity                !
!                                                         ! 
!    PURPOSE: Update time-dependent inner cylinder        !
!       velocity save change for implicit terms           ! 
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!RO   Inner-wall modulation u_w(t) = VIROTINT + AMPL_PERT*sin(2 pi FREQ_PERT t)
!RO   for the sub-step that starts at tsub and lasts dtsub:
!RO     vinner_t  = modulation at the start of the sub-step (explicit part)
!RO     dvinner_t = its change over the sub-step (Crank-Nicolson boundary term)

      subroutine InnerCylVelocity(tsub,dtsub)
      use param
      implicit none
      real(dp), intent(in) :: tsub, dtsub

      vinner_t = sizepert*sin(2.d0*pi*omegapert*tsub)
      dvinner_t= sizepert*sin(2.d0*pi*omegapert*(tsub+dtsub)) - vinner_t

      return
      end
