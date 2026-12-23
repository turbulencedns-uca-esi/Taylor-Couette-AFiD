!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: CalcDissipation.F90                            !
!    CONTAINS: subroutine CalcDissipation                 !
!                                                         ! 
!    PURPOSE: Calculates the instantaneous kinetic        !
!     energy dissipation and writes it in dissipnu.out    !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


      subroutine CalcDissipation
      use mpih
      use param
      use local_arrays,only: qt,qr,qz
      use decomp_2d, only: xstart,xend,nrank
      use stat_arrays

      implicit none
      integer :: i,j,k
      integer :: im,ip,jm,jp,kmm,kpp,kp
      real(dp) :: e11,e12,e13,e22,e23,e33,domdr,duzdr
      real(dp) :: urip,urim,urjp,urjm,uzip,uzim
      real(dp) :: nute,volt, lamdissip
      real(dp) :: dissipte,my_dissipte
      real(dp), dimension(xstart(2):xend(2),xstart(3):xend(3)) :: &
               domi,domo,duzi,duzo

      
      my_dissipte = 0.0d0

!
!                      1          
!      dissipation:  ---- 2 S_ij S_ij ,  e_ii = S_ii, e_ij = 2 S_ij (i/=j)
!                     Re          
!
!RO   All strain components are evaluated at the cell centre (tm,zm,rm):
!RO   the diagonal ones with compact differences, so that e11+e22+e33 is
!RO   exactly the discrete divergence used by the pressure solver, the
!RO   off-diagonal ones with central differences of quantities first
!RO   interpolated to the centre. In the first/last cell the radial
!RO   derivatives use the wall value (WallGradients, CalcVorticity.F90).
!RO   The loop runs over j outermost so that disste(k,j) needs no locking.

      call WallGradients(domi,domo,duzi,duzo)

!$OMP  PARALLEL DO &
!$OMP& DEFAULT(none) &
!$OMP& SHARED(xstart,xend,qt,qr,qz) &
!$OMP& SHARED(usrc,udx2mm,udx2m) &
!$OMP& SHARED(nthm,nrm,ren,pi,pvol) &
!$OMP& SHARED(kpv,kmv,rm,dxz) &
!$OMP& SHARED(disste,usrm,dxt) &
!$OMP& SHARED(domi,domo,duzi,duzo) &
!$OMP& PRIVATE(i,j,k,im,ip,jm,jp,kp,kpp,kmm) &
!$OMP& PRIVATE(dissipte,urip,urim,urjp,urjm,uzip,uzim) &
!$OMP& PRIVATE(e11,e12,e13,e22,e23,e33,domdr,duzdr) &
!$OMP& REDUCTION(+:my_dissipte)
      do j=xstart(2),xend(2)
       jm=j-1
       jp=j+1
       do i=xstart(3),xend(3)
        im= i-1
        ip= i+1
        do k=1,nrm
         kp=k+1
         kpp=kpv(k)
         kmm=kmv(k)

!        e11 = (1/r) d u_t/d t + u_r/r
          e11=(qt(k,j,ip)-qt(k,j,i))*dxt*usrm(k) &
           + (qr(k,j,i)+qr(kp,j,i))*0.5d0*usrm(k)**2

!        e22 = d u_r/d r
          e22=(qr(kp,j,i)*usrc(kp)-qr(k,j,i)*usrc(k))*udx2m(k)

!        e33 = d u_z/d z
          e33=(qz(k,jp,i)-qz(k,j,i))*dxz

!        e12 = r d(u_t/r)/d r + (1/r) d u_r/d t
          urip=(qr(k,j,ip)*usrc(k)+qr(kp,j,ip)*usrc(kp))*0.5d0
          urim=(qr(k,j,im)*usrc(k)+qr(kp,j,im)*usrc(kp))*0.5d0
          domdr=((qt(kpp,j,i)+qt(kpp,j,ip))*usrm(kpp) &
                -(qt(kmm,j,i)+qt(kmm,j,ip))*usrm(kmm))*0.5d0*udx2mm(k)
          if(k.eq.1)   domdr=domi(j,i)
          if(k.eq.nrm) domdr=domo(j,i)
          e12=domdr*rm(k) &
             + (urip-urim)*0.5d0*dxt*usrm(k)

!        e13 = d u_t/d z + (1/r) d u_z/d t
          uzip=(qz(k,j,ip)+qz(k,jp,ip))*0.5d0
          uzim=(qz(k,j,im)+qz(k,jp,im))*0.5d0
          e13=((qt(k,jp,i)+qt(k,jp,ip))-(qt(k,jm,i)+qt(k,jm,ip))) &
                     *0.25d0*dxz &
             + (uzip-uzim)*0.5d0*dxt*usrm(k)

!        e23 = d u_z/d r + d u_r/d z
          urjp=(qr(k,jp,i)*usrc(k)+qr(kp,jp,i)*usrc(kp))*0.5d0
          urjm=(qr(k,jm,i)*usrc(k)+qr(kp,jm,i)*usrc(kp))*0.5d0
          duzdr=((qz(kpp,j,i)+qz(kpp,jp,i))-(qz(kmm,j,i)+qz(kmm,jp,i))) &
                     *0.5d0*udx2mm(k)
          if(k.eq.1)   duzdr=duzi(j,i)
          if(k.eq.nrm) duzdr=duzo(j,i)
          e23=duzdr &
             + (urjp-urjm)*0.5d0*dxz

          dissipte = 2.0d0*(e11**2+e22**2+e33**2)+  &
                     e12**2+e13**2+e23**2

          my_dissipte = my_dissipte+dissipte*pvol(k)*pi

          disste(k,j) =  disste(k,j) + dissipte / ren / real(nthm,dp) 

       end do
       end do
       end do
!$OMP  END PARALLEL DO

      call MpiSumRealScalar(my_dissipte)

      volt = pi*(rext**2-rint**2)
      lamdissip =  4.0d0*rext**2*rint**2/((rext+rint)**2)* & 
               (((virotint/rint-virotext/rext)/ & 
                 (rext-rint))**2)

      nute = my_dissipte / (real(nthm,dp)*real(nzm,dp)*volt*lamdissip)

      if(ismaster) write(92,*) time,nute

      return   
      end
