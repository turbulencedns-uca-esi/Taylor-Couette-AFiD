!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: SolveImpEqnUpdate_QT.F90                       !
!    CONTAINS: subroutine SolveImpEqnUpdate_QT            !
!                                                         !
!    PURPOSE: Inverts the implicit equation for velocity  !
!     in the azimuthal direction, and updates it to       !
!     time t+dt                                           !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolveImpEqnUpdate_QT
      use param
      use local_arrays, only : rhs, qt
      use decomp_2d, only: xstart,xend
      implicit none
      real(dp), dimension(nrm) :: amkl,apkl,ackl,fkl
      integer :: jc,kc,info,ipkv(nrm),ic
      real(dp) :: betadx,ackl_b
      real(dp) :: amkT(nrm-1),ackT(nrm),apkT(nrm-1),appk(nr-3)
      real(dp) :: wsl, acw, apw, amw, rs1, rsn

      betadx=beta*al

!RO   Solves (1 - al*beta*A) dq = rhs with the same radial operator A
!RO   (ImplicitAndUpdateQT) used for the explicit part. Each row is divided
!RO   by its diagonal; the first and last rows depend on the local wall
!RO   condition (no-slip/free-slip), so their matrix row and their rhs must be
!RO   scaled by the same factor.

!$OMP  PARALLEL DO &
!$OMP& DEFAULT(none) &
!$OMP& SHARED(xstart,xend,nrm,rhs) &
!$OMP& SHARED(ac1j,am1j,ap1j) &
!$OMP& SHARED(qt,betadx) &
!$OMP& SHARED(icylsl,ocylsl,dvinner_t) &
!$OMP& SHARED(ac1j_fs,am1j_fs,ap1j_fs) &
!$OMP& PRIVATE(ic,jc,kc,ackl_b,fkl,info) &
!$OMP& PRIVATE(apkl,amkl,ackl) &
!$OMP& PRIVATE(amkT,ackT,apkT,appk,ipkv) &
!$OMP& PRIVATE(wsl,acw,apw,amw,rs1,rsn)
      do ic=xstart(3),xend(3)
        do jc=xstart(2),xend(2)

!RO       Inner cylinder row (wsl=1 no-slip, 0 free-slip)
          wsl = real(icylsl(jc,ic),dp)
          acw = ac1j(1)*wsl + ac1j_fs(1)*(1.0d0-wsl)
          apw = ap1j(1)*wsl + ap1j_fs(1)*(1.0d0-wsl)
          amw = am1j(1)*wsl
          rs1 = 1.0d0/(1.0d0-acw*betadx)
          ackl(1)=1.0d0
          apkl(1)=-apw*betadx*rs1
          amkl(1)=0.0d0

          do kc=2,nrm-1
            ackl_b=1.0d0/(1.0d0-ac1j(kc)*betadx)
            amkl(kc)=-am1j(kc)*betadx*ackl_b
            ackl(kc)=1.0d0
            apkl(kc)=-ap1j(kc)*betadx*ackl_b
          enddo

!RO       Outer cylinder row
          wsl = real(ocylsl(jc,ic),dp)
          acw = ac1j(nrm)*wsl + ac1j_fs(2)*(1.0d0-wsl)
          amw = am1j(nrm)*wsl + am1j_fs(2)*(1.0d0-wsl)
          rsn = 1.0d0/(1.0d0-acw*betadx)
          amkl(nrm)=-amw*betadx*rsn
          ackl(nrm)=1.0d0
          apkl(nrm)=0.0d0

          amkT=amkl(2:nrm)
          apkT=apkl(1:(nrm-1))
          ackT=ackl(1:nrm)

          call dgttrf(nrm,amkT,ackT,apkT,appk,ipkv,info)

!RO       Change of the inner-wall velocity over this sub-step (Crank-Nicolson
!RO       boundary term), only where the wall is no-slip
          amw = am1j(1)*real(icylsl(jc,ic),dp)
          fkl(1)=(rhs(1,jc,ic)+betadx*amw*dvinner_t)*rs1

          do kc=2,nrm-1
            ackl_b=1.0d0/(1.d0-ac1j(kc)*betadx)
            fkl(kc)=rhs(kc,jc,ic)*ackl_b
          end do
          fkl(nrm)=rhs(nrm,jc,ic)*rsn

          call dgttrs('N',nrm,1,amkT,ackT,apkT,appk,ipkv,fkl,nrm,info)

          do kc=1,nrm
            qt(kc,jc,ic)=qt(kc,jc,ic) + fkl(kc)
          end do
        end do
      end do
!$OMP END PARALLEL DO

      return
      end
