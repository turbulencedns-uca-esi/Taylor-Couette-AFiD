!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: SolveImpEqnUpdate_QZ.F90                       !
!    CONTAINS: subroutine SolveImpEqnUpdate_QZ            !
!                                                         !
!    PURPOSE: Inverts the implicit equation for velocity  !
!     in the axial direction, and updates it to           !
!     time t+dt                                           !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      subroutine SolveImpEqnUpdate_QZ
      use param
      use local_arrays, only : rhs,qz
      use decomp_2d, only: xstart,xend
      implicit none
      real(dp), dimension(nr) :: amkl,apkl,ackl,fkl
      integer :: jc,kc,info,ipkv(nrm),ic
      real(dp) :: betadx,ackl_b
      real(dp) :: amkT(nrm-1),ackT(nrm),apkT(nrm-1),appk(nr-3)
      real(dp) :: wsl, acw, apw, amw, rs1, rsn

      betadx=beta*al

!RO   As in SolveImpEqnUpdate_QT: the wall rows depend on the local wall
!RO   condition and their matrix row and rhs are scaled by the same factor.

!$OMP  PARALLEL DO &
!$OMP& DEFAULT(none) &
!$OMP& SHARED(xstart,xend,nrm,rhs,ap3j,am3j) &
!$OMP& SHARED(ac3j) &
!$OMP& SHARED(qz,betadx,icylsl,ocylsl) &
!$OMP& SHARED(ac3j_fs,am3j_fs,ap3j_fs) &
!$OMP& PRIVATE(ic,jc,kc,ackl_b,fkl,info,ackl) &
!$OMP& PRIVATE(apkl,amkl) &
!$OMP& PRIVATE(amkT,ackT,apkT,appk,ipkv) &
!$OMP& PRIVATE(wsl,acw,apw,amw,rs1,rsn)
      do ic=xstart(3),xend(3)
        do jc=xstart(2),xend(2)

!RO       Inner cylinder row (wsl=1 no-slip, 0 free-slip)
          wsl = real(icylsl(jc,ic),dp)
          acw = ac3j(1)*wsl + ac3j_fs(1)*(1.0d0-wsl)
          apw = ap3j(1)*wsl + ap3j_fs(1)*(1.0d0-wsl)
          rs1 = 1.0d0/(1.0d0-acw*betadx)
          ackl(1)=1.0d0
          apkl(1)=-apw*betadx*rs1
          amkl(1)=0.0d0

          do kc=2,nrm-1
            ackl_b=1.0d0/(1.0d0-ac3j(kc)*betadx)
            amkl(kc)=-am3j(kc)*betadx*ackl_b
            ackl(kc)=1.0d0
            apkl(kc)=-ap3j(kc)*betadx*ackl_b
          enddo

!RO       Outer cylinder row
          wsl = real(ocylsl(jc,ic),dp)
          acw = ac3j(nrm)*wsl + ac3j_fs(2)*(1.0d0-wsl)
          amw = am3j(nrm)*wsl + am3j_fs(2)*(1.0d0-wsl)
          rsn = 1.0d0/(1.0d0-acw*betadx)
          amkl(nrm)=-amw*betadx*rsn
          ackl(nrm)=1.0d0
          apkl(nrm)=0.0d0

          amkT=amkl(2:nrm)
          apkT=apkl(1:(nrm-1))
          ackT=ackl(1:nrm)

          call dgttrf(nrm,amkT,ackT,apkT,appk,ipkv,info)

          fkl(1)=rhs(1,jc,ic)*rs1
          do kc=2,nrm-1
            ackl_b=1.0d0/(1.d0-ac3j(kc)*betadx)
            fkl(kc)=rhs(kc,jc,ic)*ackl_b
          end do
          fkl(nrm)=rhs(nrm,jc,ic)*rsn

          call dgttrs('N',nrm,1,amkT,ackT,apkT,appk,ipkv,fkl,nrm,info)

          do kc=1,nrm
            qz(kc,jc,ic)=qz(kc,jc,ic) + fkl(kc)
          end do
        end do
      end do
!$OMP END PARALLEL DO

      return
      end
