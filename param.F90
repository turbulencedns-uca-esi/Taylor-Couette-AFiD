!===========================================================
! Working precision. Everything is double precision, whatever the
! default kind of the compiler: declare real(dp), complex(dp), write
! constants as 1.d0 and convert integers with real(i,dp).
!***********************************************************
      module precision_mod
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none
        integer, parameter :: dp = real64
      end module precision_mod

!===========================================================
! Declaration of global variables
!***********************************************************      
      module param
        use precision_mod, only: dp
        implicit none
!==========================================================			
!       read from the input file (input.nml or bou.in)
        character(len=16) :: inputfile
!==========================================================
        integer   :: nth, nz, nr
        integer   :: nsst, nread, ntst, ireset
        real(dp) :: tout,tmax
        real(dp) :: alx3,str
        integer   :: istr
        real(dp) :: rint,rext
        real(dp) :: dt,resid,limitCFL
        integer   :: starea
        real(dp) :: tsta, dtmax,cfllim 
        integer   :: nson,idtv
        integer   :: nsect
        integer   :: minstrt, minstrz, multmin
        integer   :: nslabr, dpthcut, dpstave, dpfullf
        real(dp) :: virotext,virotint,lamb
        real(dp) :: ren, romeg, dtmin,limitVel
        real(dp) :: dtfirst   ! time step of the first two steps
        real(dp) :: tframe2d,tframe3d,walltimemax
        real(dp) :: omegapert, sizepert
!       Rotating-frame (Re_s, R_Omega) formulation
        integer   :: irotframe = 0
        real(dp) :: res_in, romega_in
!=================================================
!       end of input file
!=================================================
        real(dp) :: time
!******* Grid parameters**************************
        real(dp) :: dxz,dxr,dxt
        real(dp) :: dxzq,dxrq,dxtq
!        
        real(dp), allocatable, dimension(:) :: tc,tm
        real(dp), allocatable, dimension(:) :: zc,zm
        real(dp), allocatable, dimension(:) :: rc,rm,g2rc,g2rm
        real(dp), allocatable, dimension(:) :: g2rmm,g2rcc
        real(dp), allocatable, dimension(:) :: pvol
!====================================================
!******* QUANTITIES FOR DERIVATIVES******************
        real(dp), allocatable, dimension(:) :: usrm, usrc
        real(dp), allocatable, dimension(:) :: udx1vis1, udx1vis2
        real(dp), allocatable, dimension(:) :: udx1qm, udx1qc
        real(dp), allocatable, dimension(:) :: udx2c, udx2m
        real(dp), allocatable, dimension(:) :: udx2cc, udx2mm
        real(dp), allocatable, dimension(:) :: rudx2c, udx2rm
!==========================================================
!******* Grid indices**************************************
        integer, allocatable, dimension(:) :: kmc,kpc,kmv,kpv,kup,kum
!===========================================================
!******* Metric coefficients *******************************
        real(dp), allocatable, dimension(:) :: ap1j,am1j,ac1j
        real(dp), allocatable, dimension(:) :: ap2j,am2j,ac2j
        real(dp), allocatable, dimension(:) :: ap2je,am2je,ac2je
        real(dp), allocatable, dimension(:) :: ap3j,am3j,ac3j
        real(dp), allocatable, dimension(:) :: apph,amph,acph
        real(dp), dimension(2) :: ap1j_fs,ac1j_fs,am1j_fs
        real(dp), dimension(2) :: ap3j_fs,ac3j_fs,am3j_fs
        integer, allocatable, dimension(:,:)  :: icylsl, ocylsl
        real(dp) :: vinner_t,dvinner_t
!============================================================
!******* Variables for FFTW and Poisson solver****************
        real(dp), allocatable, dimension(:) :: ak1,ap
        real(dp), allocatable, dimension(:) :: ak3,ao
        
!===========================================================
!******* Other variables ***********************************
        integer  :: nthm, nzm, nrm
        real(dp) :: pi
        real(dp) :: al,ga,ro,aldto
        real(dp) :: beta
        real(dp) :: qqmax,qqtot
        real(dp) :: re
        integer :: ntime,infig
        integer, parameter:: ndv=3
        real(dp), dimension(1:ndv) :: vmax
        real(dp), dimension(1:3) :: gam,rom,alm
        logical :: ismaster = .false.
        logical :: dumpslabr=.false.
        logical :: dumpslabt=.false.
        logical :: dumpstave=.false.
        logical :: dumpfullf=.false.
        logical :: readflow=.false.
        logical :: readstats=.false.
        logical :: resetlogstime=.false.
        logical :: variabletstep=.true.

      end module param
      
!************* End of param module******************************
!===============================================================
!******* 2D arrays, dynamically allocated by each process*******

      module local_arrays
      use param
        implicit none
        real(dp), allocatable, dimension(:,:,:) :: qt,qr,qz
        real(dp), allocatable, dimension(:,:,:) :: pr,rhs
        real(dp), allocatable, dimension(:,:,:) :: ru1,ru2,ru3
        real(dp), allocatable, dimension(:,:,:) :: dph,qcap,dq
        real(dp), allocatable, dimension(:,:,:) :: vortt,vortr,vortz
      end module local_arrays

!===============================================================

      module stat_arrays
      use precision_mod, only: dp
       implicit none
       real(dp), allocatable, dimension(:,:) :: vt_me,vt_rms 
       real(dp), allocatable, dimension(:,:) :: vr_me,vr_rms 
       real(dp), allocatable, dimension(:,:) :: vz_me,vz_rms 
       real(dp), allocatable, dimension(:,:) :: wt_me,wt_rms 
       real(dp), allocatable, dimension(:,:) :: wr_me,wr_rms 
       real(dp), allocatable, dimension(:,:) :: wz_me,wz_rms 
       real(dp), allocatable, dimension(:,:) :: pr_me,pr_rms
       real(dp), allocatable, dimension(:,:) :: vtvr_me,vtvz_me,vrvz_me
       real(dp), allocatable, dimension(:,:) :: disste
       integer :: nstatsamples
      end module stat_arrays
!=====================================================       
      module stat3_param
      use precision_mod, only: dp
        implicit none
        integer :: kslab(1:9)
        real(dp) :: rslab(1:9)
      end module stat3_param

!===========================================================
! Input parameters under the names the user sees, and the namelist
! groups of input.nml. Those that are used under the same name in the
! code are the variables of module param; ReadInputFile copies the rest.
!***********************************************************
      module input_nml
        use precision_mod, only: dp
        use param, only: rint,rext,lamb,dtmin,dtmax,idtv,cfllim,ntst, &
          tmax,tout,resid,nsst,irotframe,minstrt,minstrz,multmin, &
          nread,ireset,tsta,tframe2d,tframe3d
        implicit none
        integer  :: nth,nr,nz                  ! cells
        integer  :: istr_r,staread,out_thcut,out_stwave,out_3dfield
        real(dp) :: height,str_r,dt,cflmax,walltimemax,vmax
        real(dp) :: inv_nu,rotp,re_s,r_omega
        real(dp) :: v_inner,v_outer,ampl_pert,freq_pert
        real(dp) :: r_cuts(9)

        namelist /grid/ nth,nr,nz,rint,rext,height,lamb,istr_r,str_r
        namelist /timestep/ dt,ntst,tmax,walltimemax,tout,idtv,dtmin, &
          dtmax,cflmax,cfllim,resid,vmax,nsst
        namelist /physics/ inv_nu,rotp,irotframe,re_s,r_omega
        namelist /walls/ v_inner,v_outer,ampl_pert,freq_pert, &
          minstrt,minstrz,multmin
        namelist /run/ nread,ireset
        namelist /output/ tsta,staread,r_cuts,out_thcut,out_stwave, &
          tframe2d,out_3dfield,tframe3d
      end module input_nml

!=====================================================       
      module mpih
        implicit none
        include 'mpif.h'
        integer :: ierr
        integer, parameter :: master=0
        integer :: MDP = MPI_DOUBLE_PRECISION
        integer, parameter :: lvlhalo=1
      end module mpih

      
      module mpi_param
        implicit none
        integer :: istart,iend,jstart,jend, kstart,kend
        integer :: jstartp,jendp
        integer :: dj,dk,mydata,mydatam
        integer :: djp
        integer, allocatable, dimension(:) :: offsetj,offsetk
        integer, allocatable, dimension(:) :: offsetjp
        integer, allocatable, dimension(:) :: countj,countk
        integer, allocatable, dimension(:) :: countjp
        integer, allocatable, dimension(:) :: countf
        integer(8), allocatable, dimension(:) :: offsetf 
      end module mpi_param
!====================================================
      module fftw_params
!        use param, only: m2m,m2mh,m1m
        use iso_c_binding

        type, bind(C) :: fftw_iodim
           integer(C_INT) n, is, os
        end type fftw_iodim

        interface
          type(C_PTR) function fftw_plan_guru_dft(rank,dims, &
           howmany_rank,howmany_dims,in,out,sign,flags)  &
           bind(C, name='fftw_plan_guru_dft')
           import
           integer(C_INT), value :: rank
           type(fftw_iodim), dimension(*), intent(in) :: dims
           integer(C_INT), value :: howmany_rank
           type(fftw_iodim), dimension(*), intent(in) :: howmany_dims
           complex(C_DOUBLE_COMPLEX), dimension(*), intent(out) :: in
           complex(C_DOUBLE_COMPLEX), dimension(*), intent(out) :: out
           integer(C_INT), value :: sign
           integer(C_INT), value :: flags
         end function fftw_plan_guru_dft

           type(C_PTR) function fftw_plan_guru_dft_r2c(rank,dims, &
             howmany_rank,howmany_dims,in,out,flags)  &
             bind(C, name='fftw_plan_guru_dft_r2c')
             import
             integer(C_INT), value :: rank
             type(fftw_iodim), dimension(*), intent(in) :: dims
             integer(C_INT), value :: howmany_rank
             type(fftw_iodim), dimension(*), intent(in) :: howmany_dims
             real(C_DOUBLE), dimension(*), intent(out) :: in
             complex(C_DOUBLE_COMPLEX), dimension(*), intent(out) :: out
             integer(C_INT), value :: flags
           end function fftw_plan_guru_dft_r2c
           
           type(C_PTR) function fftw_plan_guru_dft_c2r(rank,dims, &
             howmany_rank,howmany_dims,in,out,flags)  &
             bind(C, name='fftw_plan_guru_dft_c2r')
             import
             integer(C_INT), value :: rank
             type(fftw_iodim), dimension(*), intent(in) :: dims
             integer(C_INT), value :: howmany_rank
             type(fftw_iodim), dimension(*), intent(in) :: howmany_dims
             complex(C_DOUBLE_COMPLEX), dimension(*), intent(out) :: in
             real(C_DOUBLE), dimension(*), intent(out) :: out
             integer(C_INT), value :: flags
           end function fftw_plan_guru_dft_c2r


       end interface

        integer FFTW_PATIENT, FFTW_FORWARD, FFTW_BACKWARD
        parameter (FFTW_PATIENT=32)   
        parameter (FFTW_FORWARD=-1)   
        parameter (FFTW_BACKWARD=1)   
        type(C_PTR) :: fwd_guruplan_y,bwd_guruplan_y 
        type(C_PTR) :: fwd_guruplan_z,bwd_guruplan_z
        logical :: planned=.false.

      end module fftw_params
