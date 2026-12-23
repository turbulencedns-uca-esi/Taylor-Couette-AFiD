!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: interp.F90                                     !
!    CONTAINS: subroutine InterpContinua, ReadOldBlock,   !
!              gridnew                                    !
!                                                         !
!    PURPOSE: Trilinear interpolation of continuation     !
!     files to a new grid.                                !
!                                                         !
!    Staggering (same as the solver):                     !
!      qt: theta faces tc,   z centres zm, r centres rm   !
!      qr: theta centres tm, z centres zm, r faces rc     !
!      qz: theta centres tm, z faces zc,   r centres rm   !
!    theta and z are uniform and periodic: each rank      !
!    reads exactly the old planes it needs (with wrap-    !
!    around), so there is no halo extrapolation and the   !
!    result does not depend on the domain decomposition.  !
!    Any resolution ratio works.                          !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine InterpContinua(intvar,ntho,nzo,nro,istro,stro)
      use param
      use mpih
      use local_arrays, only: qt,qr,qz
      use decomp_2d, only: xstart,xend
      implicit none
      integer, intent(in) :: intvar,ntho,nzo,nro,istro
      real(dp), intent(in) :: stro

      integer :: nthom,nzom,nv,i,j,k,l,m,kk,llo,lhi,mlo,mhi
      real(dp) :: offt,offz,dto,dzo,dtn,dzn,thmax,s,wt,wz,wr
      real(dp) :: rcold(nro),rmold(nro),rold(nro)
      real(dp) :: rcnew(nr),rmnew(nr),rnew(nr)
      integer :: lt(xstart(3):xend(3)), lz(xstart(2):xend(2)), kr(nr)
      real(dp) :: at(xstart(3):xend(3)), az(xstart(2):xend(2)), ar(nr)
      real(dp), allocatable :: arrold(:,:,:), arrnew(:,:,:)
      character*70 :: filnam

      nthom = ntho-1
      nzom  = nzo-1
      thmax = 2.d0*pi/lamb
      dto = thmax/real(nthom,dp)
      dtn = thmax/real(nthm,dp)
      dzo = alx3/real(nzom,dp)
      dzn = alx3/real(nzm,dp)

      select case (intvar)
        case (1)
          offt = 0.d0
          offz = 0.5d0
          filnam = trim('continua_qt.h5')
        case (2)
          offt = 0.5d0
          offz = 0.5d0
          filnam = trim('continua_qr.h5')
        case (3)
          offt = 0.5d0
          offz = 0.d0
          filnam = trim('continua_qz.h5')
      end select

!     Radial grids: old one with the old stretching, new one as in CreateGrid
      call gridnew(nro,rint,rext,istro,stro,rcold,rmold)
      call gridnew(nr,rint,rext,istr,str,rcnew,rmnew)
      if (intvar.eq.2) then
        rold = rcold
        rnew = rcnew
        nv = nro          ! qr: rc(1)..rc(nr), walls included
      else
        rold = rmold
        rnew = rmnew
        nv = nro-1        ! qt,qz: rm(1)..rm(nrm), nr is unused padding
      end if

!     Radial bracket kr(k) <= r < kr(k)+1, linear extrapolation beyond ends
      do k=1,nr
        kk = 1
        do while (kk.lt.nv-1 .and. rold(kk+1).le.rnew(k))
          kk = kk+1
        end do
        kr(k) = kk
        ar(k) = (rnew(k)-rold(kk))/(rold(kk+1)-rold(kk))
      end do

!     Periodic uniform directions: position x = (i-1+off)*dnew
!     -> continuous old index s = x/dold - off (0-based), unwrapped
      do i=xstart(3),xend(3)
        s = (real(i-1,dp)+offt)*dtn/dto - offt
        lt(i) = floor(s) + 1
        at(i) = s - real(floor(s),dp)
      end do
      do j=xstart(2),xend(2)
        s = (real(j-1,dp)+offz)*dzn/dzo - offz
        lz(j) = floor(s) + 1
        az(j) = s - real(floor(s),dp)
      end do
      llo = minval(lt)
      lhi = maxval(lt)+1
      mlo = minval(lz)
      mhi = maxval(lz)+1

      allocate(arrold(1:nro,mlo:mhi,llo:lhi))
      call ReadOldBlock(filnam,nro,nzom,nthom,llo,lhi,mlo,mhi,arrold)

      allocate(arrnew(1:nr,xstart(2):xend(2),xstart(3):xend(3)))
      do i=xstart(3),xend(3)
        l  = lt(i)
        wt = at(i)
        do j=xstart(2),xend(2)
          m  = lz(j)
          wz = az(j)
          do k=1,nr
            kk = kr(k)
            wr = ar(k)
            arrnew(k,j,i) = (1.d0-wt)*( &
               (1.d0-wz)*((1.d0-wr)*arrold(kk,m,l)+wr*arrold(kk+1,m,l)) &
              +      wz *((1.d0-wr)*arrold(kk,m+1,l)+wr*arrold(kk+1,m+1,l))) &
              +      wt *( &
               (1.d0-wz)*((1.d0-wr)*arrold(kk,m,l+1)+wr*arrold(kk+1,m,l+1)) &
              +      wz *((1.d0-wr)*arrold(kk,m+1,l+1)+wr*arrold(kk+1,m+1,l+1)))
          end do
        end do
      end do

      select case (intvar)
        case (1)
          qt(1:nr,xstart(2):xend(2),xstart(3):xend(3)) = arrnew
        case (2)
          qr(1:nr,xstart(2):xend(2),xstart(3):xend(3)) = arrnew
          qr(1,:,:)  = 0.d0
          qr(nr,:,:) = 0.d0
        case (3)
          qz(1:nr,xstart(2):xend(2),xstart(3):xend(3)) = arrnew
      end select

      deallocate(arrold,arrnew)

      return
      end subroutine InterpContinua

!==================================================

!     Read old planes l=llo..lhi (theta) and m=mlo..mhi (z), unwrapped indices,
!     mapped periodically onto the file (dims nro x nzom x nthom).
!     Independent (non-collective) reads: ranks may need different numbers.

      subroutine ReadOldBlock(filnam,nro,nzom,nthom,llo,lhi,mlo,mhi,arr)
      use precision_mod, only: dp
      use hdf5
      use mpih
      implicit none
      character*70, intent(in) :: filnam
      integer, intent(in) :: nro,nzom,nthom,llo,lhi,mlo,mhi
      real(dp), intent(out) :: arr(1:nro,mlo:mhi,llo:lhi)

      integer(HID_T) :: file_id,dset,fspace,mspace,plist
      integer(HSIZE_T) :: cnt(3)
      integer(HSIZE_T) :: off(3)
      integer :: hdf_error,l,m,g,gz,n
      real(dp), allocatable :: buf(:,:,:)

      call h5pcreate_f(H5P_FILE_ACCESS_F,plist,hdf_error)
      call h5pset_fapl_mpio_f(plist,MPI_COMM_WORLD,MPI_INFO_NULL, &
           hdf_error)
      call h5fopen_f(filnam,H5F_ACC_RDONLY_F,file_id,hdf_error, &
           access_prp=plist)
      call h5pclose_f(plist,hdf_error)
      call h5dopen_f(file_id,'var',dset,hdf_error)
      call h5dget_space_f(dset,fspace,hdf_error)

      do l=llo,lhi
        g = modulo(l-1,nthom)+1
        m = mlo
        do while (m.le.mhi)
          gz = modulo(m-1,nzom)+1
          n  = min(mhi-m+1, nzom-gz+1)
          cnt = (/ int(nro,HSIZE_T), int(n,HSIZE_T), int(1,HSIZE_T) /)
          off = (/ int(0,HSIZE_T), int(gz-1,HSIZE_T), int(g-1,HSIZE_T) /)
          call h5sselect_hyperslab_f(fspace,H5S_SELECT_SET_F,off,cnt, &
               hdf_error)
          call h5screate_simple_f(3,cnt,mspace,hdf_error)
          allocate(buf(nro,n,1))
          call h5dread_f(dset,H5T_NATIVE_DOUBLE,buf,cnt,hdf_error, &
               file_space_id=fspace,mem_space_id=mspace)
          arr(1:nro,m:m+n-1,l) = buf(:,:,1)
          deallocate(buf)
          call h5sclose_f(mspace,hdf_error)
          m = m+n
        end do
      end do

      call h5sclose_f(fspace,hdf_error)
      call h5dclose_f(dset,hdf_error)
      call h5fclose_f(file_id,hdf_error)

      return
      end subroutine ReadOldBlock

!==================================================

!     Radial grid, identical to CreateGrid for istr = 0, 4, 6.
!     rm(n) is a ghost point outside the outer wall.

      subroutine gridnew(n,rint,rext,istr,str,rc,rm)
      use precision_mod, only: dp
      use mpih
      implicit none
      integer,intent(in) :: n,istr
      real(dp),intent(in) :: rint,rext,str
      real(dp),dimension(1:n),intent(out) :: rc,rm
      real(dp),allocatable :: etaz(:),etazm(:)
      real(dp) :: x3,delet,pi,tstr,z2dp
      integer :: i,nrmo,nclip

      pi=2.0d0*asin(1.0d0)

      if (istr.eq.0) then
        do i=1,n
          x3=real(i-1,dp)/real(n-1,dp)
          rc(i)=(rext-rint)*x3+rint
        enddo
      else if (istr.eq.4) then
        tstr=tanh(str)
        rc(1)=rint
        do i=2,n
          z2dp=real(2*i-n-1,dp)/real(n-1,dp)
          rc(i)=(1+tanh(str*z2dp)/tstr)*0.5d0*(rext-rint)+rint
        end do
      else if (istr.eq.6) then
        nclip = int(str)
        nrmo = n+nclip+nclip
        allocate(etazm(nrmo),etaz(n))
        do i=1,nrmo
          etazm(i)=+cos(pi*(real(i,dp)-0.5d0)/real(nrmo,dp))
        end do
        do i=1,n
          etaz(i)=etazm(i+nclip)
        end do
        delet = etaz(1)-etaz(n)
        do i=1,n
          etaz(i)=etaz(i)/(0.5d0*delet)
        end do
        rc(1) = rint
        do i=2,n-1
          rc(i) = (rext-rint)*(1.d0-etaz(i))*0.5d0+rint
        end do
        rc(n) = rext
        deallocate(etazm,etaz)
      else
        write(6,*) 'gridnew: unsupported istr = ',istr
        call MPI_ABORT(MPI_COMM_WORLD,1,i)
      endif

      do i=1,n-1
        rm(i)=(rc(i)+rc(i+1))*0.5d0
      enddo
      rm(n) = 2*rc(n)-rm(n-1)

      return
      end subroutine gridnew
