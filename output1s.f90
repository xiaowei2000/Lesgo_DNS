subroutine output1s (u,v,w,th)
!use sim_param, only: 
use param,only: ld, nx, ny, nz, lbz, coord, nsteps, path
use types,only: rprec
use io, only: jt_total

implicit none
integer :: jx,jy,jz,i,j,k
character (120) :: ffname1

real(rprec), dimension(nx+2, ny, lbz:nz), intent(in) :: u,v,w,th
real(rprec), save, dimension(:,:,:), allocatable :: w0   !w value at uvp node
!!!for calculate the average velocity
real(rprec), save, dimension(:,:,:), allocatable :: ut,vt,wt ! time accumulate of velocity
real(rprec), save, dimension(:,:,:), allocatable :: tht
!!!for calculate the re stress
real(rprec), save, dimension(:,:,:), allocatable :: uwt,uut,vvt,wwt ! time accumulate of uw, uu and ww
real(rprec), save, dimension(:,:,:), allocatable :: thwt, thut, ththt
real(rprec), save, dimension(:,:,:), allocatable :: re_uw,re_uu,re_vv,re_ww !caluated Re stress 
real(rprec), save, dimension(:,:,:), allocatable :: re_thw, re_thu, re_thth

logical, save :: arrays_allocated = .false.

! Allocate arrays
if( .not. arrays_allocated ) then
allocate( w0(nx+2,ny,nz-1) );w0 = 0.0_rprec
allocate( ut(nx,ny,nz-1) );ut = 0.0_rprec
allocate( vt(nx,ny,nz-1) );vt = 0.0_rprec
allocate( wt(nx,ny,nz-1) );wt = 0.0_rprec
allocate( tht(nx,ny,nz-1) );tht = 0.0_rprec
allocate( uwt(nx,ny,nz-1) );uwt = 0.0_rprec
allocate( uut(nx,ny,nz-1) );uut = 0.0_rprec
allocate( vvt(nx,ny,nz-1) );vvt = 0.0_rprec
allocate( wwt(nx,ny,nz-1) );wwt = 0.0_rprec
allocate( thwt(nx,ny,nz-1) );thwt = 0.0_rprec
allocate( thut(nx,ny,nz-1) );thut = 0.0_rprec
allocate( ththt(nx,ny,nz-1) );ththt = 0.0_rprec
allocate( re_uw(nx,ny,nz-1) );re_uw = 0.0_rprec
allocate( re_uu(nx,ny,nz-1) );re_uu = 0.0_rprec
allocate( re_vv(nx,ny,nz-1) );re_vv = 0.0_rprec
allocate( re_ww(nx,ny,nz-1) );re_ww = 0.0_rprec
allocate( re_thw(nx,ny,nz-1) );re_thw = 0.0_rprec
allocate( re_thu(nx,ny,nz-1) );re_thu = 0.0_rprec
allocate( re_thth(nx,ny,nz-1) );re_thth = 0.0_rprec
arrays_allocated = .true.
endif

!!!xiaowei:w value at uvp node----->
!!!-------------------------------->
!!!-------------------------------->
do k=1,nz-1
w0(:,:,k)=0.5_rprec*(w(:,:,k)+w(:,:,k+1))
enddo

!!!xiaowei:TIME AVERAGED VELOCITY-->
!!!-------------------------------->
!!!-------------------------------->
if (jt_total.eq.1) then
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   ut(i,j,k)=u(i,j,k)
   vt(i,j,k)=v(i,j,k)
   wt(i,j,k)=w0(i,j,k)
   tht(i,j,k)=th(i,j,k)
  END DO
 END DO
END DO
else
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   ut(i,j,k)=ut(i,j,k)+u(i,j,k)
   vt(i,j,k)=vt(i,j,k)+v(i,j,k)
   wt(i,j,k)=wt(i,j,k)+w0(i,j,k)
   tht(i,j,k)=tht(i,j,k)+th(i,j,k)
 END DO
 END DO
END DO
endif

if (jt_total.eq.nsteps) then
if(coord.lt.10)then
 write(ffname1,'(a,i1.1,a)')'STATS_FA.dat.c',coord
elseif(coord.ge.10 .and. coord.lt.100)then
 write(ffname1,'(a,i2.1,a)')'STATS_FA.dat.c',coord
else  
 write(ffname1,'(a,i3.1,a)')'STATS_FA.dat.c',coord
endif
OPEN(19000,file=path//ffname1,status='unknown')
 do jz=1,nz-1
  do jx=1,nx
   do jy=1,ny
    write(19000,*) ut(jx,jy,jz)/(nsteps),&
                   vt(jx,jy,jz)/(nsteps),&
                   wt(jx,jy,jz)/(nsteps),&
                   tht(jx,jy,jz)/(nsteps)
   end do
  end do
 end do
CLOSE(19000)
endif

if (jt_total.eq.nsteps) then
if(coord.lt.10)then
 write(ffname1,'(a,i1.1,a)')'SURF2.dat.c',coord
elseif(coord.ge.10 .and. coord.lt.100)then
 write(ffname1,'(a,i2.1,a)')'SURF2.dat.c',coord
else
 write(ffname1,'(a,i3.1,a)')'SURF2.dat.c',coord
endif
OPEN(19001,file=path//ffname1,status='unknown')
 do jz=1,nz-1
  do jx=1,nx
   do jy=1,ny
    write(19001,*) u(jx,jy,jz),v(jx,jy,jz),&
                   w(jx,jy,jz),th(jx,jy,jz)
   end do
  end do
 end do
CLOSE(19001)
endif

if (jt_total.eq.nsteps) then
if(coord.lt.10)then
 write(ffname1,'(a,i1.1,a)')'AA_STAT.dat.c',coord
elseif(coord.ge.10 .and. coord.lt.100)then
 write(ffname1,'(a,i2.1,a)')'AA_STAT.dat.c',coord
else
 write(ffname1,'(a,i3.1,a)')'AA_STAT.dat.c',coord
endif
OPEN(19002,file=path//ffname1,status='unknown')
do jz=1,nz-1
    write(19002,*) sum(ut(:,:,jz))/nsteps/nx/ny, &
                   sum(vt(:,:,jz))/nsteps/nx/ny, &
                   sum(wt(:,:,jz))/nsteps/nx/ny, &
                   sum(tht(:,:,jz))/nsteps/nx/ny
end do
CLOSE(19002)
endif !xiaowei_1809

!!!xiaowei:RE STRESS--------------->
!!!-------------------------------->
!!!-------------------------------->
if (jt_total.eq.1) then !xiaowei_180926
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   uwt(i,j,k)=u(i,j,k)*w0(i,j,k)
   uut(i,j,k)=u(i,j,k)*u(i,j,k)
   vvt(i,j,k)=v(i,j,k)*v(i,j,k)
   wwt(i,j,k)=w0(i,j,k)*w0(i,j,k)
   thwt(i,j,k)=th(i,j,k)*w0(i,j,k)
   thut(i,j,k)=th(i,j,k)*u(i,j,k)
 END DO
 END DO
END DO
else
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   uwt(i,j,k)=uwt(i,j,k)+u(i,j,k)*w0(i,j,k)
   uut(i,j,k)=uut(i,j,k)+u(i,j,k)*u(i,j,k)
   vvt(i,j,k)=vvt(i,j,k)+v(i,j,k)*v(i,j,k)
   wwt(i,j,k)=wwt(i,j,k)+w0(i,j,k)*w0(i,j,k)
   thwt(i,j,k)=thwt(i,j,k)+th(i,j,k)*w0(i,j,k)
   thut(i,j,k)=thut(i,j,k)+th(i,j,k)*u(i,j,k)
   ththt(i,j,k)=ththt(i,j,k)+th(i,j,k)*th(i,j,k)
   END DO
 END DO
END DO
endif  !xiaowei_180926

if (jt_total.eq.nsteps) then !xiaowei_070304
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   re_uw(i,j,k)=uwt(i,j,k)/(nsteps)-ut(i,j,k)*wt(i,j,k)/nsteps/nsteps
   re_uu(i,j,k)=uut(i,j,k)/(nsteps)-ut(i,j,k)*ut(i,j,k)/nsteps/nsteps
   re_vv(i,j,k)=vvt(i,j,k)/(nsteps)-vt(i,j,k)*vt(i,j,k)/nsteps/nsteps
   re_ww(i,j,k)=wwt(i,j,k)/(nsteps)-wt(i,j,k)*wt(i,j,k)/nsteps/nsteps
   re_thw(i,j,k)=thwt(i,j,k)/(nsteps)-tht(i,j,k)*wt(i,j,k)/nsteps/nsteps
   re_thu(i,j,k)=thut(i,j,k)/(nsteps)-tht(i,j,k)*ut(i,j,k)/nsteps/nsteps
   re_thth(i,j,k)=ththt(i,j,k)/(nsteps)-tht(i,j,k)*tht(i,j,k)/nsteps/nsteps
  END DO
 END DO
END DO
endif !xiaowei_070304

if (jt_total.eq.nsteps) then !xiawei_1809
if(coord.lt.10)then
 write(ffname1,'(a,i1.1,a)')'AA_RE1.dat.c',coord
elseif(coord.ge.10 .and. coord.lt.100)then
 write(ffname1,'(a,i2.1,a)')'AA_RE1.dat.c',coord
else
 write(ffname1,'(a,i3.1,a)')'AA_RE1.dat.c',coord
endif
OPEN(19003,file=path//ffname1,status='unknown')
 do jz=1,nz-1
write(19003,*) sum(re_uw(:,:,jz))/nx/ny ,&
 sum(re_uu(:,:,jz))/nx/ny ,&
 sum(re_vv(:,:,jz))/nx/ny ,&
 sum(re_ww(:,:,jz))/nx/ny ,&
 sum(re_thw(:,:,jz))/nx/ny,&
 sum(re_thu(:,:,jz))/nx/ny,&
 sum(re_thth(:,:,jz))/nx/ny 
end do
CLOSE(19003)
endif !xiaowei_170809

 if (jt_total.eq.nsteps+10000) then
  if(coord.lt.10)then
   write(ffname1,'(a,i1.1,a)')'SS_RE1.dat.c',coord
  elseif(coord.ge.10 .and. coord.lt.100)then
   write(ffname1,'(a,i2.1,a)')'SS_RE1.dat.c',coord
  else
   write(ffname1,'(a,i3.1,a)')'SS_RE1.dat.c',coord
  endif
  OPEN(19004,file=path//ffname1,status='unknown')
   do jz=1,nz-1
    do jx=1,nx
     do jy=1,ny
     write(19004,*) re_uw(jx,jy,jz), &
                    re_uu(jx,jy,jz), &
                    re_vv(jx,jy,jz), &
                    re_ww(jx,jy,jz), &
                    re_thw(jx,jy,jz),&
                    re_thu(jx,jy,jz),&
                    re_thth(jx,jy,jz)
     end do
    end do
   end do
  CLOSE(19004)
 endif

end subroutine output1s
