subroutine output110 (u,v,w)
use sim_param, only: mesh_uv, jt_total_pre, total_time_pre
use param,only: ld, nx, ny, nz, lbz, coord, nsteps, path, nu_molec, L_z, &
                write_endian, read_endian, jt_total, total_time, dt, &
                cumulative_time
use types,only: rprec
use string_util, only : string_concat

implicit none
integer :: jx,jy,jz,i,j,k
character (120) :: ffname1, fname

real(rprec), dimension(nx+2, ny, lbz:nz), intent(in) :: u,v,w
real(rprec), save, dimension(:,:,:), allocatable :: w0   !w value at uvp node
!!!for calculate the average velocity
real(rprec), save, dimension(:,:,:), allocatable :: ut,vt,wt ! time accumulate of velocity
!!!for calculate the re stress
real(rprec), save, dimension(:,:,:), allocatable :: uwt,uut,vvt,wwt ! time accumulate of uw, uu and ww 
                                                    
real(rprec), save, dimension(:,:,:), allocatable :: re_uw,re_uu,re_vv,re_ww !caluated Re stress 
!!!for calculate dispersive stress
real(rprec), save, dimension(:), allocatable :: ut_xy, vt_xy, wt_xy 
real(rprec), save, dimension(:,:,:), allocatable ::  udiff, vdiff, wdiff, disp_3d

!time average xiaowei
real(rprec), save, dimension(:,:,:), allocatable :: ut_pre,  vt_pre, wt_pre, &
                                                    uwt_pre

logical, save :: arrays_allocated = .false.
integer :: jt_total_this
real(rprec), save :: total_time_this, c1, c2

! Allocate arrays
if( .not. arrays_allocated ) then
allocate( w0(nx,ny,nz-1) );w0 = 0.0_rprec
allocate( ut(nx,ny,nz-1) );ut = 0.0_rprec
allocate( vt(nx,ny,nz-1) );vt = 0.0_rprec
allocate( wt(nx,ny,nz-1) );wt = 0.0_rprec
allocate( uwt(nx,ny,nz-1) );uwt = 0.0_rprec
allocate( uut(nx,ny,nz-1) );uut = 0.0_rprec
allocate( vvt(nx,ny,nz-1) );vvt = 0.0_rprec
allocate( wwt(nx,ny,nz-1) );wwt = 0.0_rprec
allocate( re_uw(nx,ny,nz-1) );re_uw = 0.0_rprec
allocate( re_uu(nx,ny,nz-1) );re_uu = 0.0_rprec
allocate( re_vv(nx,ny,nz-1) );re_vv = 0.0_rprec
allocate( re_ww(nx,ny,nz-1) );re_ww = 0.0_rprec
!dispersive    
allocate( ut_xy(nz-1)); ut_xy = 0.0_rprec
allocate( vt_xy(nz-1)); vt_xy = 0.0_rprec
allocate( wt_xy(nz-1)); wt_xy = 0.0_rprec
allocate( udiff(nx,ny,nz-1) );udiff = 0.0_rprec
allocate( vdiff(nx,ny,nz-1) );vdiff = 0.0_rprec
allocate( wdiff(nx,ny,nz-1) );wdiff = 0.0_rprec
allocate( disp_3d(nx,ny,nz-1) );disp_3d = 0.0_rprec

!time average xiaowei
allocate ( ut_pre(nx, ny, 1:nz-1) ); ut_pre = 0.0_rprec
allocate ( vt_pre(nx, ny, 1:nz-1) ); vt_pre = 0.0_rprec
allocate ( wt_pre(nx, ny, 1:nz-1) ); wt_pre = 0.0_rprec
allocate ( uwt_pre(nx, ny, 1:nz-1) ); uwt_pre = 0.0_rprec

arrays_allocated = .true.
endif

!!!set time for this round
jt_total_this=jt_total-jt_total_pre
if (jt_total.eq.nsteps) total_time_this=total_time-total_time_pre

!!!xiaowei:w value at uvp node----->
!!!-------------------------------->
!!!-------------------------------->
do k=1,nz-1
w0(:,:,k)=0.5_rprec*(w(:,:,k)+w(:,:,k+1))
enddo

!!!xiaowei:TIME AVERAGED VELOCITY-->
!!!-------------------------------->
!!!-------------------------------->
if (jt_total_this.eq.1) then
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   ut(i,j,k)=u(i,j,k)*dt
   vt(i,j,k)=v(i,j,k)*dt
   wt(i,j,k)=w0(i,j,k)*dt
END DO
 END DO
END DO
else
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   ut(i,j,k)=ut(i,j,k)+u(i,j,k)*dt
   vt(i,j,k)=vt(i,j,k)+v(i,j,k)*dt
   wt(i,j,k)=wt(i,j,k)+w0(i,j,k)*dt
  END DO
 END DO
END DO
endif

if (jt_total.eq.nsteps) then
        ut=ut/total_time_this
        vt=vt/total_time_this
        wt=wt/total_time_this
endif

!!!xiaowei:RE STRESS--------------->
!!!-------------------------------->
!!!-------------------------------->
if (jt_total_this.eq.1) then !xiaowei_180926
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   uwt(i,j,k)=u(i,j,k)*w0(i,j,k)*dt
   uut(i,j,k)=u(i,j,k)*u(i,j,k)*dt
   vvt(i,j,k)=v(i,j,k)*v(i,j,k)*dt
   wwt(i,j,k)=w0(i,j,k)*w0(i,j,k)*dt
 END DO
 END DO
END DO
else
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   uwt(i,j,k)=uwt(i,j,k)+u(i,j,k)*w0(i,j,k)*dt
   uut(i,j,k)=uut(i,j,k)+u(i,j,k)*u(i,j,k)*dt
   vvt(i,j,k)=vvt(i,j,k)+v(i,j,k)*v(i,j,k)*dt
   wwt(i,j,k)=wwt(i,j,k)+w0(i,j,k)*w0(i,j,k)*dt
   END DO
 END DO
END DO
endif  !xiaowei_180926

if (jt_total.eq.nsteps) then
        uwt=uwt/total_time_this
        uut=uut/total_time_this
        vvt=vvt/total_time_this
        wwt=wwt/total_time_this
endif


if (jt_total_this.eq.1) then
if (cumulative_time) then

if(coord.lt.10)then
 write(ffname1,'(a,i1.1,a)')'STATS_FA.dat.c',coord
elseif(coord.ge.10 .and. coord.lt.100)then
 write(ffname1,'(a,i2.1,a)')'STATS_FA.dat.c',coord
else  
 write(ffname1,'(a,i3.1,a)')'STATS_FA.dat.c',coord
 endif

OPEN(18000,file=path//ffname1,status='unknown')
 do jz=1,nz-1
  do jx=1,nx
   do jy=1,ny
    read(18000,*) ut_pre(jx,jy,jz),&
                  vt_pre(jx,jy,jz),&
                  wt_pre(jx,jy,jz),&
                  uwt_pre(jx,jy,jz)
   end do
  end do
 end do

CLOSE(18000)

endif
endif

if (jt_total.eq.nsteps) then
!!!average in total time
        c1=total_time_pre/total_time
        c2=1.0_rprec-c1
        ut=ut_pre*c1+ut*c2
        vt=vt_pre*c1+vt*c2
        wt=wt_pre*c1+wt*c2
        uwt=uwt_pre*c1+uwt*c2
!!!only for test
if (coord == 10) write(*,*) 'time average c1 c2',  c1, c2


if (coord == 20) write(*,*) uwt(16,16,:)

!!!output
!!calculations
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   re_uw(i,j,k)=uwt(i,j,k)-ut(i,j,k)*wt(i,j,k)
  END DO
 END DO
END DO

!!!!!!!!!
!!!dispersive 20230223<---
!!!!!!!!!
DO jz=1,nz-1
ut_xy(jz)=sum(ut(:,:,jz))/nx/ny
vt_xy(jz)=sum(vt(:,:,jz))/nx/ny
wt_xy(jz)=sum(wt(:,:,jz))/nx/ny
enddo

do jx=1,nx
do jy=1,ny
do jz=1,nz
        udiff(jx,jy,jz)=ut(jx,jy,jz)-ut_xy(jz);
        wdiff(jx,jy,jz)=wt(jx,jy,jz)-wt_xy(jz);
enddo
enddo
enddo

disp_3d=udiff*wdiff
!!! calculation complete
endif

if (jt_total.eq.nsteps) then
if(coord.lt.10)then
 write(ffname1,'(a,i1.1,a)')'AA_STAT_new.dat.c',coord
elseif(coord.ge.10 .and. coord.lt.100)then
 write(ffname1,'(a,i2.1,a)')'AA_STAT_new.dat.c',coord
else
 write(ffname1,'(a,i3.1,a)')'AA_STAT_new.dat.c',coord
endif
OPEN(19012,file=path//ffname1,status='unknown')
do jz=1,nz-1
    write(19012,*) mesh_uv(jz), &
                   sum(ut(:,:,jz))/nx/ny, &
                   sum(re_uw(:,:,jz))/nx/ny, &
                   sum(disp_3d(:,:,jz))/nx/ny, &
                   sum(wt(:,:,jz))/nx/ny, &
                   sum(uwt(:,:,jz))/nx/ny
end do
CLOSE(19012)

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
    write(19000,*) ut(jx,jy,jz),&
                   vt(jx,jy,jz),&
                   wt(jx,jy,jz),&
                   uwt(jx,jy,jz)
   end do
  end do
 end do
CLOSE(19000)

endif
!!! final output for time average!!!

end subroutine output110
