subroutine output107 (u,v,w,dudz)
use sim_param, only: mesh_uv 
use param,only: ld, nx, ny, nz, lbz, coord, nsteps, path, nu_molec, L_z
use types,only: rprec
use io, only: jt_total

implicit none
integer :: jx,jy,jz,i,j,k
character (120) :: ffname1

real(rprec), dimension(nx+2, ny, lbz:nz), intent(in) :: u,v,w,dudz
real(rprec), save, dimension(:,:,:), allocatable :: w0, dudz0   !w value at uvp node
!!!for calculate the average velocity
real(rprec), save, dimension(:,:,:), allocatable :: ut,vt,wt,dudzt ! time accumulate of velocity
!!!for calculate the re stress
real(rprec), save, dimension(:,:,:), allocatable :: uwt,uut,vvt,wwt ! time accumulate of uw, uu and ww
real(rprec), save, dimension(:,:,:), allocatable :: re_uw,re_uu,re_vv,re_ww !caluated Re stress 
!!!for calculate dispersive stress
real(rprec), save, dimension(:), allocatable :: u_mean_txy, v_mean_txy, &
                                                w_mean_txy 
real(rprec), save, dimension(:,:,:), allocatable ::  udiff, vdiff, wdiff, &
                                                     u_mean_t, v_mean_t, &
                                                     w_mean_t, dudz_mean_t
real(rprec), save, dimension(:,:,:), allocatable ::  disp_3d

logical, save :: arrays_allocated = .false.

! Allocate arrays
if( .not. arrays_allocated ) then
allocate( w0(nx,ny,nz-1) );w0 = 0.0_rprec
allocate( dudz0(nx,ny,nz-1) );dudz0 = 0.0_rprec
allocate( ut(nx,ny,nz-1) );ut = 0.0_rprec
allocate( vt(nx,ny,nz-1) );vt = 0.0_rprec
allocate( wt(nx,ny,nz-1) );wt = 0.0_rprec
allocate( dudzt(nx,ny,nz-1) );dudzt = 0.0_rprec
allocate( uwt(nx,ny,nz-1) );uwt = 0.0_rprec
allocate( uut(nx,ny,nz-1) );uut = 0.0_rprec
allocate( vvt(nx,ny,nz-1) );vvt = 0.0_rprec
allocate( wwt(nx,ny,nz-1) );wwt = 0.0_rprec
allocate( re_uw(nx,ny,nz-1) );re_uw = 0.0_rprec
allocate( re_uu(nx,ny,nz-1) );re_uu = 0.0_rprec
allocate( re_vv(nx,ny,nz-1) );re_vv = 0.0_rprec
allocate( re_ww(nx,ny,nz-1) );re_ww = 0.0_rprec
!dispersive
allocate( u_mean_t(nx,ny,nz-1) );u_mean_t = 0.0_rprec
allocate( v_mean_t(nx,ny,nz-1) );v_mean_t = 0.0_rprec
allocate( w_mean_t(nx,ny,nz-1) );w_mean_t = 0.0_rprec
allocate( dudz_mean_t(nx,ny,nz-1) );dudz_mean_t = 0.0_rprec
allocate( u_mean_txy(nz-1)); u_mean_txy = 0.0_rprec
allocate( v_mean_txy(nz-1)); v_mean_txy = 0.0_rprec
allocate( w_mean_txy(nz-1)); w_mean_txy = 0.0_rprec
allocate( udiff(nx,ny,nz-1) );udiff = 0.0_rprec
allocate( vdiff(nx,ny,nz-1) );vdiff = 0.0_rprec
allocate( wdiff(nx,ny,nz-1) );wdiff = 0.0_rprec
allocate( disp_3d(nx,ny,nz-1) );disp_3d = 0.0_rprec

arrays_allocated = .true.
endif

!!!xiaowei:w value at uvp node----->
!!!-------------------------------->
!!!-------------------------------->
do k=1,nz-1
w0(:,:,k)=0.5_rprec*(w(:,:,k)+w(:,:,k+1))
dudz0(:,:,k)=0.5_rprec*nu_molec*(dudz(:,:,k)+dudz(:,:,k+1))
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
   dudzt(i,j,k)=dudz0(i,j,k)   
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
   dudzt(i,j,k)=dudzt(i,j,k)+dudz0(i,j,k)
  END DO
 END DO
END DO
endif

if (jt_total.eq.nsteps+1) then !xiaowei_1809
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
 sum(wt(:,:,jz))/nsteps/nx/ny
end do
endif !xiaowei_1809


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
    write(19001,*) u(jx,jy,jz),v(jx,jy,jz),w(jx,jy,jz)
   end do
  end do
 end do
CLOSE(19001)
endif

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
write(19003,*) mesh_uv(jz)-(L_z-1), &
        sum(re_uw(:,:,jz))/nx/ny ,&
        sum(re_uu(:,:,jz))/nx/ny ,&
        sum(re_vv(:,:,jz))/nx/ny ,&
        sum(re_ww(:,:,jz))/nx/ny
end do
CLOSE(19003)
endif !xiaowei_170809

 if (jt_total.eq.nsteps+1) then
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
     write(19004,*) re_uw(jx,jy,jz)!, &
                    !re_uu(jx,jy,jz), &
                    !re_vv(jx,jy,jz), &
                    ! re_ww(jx,jy,jz)
     end do
    end do
   end do
  CLOSE(19004)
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
                   uwt(jx,jy,jz)/(nsteps)
   end do
  end do
 end do
CLOSE(19000)
endif


!!!!!!!!! 
!!!dispersive 20230223<---
!!!!!!!!!
    if (jt_total.eq.nsteps) then

u_mean_t = ut/(nsteps)
v_mean_t = vt/(nsteps)
w_mean_t = wt/(nsteps)
dudz_mean_t= dudzt/(nsteps)

do jz=1,nz-1
u_mean_txy(jz)=sum(u_mean_t(:,:,jz))/nx/ny
v_mean_txy(jz)=sum(v_mean_t(:,:,jz))/nx/ny
w_mean_txy(jz)=sum(w_mean_t(:,:,jz))/nx/ny
enddo

do jx=1,nx
do jy=1,ny
do jz=1,nz
        udiff(jx,jy,jz)=u_mean_t(jx,jy,jz)-u_mean_txy(jz);
        wdiff(jx,jy,jz)=w_mean_t(jx,jy,jz)-w_mean_txy(jz);
enddo
enddo
enddo

disp_3d=udiff*wdiff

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
                   sum(u_mean_t(:,:,jz))/nx/ny, &
                   sum(re_uw(:,:,jz))/nx/ny, &
                   sum(disp_3d(:,:,jz))/nx/ny, &
                   sum(dudz_mean_t(:,:,jz))/nx/ny
end do
endif

!!! final output !!!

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
                   uwt(jx,jy,jz)/(nsteps)
   end do
  end do
 end do
CLOSE(19000)
endif
!!! final output

end subroutine output107
