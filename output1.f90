subroutine output1 (u,v,w)
!use sim_param, only: 
use param,only: nx, ny, nz, lbz, coord, nsteps, path
use types,only: rprec
use io, only: jt_total

implicit none
integer :: jx,jy,jz,i,j,k
character (120) :: ffname1

real(rprec), dimension(nx+2, ny, lbz:nz), intent(in) :: u,v,w
!!!for calculate the average velocity
real(rprec), save, dimension(:,:,:), allocatable :: ut,vt,wt ! time accumulate of velocity
!!!for calculate the re stress: approach 1
real(rprec), save, dimension(:,:,:), allocatable :: uwt,uut,vvt,wwt ! time accumulate of uw, uu and ww
real(rprec), save, dimension(:,:,:), allocatable :: re_uw,re_uu,re_vv,re_ww !caluated Re stress 
!!!for calculate the re stress: approach 2
real(rprec), save, dimension(:,:,:), allocatable :: xu0,xv0,xw0
real(rprec), save, dimension(:), allocatable :: upt1,vpt1,wpt1
real(rprec), save, dimension(:,:,:), allocatable :: up1,vp1,wp1
real(rprec), save, dimension(:,:,:), allocatable :: upwp1,upup1,vpvp1,wpwp1
real(rprec), save, dimension(:,:,:), allocatable :: up3,vp3,wp3,up2,vp2,wp2 
real(rprec), save, dimension(:), allocatable :: sk1,sk2,sk3
real(rprec), save, dimension(:), allocatable ::QQ1,QQ2,QQ3,QQ4
real(rprec), save, dimension(:), allocatable ::QN1,QN2,QN3,QN4

logical, save :: arrays_allocated = .false.

! Allocate arrays
if( .not. arrays_allocated ) then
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
!xiaowei_181216
allocate( xu0(nx,ny,nz-1));xu0 = 0.0_rprec
allocate( xv0(nx,ny,nz-1));xv0 = 0.0_rprec
allocate( xw0(nx,ny,nz-1));xw0 = 0.0_rprec
allocate( upt1(nz-1) );upt1 = 0.0_rprec
allocate( vpt1(nz-1) );vpt1 = 0.0_rprec
allocate( wpt1(nz-1) );wpt1 = 0.0_rprec
allocate( up1(nx,ny,nz-1));up1 = 0.0_rprec
allocate( vp1(nx,ny,nz-1));vp1 = 0.0_rprec
allocate( wp1(nx,ny,nz-1));wp1 = 0.0_rprec
allocate( upup1(nx,ny,nz-1)); upup1 = 0.0_rprec
allocate( vpvp1(nx,ny,nz-1)); vpvp1 = 0.0_rprec
allocate( wpwp1(nx,ny,nz-1)); wpwp1 = 0.0_rprec
allocate( upwp1(nx,ny,nz-1)); upwp1 = 0.0_rprec
!xiawei_181216
!xiaowei_190125
allocate( up3(nx,ny,nz-1)); up3 = 0.0_rprec
allocate( vp3(nx,ny,nz-1)); vp3 = 0.0_rprec
allocate( wp3(nx,ny,nz-1)); wp3 = 0.0_rprec
allocate( up2(nx,ny,nz-1)); up2 = 0.0_rprec
allocate( vp2(nx,ny,nz-1)); vp2 = 0.0_rprec
allocate( wp2(nx,ny,nz-1)); wp2 = 0.0_rprec
allocate( sk1(nz-1)); sk1 = 0.0_rprec
allocate( sk2(nz-1)); sk2 = 0.0_rprec
allocate( sk3(nz-1)); sk3 = 0.0_rprec
allocate( QQ1(nz-1)); QQ1 = 0.0_rprec
allocate( QQ2(nz-1)); QQ2 = 0.0_rprec
allocate( QQ3(nz-1)); QQ3 = 0.0_rprec
allocate( QQ4(nz-1)); QQ4 = 0.0_rprec
allocate( QN1(nz-1)); QN1 = 0.0_rprec
allocate( QN2(nz-1)); QN2 = 0.0_rprec
allocate( QN3(nz-1)); QN3 = 0.0_rprec
allocate( QN4(nz-1)); QN4 = 0.0_rprec

!xiaowei_190125

arrays_allocated = .true.
endif

!TIME AVERAGED VELOCITY
if (jt_total.eq.1) then
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   ut(i,j,k)=0_rprec
   vt(i,j,k)=0_rprec
   wt(i,j,k)=0_rprec
    END DO
 END DO
END DO
else
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   ut(i,j,k)=ut(i,j,k)+u(i,j,k)
   vt(i,j,k)=vt(i,j,k)+v(i,j,k)
   wt(i,j,k)=wt(i,j,k)+w(i,j,k)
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
                  wt(jx,jy,jz)/(nsteps)
   end do
  end do
 end do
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
   write(19001,*) u(jx,jy,jz),v(jx,jy,jz),w(jx,jy,jz)
   end do
  end do
 end do
endif

if (jt_total.eq.1) then !xiaowei_180926
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   uwt(i,j,k)=0_rprec
   uut(i,j,k)=0_rprec
   vvt(i,j,k)=0_rprec
   wwt(i,j,k)=0_rprec
 END DO
 END DO
END DO
else
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   uwt(i,j,k)=uwt(i,j,k)+u(i,j,k)*w(i,j,k)
   uut(i,j,k)=uut(i,j,k)+u(i,j,k)*u(i,j,k)
   vvt(i,j,k)=vvt(i,j,k)+v(i,j,k)*v(i,j,k)
   wwt(i,j,k)=wwt(i,j,k)+w(i,j,k)*w(i,j,k)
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

if (jt_total.eq.nsteps) then !xiaowei_1809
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
 sum(re_ww(:,:,jz))/nx/ny
end do
endif !xiaowei_170809

if (0.eq.1) then


 if (jt_total.eq.nsteps) then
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
     write(19004,*) re_uw(jx,jy,jz),&
                   re_uu(jx,jy,jz),&
                   re_vv(jx,jy,jz),&
                   re_ww(jx,jy,jz)
     end do
    end do
   end do
  endif

!!! skewness
!Re_stress !xiawei_181216
do jz=1,nz-1
 do jx=1,nx
   do jy=1,ny
    xu0(jx,jy,jz)= ut(jx,jy,jz)/(jt_total)
    xv0(jx,jy,jz)= vt(jx,jy,jz)/(jt_total)
    xw0(jx,jy,jz)= wt(jx,jy,jz)/(jt_total)
   end do
  end do
end do

DO k=1,nz-1
upt1(k)=sum(xu0(:,:,k))/nx/ny
vpt1(k)=sum(xv0(:,:,k))/nx/ny
wpt1(k)=sum(xw0(:,:,k))/nx/ny
END DO

DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
up1(i,j,k)=u(i,j,k)-upt1(k)
vp1(i,j,k)=v(i,j,k)-vpt1(k)
wp1(i,j,k)=w(i,j,k)-wpt1(k)
 END DO
 END DO
END DO

if (jt_total.eq.1) then !xiaowei_180926
 DO k=1,nz-1
  DO i=1,nx
   DO j=1,ny
    upwp1(i,j,k)=0_rprec
    upup1(i,j,k)=0_rprec
    vpvp1(i,j,k)=0_rprec
    wpwp1(i,j,k)=0_rprec
  END DO
  END DO
 END DO
 else
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   upwp1(i,j,k)=upwp1(i,j,k)+up1(i,j,k)*wp1(i,j,k)
   upup1(i,j,k)=upup1(i,j,k)+up1(i,j,k)*up1(i,j,k)
   vpvp1(i,j,k)=vpvp1(i,j,k)+vp1(i,j,k)*vp1(i,j,k)
   wpwp1(i,j,k)=wpwp1(i,j,k)+wp1(i,j,k)*wp1(i,j,k)
  END DO
 END DO
END DO
ENDIF

if (jt_total.eq.nsteps) then 
if(coord.lt.10)then
 write(ffname1,'(a,i1.1,a)')'AA_RE2.dat.c',coord
elseif(coord.ge.10 .and. coord.lt.100)then
 write(ffname1,'(a,i2.1,a)')'AA_RE2.dat.c',coord
else
 write(ffname1,'(a,i3.1,a)')'AA_RE2.dat.c',coord
endif
OPEN(19005,file=path//ffname1,status='unknown')
 do jz=1,nz-1
write(19005,*) sum(upwp1(:,:,jz))/(nsteps)/nx/ny,&
sum(upup1(:,:,jz))/(nsteps)/nx/ny,&
sum(vpvp1(:,:,jz))/(nsteps)/nx/ny,&
sum(wpwp1(:,:,jz))/(nsteps)/nx/ny
end do
endif !xiawei_181216

!xiaowei_190125
!PART 3 SKEWNESS analysis

if (jt_total.eq.1) then !xiaowei_180926
 DO k=1,nz-1
  DO i=1,nx
   DO j=1,ny
    up3(i,j,k)=0_rprec
    vp3(i,j,k)=0_rprec
    wp3(i,j,k)=0_rprec

    up2(i,j,k)=0_rprec
    vp2(i,j,k)=0_rprec
    wp2(i,j,k)=0_rprec
   END DO
  END DO
 END DO
else
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   up3(i,j,k)=up3(i,j,k)+(up1(i,j,k))**3
   vp3(i,j,k)=vp3(i,j,k)+(vp1(i,j,k))**3
   wp3(i,j,k)=wp3(i,j,k)+(wp1(i,j,k))**3

   up2(i,j,k)=up2(i,j,k)+(up1(i,j,k))**2
   vp2(i,j,k)=vp2(i,j,k)+(vp1(i,j,k))**2
   wp2(i,j,k)=wp2(i,j,k)+(wp1(i,j,k))**2
  END DO
 END DO
END DO
ENDIF

if (jt_total.eq.nsteps) then 
DO k=1,nz-1
sk1(k)=(sum(up3(:,:,k))/nsteps/nx/ny)/(sum(up2(:,:,k))/nsteps/nx/ny)**1.5
sk2(k)=(sum(vp3(:,:,k))/nsteps/nx/ny)/(sum(vp2(:,:,k))/nsteps/nx/ny)**1.5
sk3(k)=(sum(wp3(:,:,k))/nsteps/nx/ny)/(sum(wp2(:,:,k))/nsteps/nx/ny)**1.5
ENDDO

if(coord.lt.10)then
 write(ffname1,'(a,i1.1,a)')'AA_sk.dat.c',coord
elseif(coord.ge.10 .and. coord.lt.100)then
 write(ffname1,'(a,i2.1,a)')'AA_sk.dat.c',coord
else
 write(ffname1,'(a,i3.1,a)')'AA_sk.dat.c',coord
endif
OPEN(19006,file=path//ffname1,status='unknown')
 do jz=1,nz-1
write(19006,*) sk1(jz),&
sk2(jz),&
sk3(jz)
end do
endif !xiaowei_180628
!xiaowei_190125


!! QQ ANALYSIS
!PART 2 QUADRANT ANALYSYS
!if (jt_total.eq.nsteps+1) then
if (jt_total.eq.1) then
DO k=1,nz-1
QQ1(k)=0_rprec
QQ2(k)=0_rprec
QQ3(k)=0_rprec
QQ4(k)=0_rprec
QN1(k)=0_rprec
QN2(k)=0_rprec
QN3(k)=0_rprec
QN4(k)=0_rprec
END DO
else
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
if (up1(i,j,k).GT.0 .and. wp1(i,j,k).GT.0) then
   QQ1(k)=QQ1(k)+up1(i,j,k)*wp1(i,j,k)
   QN1(k)=QN1(k)+1_rprec
elseif (up1(i,j,k).LT.0 .and. wp1(i,j,k).GT.0) then
   QQ2(k)=QQ2(k)+up1(i,j,k)*wp1(i,j,k)
   QN2(k)=QN2(k)+1_rprec 
elseif (up1(i,j,k).LT.0 .and. wp1(i,j,k).LT.0) then
   QQ3(k)=QQ3(k)+up1(i,j,k)*wp1(i,j,k)
   QN3(k)=QN3(k)+1_rprec
elseif (up1(i,j,k).GT.0 .and. wp1(i,j,k).LT.0) then
   QQ4(k)=QQ4(k)+up1(i,j,k)*wp1(i,j,k)
   QN4(k)=QN4(k)+1_rprec
endif
  END DO
 END DO
END DO
endif

if (jt_total.eq.nsteps+1) then !
if(coord.lt.10)then
 write(ffname1,'(a,i1.1,a)')'AA_qq.dat.c',coord
elseif(coord.ge.10 .and. coord.lt.100)then
 write(ffname1,'(a,i2.1,a)')'AA_qq.dat.c',coord
else
 write(ffname1,'(a,i3.1,a)')'AA_qq.dat.c',coord
endif
OPEN(19007,file=path//ffname1,status='unknown')
do jz=1,nz-1
write(19007,*) QQ2(jz)/QQ4(jz),&
               QQ2(jz)/nx/ny/nsteps,&
               QQ4(jz)/nx/ny/nsteps
end do
endif !xiaowei_180628

if (jt_total.eq.nsteps+1) then !
 if(coord.lt.10)then
  write(ffname1,'(a,i1.1,a)')'AA_qqn.dat.c',coord
 elseif(coord.ge.10 .and. coord.lt.100)then
  write(ffname1,'(a,i2.1,a)')'AA_qqn.dat.c',coord
 else
  write(ffname1,'(a,i3.1,a)')'AA_qqn.dat.c',coord
 endif
 OPEN(19008,file=path//ffname1,status='unknown')
 do jz=1,nz-1
 write(19008,*) QN2(jz)/QN4(jz),&
                QN1(jz)/nx/ny/nsteps,&
                QN2(jz)/nx/ny/nsteps,&
                QN3(jz)/nx/ny/nsteps,&
                QN4(jz)/nx/ny/nsteps
 end do
 endif !xiaowei_180628
endif
end subroutine output1
