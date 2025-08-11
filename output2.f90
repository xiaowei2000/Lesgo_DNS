subroutine output2 (u,v,w,&
                    dudy,dudz,&
                    dvdx,dvdz,&
                    dwdx,dwdy)
!use sim_param
use param,only: nx, ny, nz, lbz, coord, nsteps, path, dt, total_time
use types, only: rprec
use fft
use io, only: jt_total

implicit none
integer :: jx,jy,jz, i, j, k
character (120) :: ffname1

real(rprec), dimension(nx+2, ny, lbz:nz), intent(in) :: u,v,w
real(rprec), dimension(nx+2, ny, lbz:nz), intent(in) :: dudy,dudz, dvdx,dvdz, dwdx, dwdy

!xw_spectrum
real(rprec), save,  dimension(:,:,:), allocatable :: u_w, v_w, w_w
real(rprec),save, dimension(:,:,:), allocatable :: vortx, vorty, vortz, vortz_w
real(rprec),save, dimension(:,:,:), allocatable :: vortx_t, vorty_t, vortz_t

!x-direction
complex(rprec),save, dimension(:), allocatable  ::  u_fx, v_fx, w_fx, &
                                               vortx_fx, vorty_fx, vortz_fx
complex(rprec),save, dimension(:,:,:), allocatable :: s_x_ut, s_x_vt, s_x_wt, &
                                                 s_x_oxt, s_x_oyt, s_x_ozt
real(rprec), save,dimension(:,:,:), allocatable :: s_x_uu, s_x_ww, s_x_uw,&
                                              s_x_ox2, s_x_oy2, s_x_oz2
!y-direction
complex(rprec),save, dimension(:), allocatable  ::  u_fy, v_fy, w_fy,&
                                               vortx_fy, vorty_fy, vortz_fy
complex(rprec),save, dimension(:,:,:),allocatable :: s_y_ut, s_y_vt, s_y_wt,&
                                                s_y_oxt, s_y_oyt, s_y_ozt
real(rprec), save, dimension(:,:,:), allocatable :: s_y_uu, s_y_ww, s_y_uw,&
                                              s_y_ox2, s_y_oy2, s_y_oz2
!xw_spectrum

logical, save :: arrays_allocated = .false.

! Allocate arrays
if( .not. arrays_allocated ) then
!xw_spectrum
!xiaowei_190211
allocate(u_w(nx+2,ny,lbz:nz)); u_w = 0.0_rprec
allocate(v_w(nx+2,ny,lbz:nz)); v_w = 0.0_rprec
allocate(w_w(nx+2,ny,lbz:nz)); w_w = 0.0_rprec
allocate(vortx(nx+2,ny,lbz:nz)); vortx = 0.0_rprec
allocate(vorty(nx+2,ny,lbz:nz)); vorty = 0.0_rprec
allocate(vortz(nx+2,ny,lbz:nz)); vortz = 0.0_rprec
allocate(vortz_w(nx+2,ny,lbz:nz)); vortz_w = 0.0_rprec
allocate(vortx_t(nx+2,ny,lbz:nz)); vortx_t = 0.0_rprec
allocate(vorty_t(nx+2,ny,lbz:nz)); vorty_t = 0.0_rprec
allocate(vortz_t(nx+2,ny,lbz:nz)); vortz_t = 0.0_rprec

allocate(u_fx(nx/2+1)); u_fx = 0d0
allocate(v_fx(nx/2+1)); v_fx = 0d0
allocate(w_fx(nx/2+1)); w_fx = 0d0
allocate(vortx_fx(nx/2+1)); vortx_fx = 0d0
allocate(vorty_fx(nx/2+1)); vorty_fx = 0d0
allocate(vortz_fx(nx/2+1)); vortz_fx = 0d0

allocate(s_x_ut(nx/2+1,ny,lbz:nz)); s_x_ut = 0d0
allocate(s_x_vt(nx/2+1,ny,lbz:nz)); s_x_vt = 0d0
allocate(s_x_wt(nx/2+1,ny,lbz:nz)); s_x_wt = 0d0

allocate(s_x_uu(nx/2+1,ny,lbz:nz)); s_x_uu = 0.0_rprec
allocate(s_x_ww(nx/2+1,ny,lbz:nz)); s_x_ww = 0.0_rprec
allocate(s_x_uw(nx/2+1,ny,lbz:nz)); s_x_uw = 0.0_rprec

allocate(s_x_oxt(nx/2+1,ny,lbz:nz)); s_x_oxt = 0d0
allocate(s_x_oyt(nx/2+1,ny,lbz:nz)); s_x_oyt = 0d0
allocate(s_x_ozt(nx/2+1,ny,lbz:nz)); s_x_ozt = 0d0

allocate(s_x_ox2(nx/2+1,ny,lbz:nz)); s_x_ox2 = 0.0_rprec
allocate(s_x_oy2(nx/2+1,ny,lbz:nz)); s_x_oy2 = 0.0_rprec
allocate(s_x_oz2(nx/2+1,ny,lbz:nz)); s_x_oz2 = 0.0_rprec

allocate(u_fy(ny/2+1)); u_fy = 0d0
allocate(v_fy(ny/2+1)); v_fy = 0d0
allocate(w_fy(ny/2+1)); w_fy = 0d0
allocate(vortx_fy(ny/2+1)); vortx_fy = 0d0
allocate(vorty_fy(ny/2+1)); vorty_fy = 0d0
allocate(vortz_fy(ny/2+1)); vortz_fy = 0d0

allocate(s_y_ut(nx,ny/2+1,lbz:nz)); s_y_ut = 0d0
allocate(s_y_vt(nx,ny/2+1,lbz:nz)); s_y_vt = 0d0
allocate(s_y_wt(nx,ny/2+1,lbz:nz)); s_y_wt = 0d0

allocate(s_y_uu(nx,ny/2+1,lbz:nz)); s_y_uu = 0.0_rprec
allocate(s_y_ww(nx,ny/2+1,lbz:nz)); s_y_ww = 0.0_rprec
allocate(s_y_uw(nx,ny/2+1,lbz:nz)); s_y_uw = 0.0_rprec

allocate(s_y_oxt(nx,ny/2+1,lbz:nz)); s_y_oxt = 0d0
allocate(s_y_oyt(nx,ny/2+1,lbz:nz)); s_y_oyt = 0d0
allocate(s_y_ozt(nx,ny/2+1,lbz:nz)); s_y_ozt = 0d0

allocate(s_y_ox2(nx,ny/2+1,lbz:nz)); s_y_ox2 = 0.0_rprec
allocate(s_y_oy2(nx,ny/2+1,lbz:nz)); s_y_oy2 = 0.0_rprec
allocate(s_y_oz2(nx,ny/2+1,lbz:nz)); s_y_oz2 = 0.0_rprec
!xw_spectrum
!xiaowei_190211
arrays_allocated = .true.
endif

!xiaowei_190211
!compute vorticity
vortx(:,:,:)=dwdy(:,:,:)-dvdz(:,:,:) !w-node
vorty(:,:,:)=dudz(:,:,:)-dwdx(:,:,:) !w-node
vortz(:,:,:)=dvdx(:,:,:)-dudy(:,:,:) !uvp-node

do jy = 1, ny
do jz = 1, nz
    ! Take 1d transform, x --> kx
    call dfftw_execute_dft_r2c( forw_x, u(:,jy,jz),     u_fx )
    call dfftw_execute_dft_r2c( forw_x, v(:,jy,jz),     v_fx )
    call dfftw_execute_dft_r2c( forw_x, w(:,jy,jz),     w_fx )
    call dfftw_execute_dft_r2c( forw_x, vortx(:,jy,jz), vortx_fx )
    call dfftw_execute_dft_r2c( forw_x, vorty(:,jy,jz), vorty_fx )
    call dfftw_execute_dft_r2c( forw_x, vortz(:,jy,jz), vortz_fx )
  
 ! Multiply together and time-average
    do jx = 1, nx/2 + 1
   !time_averaged spectral velocity
    s_x_ut(jx,jy,jz)=s_x_ut(jx,jy,jz)+u_fx(jx)*dt
    s_x_vt(jx,jy,jz)=s_x_vt(jx,jy,jz)+v_fx(jx)*dt
    s_x_wt(jx,jy,jz)=s_x_wt(jx,jy,jz)+w_fx(jx)*dt    
   !time_averaged spectral velocity*velocity  
    s_x_uu(jx,jy,jz)=s_x_uu(jx,jy,jz)+real(u_fx(jx)*conjg(u_fx(jx)))*dt
    s_x_ww(jx,jy,jz)=s_x_ww(jx,jy,jz)+real(w_fx(jx)*conjg(w_fx(jx)))*dt
    s_x_uw(jx,jy,jz)=s_x_uw(jx,jy,jz)+real(u_fx(jx)*conjg(w_fx(jx)))*dt
   !time_averaged spectral vorticity
    s_x_oxt(jx,jy,jz)=s_x_oxt(jx,jy,jz)+vortx_fx(jx)*dt
    s_x_oyt(jx,jy,jz)=s_x_oyt(jx,jy,jz)+vorty_fx(jx)*dt
    s_x_ozt(jx,jy,jz)=s_x_ozt(jx,jy,jz)+vortz_fx(jx)*dt
   !time_averaged spectral vorticity*vorticity
    s_x_ox2(jx,jy,jz)=s_x_ox2(jx,jy,jz)+real(vortx_fx(jx)*conjg(vortx_fx(jx)))*dt 
    s_x_oy2(jx,jy,jz)=s_x_oy2(jx,jy,jz)+real(vorty_fx(jx)*conjg(vorty_fx(jx)))*dt
    s_x_oz2(jx,jy,jz)=s_x_oz2(jx,jy,jz)+real(vortz_fx(jx)*conjg(vortz_fx(jx)))*dt
enddo
enddo
enddo

if (jt_total.eq.nsteps) then
s_x_ut(:,:,:)=s_x_ut(:,:,:)/total_time
s_x_vt(:,:,:)=s_x_vt(:,:,:)/total_time
s_x_wt(:,:,:)=s_x_wt(:,:,:)/total_time
s_x_uu(:,:,:)=s_x_uu(:,:,:)/total_time
s_x_ww(:,:,:)=s_x_ww(:,:,:)/total_time
s_x_uw(:,:,:)=s_x_uw(:,:,:)/total_time
s_x_oxt(:,:,:)=s_x_oxt(:,:,:)/total_time
s_x_oyt(:,:,:)=s_x_oyt(:,:,:)/total_time
s_x_ozt(:,:,:)=s_x_ozt(:,:,:)/total_time
s_x_ox2(:,:,:)=s_x_ox2(:,:,:)/total_time
s_x_oy2(:,:,:)=s_x_oy2(:,:,:)/total_time
s_x_oz2(:,:,:)=s_x_oz2(:,:,:)/total_time
endif

!output
if (jt_total.eq.nsteps) then
if(coord.lt.10)then
 write(ffname1,'(a,i1.1,a)')'SPEC_fx_1.dat.c',coord
elseif(coord.ge.10 .and. coord.lt.100)then
 write(ffname1,'(a,i2.1,a)')'SPEC_fx_1.dat.c',coord
else
 write(ffname1,'(a,i3.1,a)')'SPEC_fx_1.dat.c',coord
endif
OPEN(90120031,file=path//ffname1,status='unknown')
 do jz=1,nz-1
 do jx=1,nx/2+1
   do jy=1,ny
 write(90120031,*) s_x_uu(jx,jy,jz)-real(s_x_ut(jx,jy,jz)*conjg(s_x_ut(jx,jy,jz))), &
                   s_x_ww(jx,jy,jz)-real(s_x_wt(jx,jy,jz)*conjg(s_x_wt(jx,jy,jz))), &
                   s_x_uw(jx,jy,jz)-real(s_x_ut(jx,jy,jz)*conjg(s_x_wt(jx,jy,jz)))
    end do
  end do
 end do
endif

 if (jt_total.eq.nsteps) then
 if(coord.lt.10)then
  write(ffname1,'(a,i1.1,a)')'SPEC_fx_2.dat.c',coord
 elseif(coord.ge.10 .and. coord.lt.100)then
  write(ffname1,'(a,i2.1,a)')'SPEC_fx_2.dat.c',coord
 else
  write(ffname1,'(a,i3.1,a)')'SPEC_fx_2.dat.c',coord
 endif
 OPEN(90120032,file=path//ffname1,status='unknown')
  do jz=1,nz-1
  do jx=1,nx/2+1
    do jy=1,ny
  write(90120032,*) s_x_ox2(jx,jy,jz)-real(s_x_oxt(jx,jy,jz)*conjg(s_x_oxt(jx,jy,jz))) , &
                    s_x_oy2(jx,jy,jz)-real(s_x_oyt(jx,jy,jz)*conjg(s_x_oyt(jx,jy,jz))) , &
                    s_x_oz2(jx,jy,jz)-real(s_x_ozt(jx,jy,jz)*conjg(s_x_ozt(jx,jy,jz))) , &
                    s_x_ox2(jx,jy,jz)-real(s_x_oxt(jx,jy,jz)*conjg(s_x_oxt(jx,jy,jz)))   &
                   +s_x_oy2(jx,jy,jz)-real(s_x_oyt(jx,jy,jz)*conjg(s_x_oyt(jx,jy,jz)))   &
                   +s_x_oz2(jx,jy,jz)-real(s_x_ozt(jx,jy,jz)*conjg(s_x_ozt(jx,jy,jz)))
     end do
   end do
  end do
 endif

!xiaowei_190211
!spectrum y start
do jx = 1, nx
do jz = 1, nz
    ! Take 1d transform, y --> ky
    call dfftw_execute_dft_r2c( forw_y, u(jx,:,jz),     u_fy )
    call dfftw_execute_dft_r2c( forw_y, v(jx,:,jz),     v_fy )
    call dfftw_execute_dft_r2c( forw_y, w(jx,:,jz),     w_fy )
    call dfftw_execute_dft_r2c( forw_y, vortx(jx,:,jz), vortx_fy )
    call dfftw_execute_dft_r2c( forw_y, vorty(jx,:,jz), vorty_fy )
    call dfftw_execute_dft_r2c( forw_y, vortz(jx,:,jz), vortz_fy )
  ! Multiply together and time-average
    do jy = 1, ny/2 + 1
   !time_averaged spectral velocity
    s_y_ut(jx,jy,jz)=s_y_ut(jx,jy,jz)+u_fy(jy)*dt
    s_y_vt(jx,jy,jz)=s_y_vt(jx,jy,jz)+v_fy(jy)*dt
    s_y_wt(jx,jy,jz)=s_y_wt(jx,jy,jz)+w_fy(jy)*dt 
   !time_averaged spectral velocity*velocity  
    s_y_uu(jx,jy,jz)=s_y_uu(jx,jy,jz)+real(u_fy(jy)*conjg(u_fy(jy)))*dt
    s_y_ww(jx,jy,jz)=s_y_ww(jx,jy,jz)+real(w_fy(jy)*conjg(w_fy(jy)))*dt
    s_y_uw(jx,jy,jz)=s_y_uw(jx,jy,jz)+real(u_fy(jy)*conjg(w_fy(jy)))*dt
   !time_averaged spectral vorticity
    s_y_oxt(jx,jy,jz)=s_y_oxt(jx,jy,jz)+vortx_fy(jy)*dt
    s_y_oyt(jx,jy,jz)=s_y_oyt(jx,jy,jz)+vorty_fy(jy)*dt
    s_y_ozt(jx,jy,jz)=s_y_ozt(jx,jy,jz)+vortz_fy(jy)*dt
   !time_averaged spectral vorticity*vorticity
    s_y_ox2(jx,jy,jz)=s_y_ox2(jx,jy,jz)+real(vortx_fy(jy)*conjg(vortx_fy(jy)))*dt
    s_y_oy2(jx,jy,jz)=s_y_oy2(jx,jy,jz)+real(vorty_fy(jy)*conjg(vorty_fy(jy)))*dt
    s_y_oz2(jx,jy,jz)=s_y_oz2(jx,jy,jz)+real(vortz_fy(jy)*conjg(vortz_fy(jy)))*dt
enddo
enddo
enddo

if (jt_total.eq.nsteps) then
s_y_ut(:,:,:)=s_y_ut(:,:,:)/total_time
s_y_vt(:,:,:)=s_y_vt(:,:,:)/total_time
s_y_wt(:,:,:)=s_y_wt(:,:,:)/total_time
s_y_uu(:,:,:)=s_y_uu(:,:,:)/total_time
s_y_ww(:,:,:)=s_y_ww(:,:,:)/total_time
s_y_uw(:,:,:)=s_y_uw(:,:,:)/total_time
s_y_oxt(:,:,:)=s_y_oxt(:,:,:)/total_time
s_y_oyt(:,:,:)=s_y_oyt(:,:,:)/total_time
s_y_ozt(:,:,:)=s_y_ozt(:,:,:)/total_time
s_y_ox2(:,:,:)=s_y_ox2(:,:,:)/total_time
s_y_oy2(:,:,:)=s_y_oy2(:,:,:)/total_time
s_y_oz2(:,:,:)=s_y_oz2(:,:,:)/total_time
endif

!output
if (jt_total.eq.nsteps) then
if(coord.lt.10)then
 write(ffname1,'(a,i1.1,a)')'SPEC_fy_1.dat.c',coord
elseif(coord.ge.10 .and. coord.lt.100)then
 write(ffname1,'(a,i2.1,a)')'SPEC_fy_1.dat.c',coord
else
 write(ffname1,'(a,i3.1,a)')'SPEC_fy_1.dat.c',coord
endif
OPEN(90120033,file=path//ffname1,status='unknown')
 do jz=1,nz-1
 do jx=1,nx
   do jy=1,ny/2+1
 write(90120033,*) s_y_uu(jx,jy,jz)-real(s_y_ut(jx,jy,jz)*conjg(s_y_ut(jx,jy,jz))),&
                   s_y_ww(jx,jy,jz)-real(s_y_wt(jx,jy,jz)*conjg(s_y_wt(jx,jy,jz))),&
                   s_y_uw(jx,jy,jz)-real(s_y_ut(jx,jy,jz)*conjg(s_y_wt(jx,jy,jz)))

     end do
  end do
 end do
endif

 if (jt_total.eq.nsteps) then
 if(coord.lt.10)then
  write(ffname1,'(a,i1.1,a)')'SPEC_fy_2.dat.c',coord
 elseif(coord.ge.10 .and. coord.lt.100)then
  write(ffname1,'(a,i2.1,a)')'SPEC_fy_2.dat.c',coord
 else
  write(ffname1,'(a,i3.1,a)')'SPEC_fy_2.dat.c',coord
 endif
 OPEN(90120034,file=path//ffname1,status='unknown')
  do jz=1,nz-1
  do jx=1,nx
    do jy=1,ny/2+1
  write(90120034,*) s_y_ox2(jx,jy,jz)-real(s_y_oxt(jx,jy,jz)*conjg(s_y_oxt(jx,jy,jz))), &
                    s_y_oy2(jx,jy,jz)-real(s_y_oyt(jx,jy,jz)*conjg(s_y_oyt(jx,jy,jz))), &
                    s_y_oz2(jx,jy,jz)-real(s_y_ozt(jx,jy,jz)*conjg(s_y_ozt(jx,jy,jz))), &
                    s_y_ox2(jx,jy,jz)-real(s_y_oxt(jx,jy,jz)*conjg(s_y_oxt(jx,jy,jz)))  &
                   +s_y_oy2(jx,jy,jz)-real(s_y_oyt(jx,jy,jz)*conjg(s_y_oyt(jx,jy,jz)))  &
                   +s_y_oz2(jx,jy,jz)-real(s_y_ozt(jx,jy,jz)*conjg(s_y_ozt(jx,jy,jz)))
    end do
   end do
  end do
 endif
!spectrum y end


!TIME AVERAGED Vorticity
if (jt_total.eq.1) then
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   vortx_t(i,j,k)=vortx(i,j,k)
   vorty_t(i,j,k)=vorty(i,j,k)
   vortz_t(i,j,k)=vortz(i,j,k)
    END DO
 END DO
END DO
else
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   vortx_t(i,j,k)=vortx_t(i,j,k)+vortx(i,j,k)
   vorty_t(i,j,k)=vorty_t(i,j,k)+vorty(i,j,k)
   vortz_t(i,j,k)=vortz_t(i,j,k)+vortz(i,j,k)
  END DO
 END DO
END DO
endif

if (jt_total.eq.nsteps) then
if(coord.lt.10)then
 write(ffname1,'(a,i1.1,a)')'SS_VORTICITY.dat.c',coord
elseif(coord.ge.10 .and. coord.lt.100)then
 write(ffname1,'(a,i2.1,a)')'SS_VORTICITY.dat.c',coord
else  
 write(ffname1,'(a,i3.1,a)')'SS_VORTICITY.dat.c',coord
endif
OPEN(90121,file=path//ffname1,status='unknown')
 do jz=1,nz-1
  do jx=1,nx
   do jy=1,ny
    write(90121,*) vortx_t(jx,jy,jz)/(nsteps),&
                  vorty_t(jx,jy,jz)/(nsteps),&
                  vortz_t(jx,jy,jz)/(nsteps)
   end do
  end do
 end do
endif


end subroutine output2
