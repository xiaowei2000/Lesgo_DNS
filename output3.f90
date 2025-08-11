subroutine output3 (fx,fy,fz,txz)
use sim_param, only: mesh_w
use param,only: nx, ny, nz, lbz, coord, nsteps, path
use types,only: rprec
use io, only: jt_total

implicit none
integer :: jx,jy,jz,i,j,k
character (120) :: ffname1

real(rprec), dimension(nx, ny, nz-1), intent(in) :: fx,fy,fz
real(rprec), dimension(nx+2, ny, lbz:nz), intent(in) :: txz

real(rprec), save, dimension(:,:,:), allocatable :: fxt,fyt,fzt ! time accumulate of velocity
real(rprec), save, dimension(:,:,:), allocatable :: txzt
logical, save :: arrays_allocated = .false.

! Allocate arrays
if( .not. arrays_allocated ) then
allocate( fxt(nx,ny,nz-1) )
allocate( fyt(nx,ny,nz-1) )
allocate( fzt(nx,ny,nz-1) )
allocate( txzt(nx,ny,nz-1) )
arrays_allocated = .true.
endif

!TIME AVERAGED VELOCITY
if (jt_total.eq.1) then
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   fxt(i,j,k)= 0_rprec
   fyt(i,j,k)= 0_rprec
   fyt(i,j,k)= 0_rprec
   txzt(i,j,k)= 0_rprec    
END DO
 END DO
END DO
else
DO k=1,nz-1
 DO i=1,nx
  DO j=1,ny
   fxt(i,j,k)=fxt(i,j,k)+fx(i,j,k)*(mesh_w(k+1)-mesh_w(k))
   fyt(i,j,k)=fyt(i,j,k)+fy(i,j,k)*(mesh_w(k+1)-mesh_w(k))
   fzt(i,j,k)=fzt(i,j,k)+fz(i,j,k)*(mesh_w(k+1)-mesh_w(k))
   txzt(i,j,k)=txzt(i,j,k)+txz(i,j,k)
   END DO
 END DO
END DO
endif

if (jt_total.eq.nsteps+10) then
if(coord.lt.10)then
 write(ffname1,'(a,i1.1,a)')'SS_force.dat.c',coord
elseif(coord.ge.10 .and. coord.lt.100)then
 write(ffname1,'(a,i2.1,a)')'SS_force.dat.c',coord
else  
 write(ffname1,'(a,i3.1,a)')'SS_force.dat.c',coord
endif
OPEN(30001,file=path//ffname1,status='unknown')
 do jz=1,nz-1
  do jx=1,nx
   do jy=1,ny
    write(30001,*) fxt(jx,jy,jz)/(nsteps),&
                   fyt(jx,jy,jz)/(nsteps),&
                   fzt(jx,jy,jz)/(nsteps)
   end do
  end do
 end do
endif

if (jt_total.eq.nsteps) then !xiaowei_1809
if(coord.lt.10)then
 write(ffname1,'(a,i1.1,a)')'AA_force.dat.c',coord
elseif(coord.ge.10 .and. coord.lt.100)then
 write(ffname1,'(a,i2.1,a)')'AA_force.dat.c',coord
else
 write(ffname1,'(a,i3.1,a)')'AA_force.dat.c',coord
endif
OPEN(30002,file=path//ffname1,status='unknown')
do jz=1,nz-1
    write(30002,*) sum(fxt(:,:,jz))/nsteps/nx/ny, &
 sum(fyt(:,:,jz))/nsteps/nx/ny, &
 sum(fzt(:,:,jz))/nsteps/nx/ny, &
sum(txzt(:,:,jz))/nsteps/nx/ny
end do
endif !xiaowei_1809

end subroutine output3
