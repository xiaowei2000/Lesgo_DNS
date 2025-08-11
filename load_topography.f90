subroutine load_topography ()
use sim_param
use param
use types

implicit none
real(kind=rprec),dimension(nx*ny)  ::FIELD1

!character(120)::ffname1
integer:: i,j,k 
integer :: jx,jy,jz
character (120) :: ffname1

if (flag_roughness .EQ. 0) then ! no roughness
phi_uv = 1.0_rprec
phi_w =1.0_rprec 

else   !with rughness
open(1,file=path//'hij001.dat')

do i=1,nx*ny
read(1,*) FIELD1(i)
end do
close(1)
do i=1,nx
 do j=1,ny
  hij(i,j) = FIELD1((i-1)*ny+j)
 end do
end do

   if (flag_roughness .EQ. 1) then ! ridge-type roughness
      if(coord .lt. nproc/2)then ! bottom
do i=1,nx
 do j=1,ny
  do k=lbz,nz
phi_uv(i,j,k) = mesh_uv(k)-hij(i,j)
phi_w(i,j,k)  = mesh_w(k)-hij(i,j) 
   end do
 end do
end do
      else ! top 
do i=1,nx
 do j=1,ny
  do k=lbz,nz
phi_uv(i,j,k) = (2_rprec-mesh_uv(k))-hij(i,j)
phi_w(i,j,k)  = (2_rprec-mesh_w(k))-hij(i,j)
   end do
 end do
end do
      endif
   else  !strip-type roughness
phi_uv = 1.0_rprec
phi_w =1.0_rprec
   endif
endif

if (0.eq.1) then
if(coord.lt.10)then
 write(ffname1,'(a,i1.1,a)')'STATS_phi.dat.c',coord
elseif(coord.ge.10 .and. coord.lt.100)then
 write(ffname1,'(a,i2.1,a)')'STATS_phi.dat.c',coord
else  
 write(ffname1,'(a,i3.1,a)')'STATS_phi.dat.c',coord
endif
OPEN(19000,file=path//ffname1,status='unknown')
 do jz=1,nz-1
  do jx=1,nx
   do jy=1,ny
    write(19000,*) phi_uv(jx,jy,jz),&
                   phi_w(jx,jy,jz)
                  
   end do
  end do
 end do
endif

end subroutine load_topography
