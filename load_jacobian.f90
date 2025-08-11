subroutine load_jacobian()
! 
! This subroutine gives the variables necessary to run LESGO with 
! a stretched grid in the wall-normal direction. Based on user
! input, the grid may be loaded via external files or created.
! 
! jaco_w, JACO1  - Jacobian on the w-grid
! jaco_uv, JACO2 - Jacobian on the uv-grid
! mesh_uv - z-locations on the uv-grid
! mesh_w - z-locations on the w-grid
use sim_param
use param
use types

implicit none
real(kind=rprec),dimension(nz_tot) ::FIELD1
real(kind=rprec),dimension(nz_tot) ::FIELD2
real(kind=rprec),dimension(nz_tot) ::FIELD3
real(kind=rprec),dimension(nz_tot) ::FIELD4
real(kind=rprec),dimension(4*nz_tot) ::FIELD5

real(rprec), dimension(nz_tot) :: z_w, z_uv
!character (120) :: ffname1
integer:: jz, i

   ! Create unstretched grid to be mapped to new grid
     do jz = 1, nz_tot
     z_w(jz) = (jz-1)*dz !! z-locations on w-grid
     enddo
     z_uv(:) = z_w(:) + 0.5_rprec*dz !! z-locations on uv-grid

if (flag_stretch .EQ. 0) then !no stretch
   FIELD1(:)=z_w(:)
   FIELD2(:)=z_uv(:)
   FIELD3=1.0_rprec
   FIELD4=1.0_rprec
else ! stretch wall-normal grid
   if (flag_stretch_method .EQ. 1) then !half channel
      if (flag_cahnnel .EQ. 1) then !half channel
    ! Use tanh stretched grid
    ! Map to stretched grid
    ! For the w-grid
    FIELD1(:) = L_z*(1.0_rprec+(tanh(str_factor*(z_w(:)/L_z-1.0_rprec))    &
        /tanh(str_factor)))
    ! For the uv-grid
    FIELD2(:) = L_z*(1.0_rprec+(tanh(str_factor*(z_uv(:)/L_z-1.0_rprec))    &
        /tanh(str_factor)))

    ! Compute Jacobian values for both w- and uv-grids
    ! Using analytical derivative expression
    FIELD3(:) = L_z*(str_factor/L_z)*                                       &
        (1-(tanh(str_factor*(z_w(:)/L_z-1)))**2)/tanh(str_factor)
    FIELD4(:) = L_z*(str_factor/L_z)*                                       &
        (1-(tanh(str_factor*(z_uv(:)/L_z-1)))**2)/tanh(str_factor)
      else !full channel
      ! Map to stretched grid
    FIELD1(:) = L_z*0.5_rprec* &
           (1.0_rprec+(tanh(str_factor*(z_w(:)/L_z-0.5_rprec))    &
            /tanh(0.5_rprec*str_factor)))
    FIELD2(:) = L_z*0.5_rprec* &
            (1.0_rprec+(tanh(str_factor*(z_uv(:)/L_z-0.5_rprec))    &
             /tanh(0.5_rprec*str_factor)))
    ! Compute Jacobian values for both w- and uv-grids
    ! Using analytical derivative expression
    FIELD3(:) = L_z*0.5_rprec* &
            (1_rprec-(tanh(str_factor*(z_w(:)/L_z-0.5_rprec)))**2)*str_factor/L_z &
            /tanh(0.5_rprec*str_factor) 
    FIELD4(:) = L_z*0.5_rprec* &
            (1_rprec-(tanh(str_factor*(z_uv(:)/L_z-0.5_rprec)))**2)*str_factor/L_z &
              /tanh(0.5_rprec*str_factor)
      endif
   else !other stretch approach
   open(369,file=path//'specified_stretch.dat')
   do i=1,4*nz_tot
   read(369,*) FIELD5(i)
   end do
   close(369)
    FIELD1(:) = FIELD5(0*nz_tot+1:1*nz_tot) !z at w
    FIELD2(:) = FIELD5(1*nz_tot+1:2*nz_tot) !z at uvp
    FIELD3(:) = FIELD5(2*nz_tot+1:3*nz_tot) !jacobian at w
    FIELD4(:) = FIELD5(3*nz_tot+1:4*nz_tot) !jacobian at uvp
   endif
endif

! Store variables into what LESGO will use
do jz=1,nz
   mesh_w(jz) = FIELD1(coord*(nz-1)+jz)
   mesh_uv(jz) = FIELD2(coord*(nz-1)+jz)
   jaco_w(jz) = FIELD3(coord*(nz-1)+jz)
   jaco_uv(jz) = FIELD4(coord*(nz-1)+jz)
enddo

if (coord == 0) then
    jaco_w(lbz)=jaco_w(1)    
    jaco_uv(lbz)=jaco_uv(1)
    mesh_w(lbz)=-mesh_w(2)     
    mesh_uv(lbz)=-mesh_uv(1)
else
    jaco_w(lbz)=FIELD3((coord-1)*(nz-1)+nz-1)
    jaco_uv(lbz)=FIELD4((coord-1)*(nz-1)+nz-1)
    mesh_w(lbz)=FIELD1((coord-1)*(nz-1)+nz-1)
    mesh_uv(lbz)=FIELD2((coord-1)*(nz-1)+nz-1)
end if


!if(coord.lt.10)then
! write(ffname1,'(a,i1.1,a)')'BB_mesh.dat.c',coord
!elseif(coord.ge.10 .and. coord.lt.100)then
! write(ffname1,'(a,i2.1,a)')'BB_mesh.dat.c',coord
!else
! write(ffname1,'(a,i3.1,a)')'BB_mesh.dat.c',coord
!endif
!OPEN(50001,file=path//ffname1,status='unknown')
!do jz=lbz,nz
!    write(50001,*) mesh_w(jz), &
!                   mesh_uv(jz), &
!                   jaco_w(jz), &
!                   jaco_uv(jz)
!end do
!CLOSE (50001)
end subroutine load_jacobian

