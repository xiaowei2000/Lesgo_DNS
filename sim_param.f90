!!
!!  Copyright (C) 2009-2017  Johns Hopkins University
!!
!!  This file is part of lesgo.
!!
!!  lesgo is free software: you can redistribute it and/or modify
!!  it under the terms of the GNU General Public License as published by
!!  the Free Software Foundation, either version 3 of the License, or
!!  (at your option) any later version.
!!
!!  lesgo is distributed in the hope that it will be useful,
!!  but WITHOUT ANY WARRANTY; without even the implied warranty of
!!  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!!  GNU General Public License for more details.
!!
!!  You should have received a copy of the GNU General Public License
!!  along with lesgo.  If not, see <http://www.gnu.org/licenses/>.

!*******************************************************************************
module sim_param
!*******************************************************************************
use types, only : rprec
use param, only : ld, nx, ny, nz, lbz, u_star
implicit none

save
public
logical :: sim_param_initialized = .false.

!xiaowei flags start
integer :: flag_stretch= 1 
           !flag for stretched wall-normal grid
           !0: no stretch
           !1: stretched

integer :: flag_stretch_method= 1
           !1: hyperbolic stretch; 
           !2: other specified stretch method;

real(rprec) :: str_factor=2.5
           !stretch ratio if when flag_stretch_method= 1

integer :: flag_roughness= 0 
           !flag for roughness
           ! 0: no topography 
           ! 1: ridge-type roughenss
           ! 2: strip-type roughness

integer :: flag_cahnnel= 2
           !flag for channel
           !1: half channel  
           !2: full channel           

integer :: flag_slip= 0
           !flag for surface mophology
           !0: no-slip bc
           !1: slip with small slip length
           !2: slip with infinite slip length

!logical, parameter :: xiaowei_debug = .true.

!xiaowei flags end

real(rprec), dimension(:,:,:), allocatable :: u, v, w,                         &
    dudx, dudy, dudz, dvdx, dvdy, dvdz,  dwdx, dwdy, dwdz,                     &
    RHSx, RHSy, RHSz, RHSx_f, RHSy_f, RHSz_f,                                  &
    dpdx, dpdy, dpdz, txx, txy, tyy,                                           &
    txz, tyz, tzz, divtx, divty, divtz,                                        &
    fx, fy, fz, fxa, fya, fza
real(rprec), target, dimension(:,:,:), allocatable :: p

!parameters for load_jacobian !xiaowei
real(rprec), dimension(:), allocatable :: jaco_w, jaco_uv
real(rprec), dimension(:), allocatable :: mesh_uv, mesh_w

!parameters for load_topogrgphy !xiaowei
real(rprec), dimension(:,:,:), allocatable :: phi_uv, phi_w
real(rprec), dimension(:,:), allocatable :: hij
real(rprec), dimension(:,:,:), allocatable :: IBFx, IBFy, IBFz

!scalar xiaowei
real(rprec), dimension(:,:), allocatable :: ustar_lbc

!cn diff xiaowei
real(rprec), dimension(:,:,:), allocatable :: txz_half1, txz_half2
real(rprec), dimension(:,:,:), allocatable :: tyz_half1, tyz_half2

! time average xiaowei
integer :: jt_total_pre = 0
real(rprec):: total_time_pre = 0.0_rprec
contains

!*******************************************************************************
subroutine sim_param_init ()
!*******************************************************************************
!
! This subroutine initilizes all global arrays defined in the sim_param
! module. Here they are allocated and initialized to zero.
!
implicit none

allocate ( u(ld, ny, lbz:nz) ); u = 0.0_rprec
allocate ( v(ld, ny, lbz:nz) ); v = 0.0_rprec
allocate ( w(ld, ny, lbz:nz) ); w = 0.0_rprec
allocate( dudx(ld, ny, lbz:nz) ); dudx = 0.0_rprec
allocate( dudy(ld, ny, lbz:nz) ); dudy = 0.0_rprec
allocate( dudz(ld, ny, lbz:nz) ); dudz = 0.0_rprec
allocate( dvdx(ld, ny, lbz:nz) ); dvdx = 0.0_rprec
allocate( dvdy(ld, ny, lbz:nz) ); dvdy = 0.0_rprec
allocate( dvdz(ld, ny, lbz:nz) ); dvdz = 0.0_rprec
allocate( dwdx(ld, ny, lbz:nz) ); dwdx = 0.0_rprec
allocate( dwdy(ld, ny, lbz:nz) ); dwdy = 0.0_rprec
allocate( dwdz(ld, ny, lbz:nz) ); dwdz = 0.0_rprec
allocate( RHSx(ld, ny, lbz:nz) ); RHSx = 0.0_rprec
allocate( RHSy(ld, ny, lbz:nz) ); RHSy = 0.0_rprec
allocate( RHSz(ld, ny, lbz:nz) ); RHSz = 0.0_rprec
allocate( RHSx_f(ld, ny, lbz:nz) ); RHSx_f = 0.0_rprec
allocate( RHSy_f(ld, ny, lbz:nz) ); RHSy_f = 0.0_rprec
allocate( RHSz_f(ld, ny, lbz:nz) ); RHSz_f = 0.0_rprec
allocate ( dpdx(ld, ny, nz) ); dpdx = 0.0_rprec
allocate ( dpdy(ld, ny, nz) ); dpdy = 0.0_rprec
allocate ( dpdz(ld, ny, nz) ); dpdz = 0.0_rprec
allocate ( txx(ld, ny, lbz:nz) ); txx = 0.0_rprec
allocate ( txy(ld, ny, lbz:nz) ); txy = 0.0_rprec
allocate ( tyy(ld, ny, lbz:nz) ); tyy = 0.0_rprec
allocate ( txz(ld, ny, lbz:nz) ); txz = 0.0_rprec
allocate ( tyz(ld, ny, lbz:nz) ); tyz = 0.0_rprec
allocate ( tzz(ld, ny, lbz:nz) ); tzz = 0.0_rprec
allocate ( p(ld, ny, 0:nz) ); p = 0.0_rprec
allocate ( divtx(ld, ny, lbz:nz) ); divtx = 0.0_rprec
allocate ( divty(ld, ny, lbz:nz) ); divty = 0.0_rprec
allocate ( divtz(ld, ny, lbz:nz) ); divtz = 0.0_rprec

#if defined(PPTURBINES) || defined(PPATM) || defined(PPLVLSET)
allocate ( fxa(ld, ny, lbz:nz) ); fxa = 0.0_rprec
allocate ( fya(ld, ny, lbz:nz) ); fya = 0.0_rprec
allocate ( fza(ld, ny, lbz:nz) ); fza = 0.0_rprec
#endif

#if defined(PPLVLSET) || defined(PPATM)
allocate ( fx(ld, ny, nz) ); fx = 0.0_rprec
allocate ( fy(ld, ny, nz) ); fy = 0.0_rprec
allocate ( fz(ld, ny, nz) ); fz = 0.0_rprec
#endif

!parameters for stretched coordinate !xiaowei
allocate ( jaco_w(lbz:nz) ); jaco_w = 1_rprec
allocate ( jaco_uv(lbz:nz) ); jaco_uv = 1_rprec
allocate ( mesh_uv(lbz:nz)); mesh_uv = 0.0_rprec
allocate ( mesh_w(lbz:nz)); mesh_w = 0.0_rprec

!parameters for topography !xiaowei
allocate (phi_uv(ld, ny, lbz:nz) );phi_uv = 1.0_rprec
allocate (phi_w(ld, ny, lbz:nz) );phi_w = 1.0_rprec
allocate( hij (ld-2,ny) ); hij = 0.0_rprec
allocate( IBFx (nx,ny,nz-1) );  IBFx= 0.0_rprec
allocate( IBFy (nx,ny,nz-1) );  IBFy= 0.0_rprec
allocate( IBFz (nx,ny,nz-1) );  IBFz= 0.0_rprec

!scalar xiaowei
allocate( ustar_lbc(nx,ny) ); ustar_lbc = u_star

!cn diff xiaowei
allocate ( txz_half1(ld, ny, lbz:nz) ); txz_half1 = 0.0_rprec
allocate ( txz_half2(ld, ny, lbz:nz) ); txz_half2 = 0.0_rprec
allocate ( tyz_half1(ld, ny, lbz:nz) ); tyz_half1 = 0.0_rprec
allocate ( tyz_half2(ld, ny, lbz:nz) ); tyz_half2 = 0.0_rprec

sim_param_initialized = .true.

end subroutine sim_param_init

end module sim_param
