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
!!

!*******************************************************************************
subroutine cn_diff_stag_array_uv()
!*******************************************************************************
!
! Calculate the intermediate xy-velocity from implicit CN scheme on exit.
!
use types, only : rprec
use param
use messages
use sim_param, only : u, txz_half2, RHSx, RHSx_f, txz
use sim_param, only : v, tyz_half2, RHSy, RHSy_f, tyz
use sgs_param, only : nu, Nu_t
use derivatives, only : ddz_w
use fft
use sim_param, only : jaco_w, jaco_uv, mesh_uv

implicit none

real(rprec), dimension(ld,ny,0:nz) :: Rx, usol, Ry, vsol
real(rprec), dimension(nx,ny,0:nz) :: a, b, c
real(rprec), dimension(ld,ny,lbz:nz) :: dtxzdz_rhs, dtyzdz_rhs
real(rprec) :: nu_a, nu_b, nu_c, nu_r, const1, const2, const3
integer :: jx, jy, jz, jz_min, jz_max

! Set constants
const1 = (dt/(2._rprec*dz))
const2 = (1._rprec/dz)
const3 = (1._rprec/(0.5_rprec*dz))

! Get the RHS ready
! Initialize with the explicit terms
Rx(:,:,1:nz-1) = u(:,:,1:nz-1) +                                     &
    dt * ( tadv1 * RHSx(:,:,1:nz-1) + tadv2 * RHSx_f(:,:,1:nz-1) )
Ry(:,:,1:nz-1) = v(:,:,1:nz-1) +                                     &
    dt * ( tadv1 * RHSy(:,:,1:nz-1) + tadv2 * RHSy_f(:,:,1:nz-1) )

! Add explicit portion of Crank-Nicolson
call ddz_w(txz_half2, dtxzdz_rhs, lbz)
call ddz_w(tyz_half2, dtyzdz_rhs, lbz)
dtxzdz_rhs(ld-1:ld, :, 1:nz-1) = 0._rprec
dtyzdz_rhs(ld-1:ld, :, 1:nz-1) = 0._rprec
#ifdef PPSAFETYMODE
#ifdef PPMPI
dtxzdz_rhs(:,:,0) = BOGUS
dtyzdz_rhs(:,:,0) = BOGUS
#endif
dtxzdz_rhs(:,:,nz) = BOGUS
dtyzdz_rhs(:,:,nz) = BOGUS
#endif
! Assuming fixed dt here!
Rx(:,:,1:nz-1) = Rx(:,:,1:nz-1) - dt * 0.5_rprec * dtxzdz_rhs(:,:,1:nz-1)
Ry(:,:,1:nz-1) = Ry(:,:,1:nz-1) - dt * 0.5_rprec * dtyzdz_rhs(:,:,1:nz-1)

! Get bottom row 
if (coord == 0) then
#ifdef PPSAFETYMODE
    a(:,:,1) = BOGUS
#endif
    select case (lbc_mom)
        ! Stress free
        case (0)
            do jy = 1, ny
            do jx = 1, nx
                if (sgs) then
                    ! Nu_t(jx,jy,1) on w, not needed here
                     nu_c = Nu_t(jx,jy,2) + nu
                else
                    nu_c = nu
                end if
                ! txz(jx,jy,1) = 0, so nothing added to RHS
                !b(jx,jy,1) = 1._rprec + const1*const2*nu_c
                !c(jx,jy,1) = -const1*const2*nu_c

                b(jx,jy,1) = 1._rprec + const1*(1._rprec/jaco_uv(1))* &
                             const2*(1._rprec/jaco_w(2))*nu_c
                c(jx,jy,1) = -const1*(1._rprec/jaco_uv(1))*&
                             const2*(1._rprec/jaco_w(2))*nu_c
            end do
            end do

        ! DNS BC or Wall-resolved
        case (1)
            do jy = 1, ny
            do jx = 1, nx
                if (sgs) then
                    ! Nu_t(jx,jy,1) on uvp, not needed here
                    nu_c = Nu_t(jx,jy,2) + nu
                else
                    nu_c = nu
                end if
                ! Discretized txz(jx,jy,1) as in wallstress,
                ! Therefore BC treated implicitly
                ! vbot = 0 so no changes to Ry
                !b(jx,jy,1) = 1._rprec + const1*(const2*nu_c + const3*nu)
                !c(jx,jy,1) = -const1*const2*nu_c
                !Rx(jx,jy,1) = Rx(jx,jy,1) + const1*const3*nu*ubot
                
                b(jx,jy,1) = 1._rprec + const1*(1._rprec/jaco_uv(1))*        &
                         (const2*(1._rprec/jaco_w(2))*nu_c + (nu/mesh_uv(1)))
                c(jx,jy,1) = -const1*(1._rprec/jaco_uv(1))*&
                             const2*(1._rprec/jaco_w(2))*nu_c
                Rx(jx,jy,1) = Rx(jx,jy,1) + const1*(1._rprec/jaco_uv(1))* &
                        (nu/mesh_uv(1))*ubot               
            end do
            end do

        ! Wall-model 
        case (2:)
            do jy = 1, ny
            do jx = 1, nx
                if (sgs) then
                    ! Nu_t(jx,jy,1) on uvp, not needed here
                        nu_c = Nu_t(jx,jy,2) + nu
                else
                    nu_c = nu
                end if
                ! Treating txz(jx,jy,1) from wallstress explicitly
                !b(jx,jy,1) = 1._rprec + const1*const2*nu_c
                !c(jx,jy,1) = -const1*const2*nu_c
                !Rx(jx,jy,1) = Rx(jx,jy,1) + const1*txz(jx,jy,1)
                !Ry(jx,jy,1) = Ry(jx,jy,1) + const1*tyz(jx,jy,1)
                b(jx,jy,1) = 1._rprec + const1*(1._rprec/jaco_uv(1))*&
                    const2*(1._rprec/jaco_w(2))*nu_c
                c(jx,jy,1) = -const1*(1._rprec/jaco_uv(1))*&
                    const2*(1._rprec/jaco_w(2))*nu_c
                Rx(jx,jy,1) = Rx(jx,jy,1) + const1*(1._rprec/jaco_uv(1))*txz(jx,jy,1)
                Ry(jx,jy,1) = Ry(jx,jy,1) + const1*(1._rprec/jaco_uv(1))*tyz(jx,jy,1)
            end do
            end do

    end select
    jz_min = 2
else
    jz_min = 1
endif

! Get top row
#ifdef PPMPI
if (coord == nproc-1) then
#endif
#ifdef PPSAFETYMODE
    c(:,:,nz-1) = BOGUS
#endif
    select case (ubc_mom)
        ! Stress free
        case (0)
            do jy = 1, ny
            do jx = 1, nx
                if (sgs) then
                    ! Nu_t(jx,jy,nz) on w, not needed here
                        nu_a = Nu_t(jx,jy,nz-1) + nu
                else
                    nu_a = nu
                end if
                ! txz(jx,jy,nz) = 0, so nothing added to RHS
                !a(jx,jy,nz-1) = -const1*const2*nu_a
                !b(jx,jy,nz-1) = 1._rprec + const1*const2*nu_a
                a(jx,jy,nz-1) = -const1*(1._rprec/jaco_uv(nz-1))*&
                               const2*(1._rprec/jaco_w(nz-1))*nu_a
                b(jx,jy,nz-1) = 1._rprec + const1*(1._rprec/jaco_uv(nz-1))*&
                               const2*(1._rprec/jaco_w(nz-1))*nu_a
            end do
            end do

        ! DNS BC or Wall-resolved
        case (1)
            do jy = 1, ny
            do jx = 1, nx
                if (sgs) then
                    ! Nu_t(jx,jy,nz) on uvp nz-1, not needed here
                        nu_a = Nu_t(jx,jy,nz-1) + nu
                else
                    nu_a = nu
                endif
                ! Discretized txz(jx,jy,nz) as in wallstress,
                ! Therefore BC treated implicitly
                ! vtop = 0 so no changes to Ry
                !a(jx,jy,nz-1) = -const1*const2*nu_a
                !b(jx,jy,nz-1) = 1._rprec + const1*(const2*nu_a + const3*nu)
                !Rx(jx,jy,nz-1) = Rx(jx,jy,nz-1) + const1*const3*nu*utop
                a(jx,jy,nz-1) = -const1*(1._rprec/jaco_uv(nz-1))*&
                                const2*(1._rprec/jaco_w(nz-1))*nu_a
                b(jx,jy,nz-1) = 1._rprec + const1*(1._rprec/jaco_uv(nz-1))* &
                    (const2*(1._rprec/jaco_w(nz-1))*nu_a + (nu/(L_z-mesh_uv(nz-1))))
                Rx(jx,jy,nz-1) = Rx(jx,jy,nz-1) + const1*(1._rprec/jaco_uv(nz-1))* &
                        (nu/(L_z-mesh_uv(nz-1)))*utop
            end do
            end do

        ! Wall-model
        case (2:)
            do jy = 1, ny
            do jx = 1, nx
                if (sgs) then
                    ! Nu_t(jx,jy,nz) on uvp, not needed here
                        nu_a = Nu_t(jx,jy,nz-1) + nu
                else
                    nu_a = nu
                end if
                ! Treating txz(jx,jy,nz) from wallstress explicitly
                !a(jx,jy,nz-1) = -const1*const2*nu_a
                !b(jx,jy,nz-1) = 1._rprec + const1*const2*nu_a
                !Rx(jx,jy,nz-1) = Rx(jx,jy,nz-1) - const1*txz(jx,jy,nz)
                !Ry(jx,jy,nz-1) = Ry(jx,jy,nz-1) - const1*tyz(jx,jy,nz)
                a(jx,jy,nz-1) = -const1*(1._rprec/jaco_uv(nz-1))*const2*(1._rprec/jaco_w(nz-1))*nu_a
                b(jx,jy,nz-1) = 1._rprec + const1*(1._rprec/jaco_uv(nz-1))*            &
                    const2*(1._rprec/jaco_w(nz-1))*nu_a
                Rx(jx,jy,nz-1) = Rx(jx,jy,nz-1) - const1*(1._rprec/jaco_uv(nz-1))*txz(jx,jy,nz)
                Ry(jx,jy,nz-1) = Ry(jx,jy,nz-1) - const1*(1._rprec/jaco_uv(nz-1))*tyz(jx,jy,nz)
            end do
            end do

    end select
    jz_max = nz-2
#ifdef PPMPI
else
    jz_max = nz-1
endif
#endif

! Compute coefficients in domain
! Treating SGS viscosity explicitly!
do jz = jz_min, jz_max
do jy = 1, ny
do jx = 1, nx
    if (sgs) then

            nu_a = Nu_t(jx,jy,jz) + nu
            !nu_b = Nu_t(jx,jy,jz+1) + Nu_t(jx,jy,jz) + 2._rprec*nu
            nu_b = ((Nu_t(jx,jy,jz+1)+nu)/jaco_w(jz+1)) &
                   + ((Nu_t(jx,jy,jz)+nu)/jaco_w(jz))
            nu_c = Nu_t(jx,jy,jz+1) + nu
    else
        nu_a = nu
        !nu_b = 2._rprec*nu
        nu_b = (nu/jaco_w(jz+1)) + (nu/jaco_w(jz))
        nu_c = nu
    endif

    !a(jx, jy, jz) = -const1*const2*nu_a
    !b(jx, jy, jz) = 1._rprec + const1*const2*nu_b
    !c(jx, jy, jz) = -const1*const2*nu_c

    a(jx, jy, jz) = -const1*(1._rprec/jaco_uv(jz))*const2*(1._rprec/jaco_w(jz))*nu_a
    b(jx, jy, jz) = 1._rprec + const1*(1._rprec/jaco_uv(jz))*const2*nu_b
    c(jx, jy, jz) = -const1*(1._rprec/jaco_uv(jz))*const2*(1._rprec/jaco_w(jz+1))*nu_c
end do
end do
end do

! Find intermediate velocity in TDMA
call cn_tridag_array_uv (a, b, c, Rx, usol)
call cn_tridag_array_uv (a, b, c, Ry, vsol)

! Fill velocity solution
u(:nx,:ny,1:nz-1) = usol(:nx,:ny,1:nz-1)
v(:nx,:ny,1:nz-1) = vsol(:nx,:ny,1:nz-1)

end subroutine cn_diff_stag_array_uv
