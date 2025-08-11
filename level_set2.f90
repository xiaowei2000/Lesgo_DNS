subroutine level_set2(IBFx1,IBFy1,IBFz1)
use param, only : tadv1, dt, BOGUS  !--in addition to param vars above
use sim_param
implicit none
integer :: i, j, k
real(rprec) :: Rx, Ry, Rz
real(rprec), dimension(nx,ny,nz-1), intent(inout) :: IBFx1,IBFy1,IBFz1

do k = 1, nz - 1
  do j = 1, ny
    do i = 1, nx

      if (phi_uv(i, j, k) .LE. 0._rprec) then  !--uv-nodes

        Rx = -tadv1 * dpdx(i, j, k)
        Ry = -tadv1 * dpdy(i, j, k)

        IBFx1(i, j, k) = (-u(i, j, k)/dt - Rx)
        IBFy1(i, j, k) = (-v(i, j, k)/dt - Ry)
        else
        IBFx1(i, j, k) = 0_rprec
        IBFy1(i, j, k) = 0_rprec
     endif
     if (phi_w(i, j, k) .LE. 0._rprec) then  !--w-nodes

        Rz = -tadv1 * dpdz(i, j, k)
        IBFz1(i, j, k) = (-w(i, j, k)/dt - Rz)
        else
        IBFz1(i, j, k) = 0_rprec
     endif
enddo
enddo
enddo

end subroutine level_set2
