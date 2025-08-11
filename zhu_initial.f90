subroutine zhu_initial ()
use sim_param, only: jt_total_pre, total_time_pre
use param,only: nz, coord, path, read_endian, &
                cumulative_time, fcumulative_time
use types,only: rprec
use string_util, only : string_concat

character(64) :: fname
logical :: inits = .true.

!!!xiaowei add
logical :: exst_time

if (cumulative_time) then
    inquire (file=fcumulative_time, exist=exst_time)
    if (exst_time) then
     
        open (1, file=fcumulative_time)
        read(1, *) jt_total_pre, total_time_pre
        close (1)

    end if
end if

!if (coord == 10) write(*,*) 'zhu_initial.f90c', jt_total_pre, total_time_pre

end subroutine zhu_initial
