!+
! Program time_runge_kutta_test
!
! This program is part of the Bmad regression testing suite.
!
! Tests:
!   1) Compare time_runge_kutta tracking with runge_kutta tracking.
!   2) Tracking and autoscaling of RF cavities with zero active length.
!-

program time_runge_kutta_test

use bmad
use time_tracker_mod

implicit none

type (lat_struct), target :: lat
type (ele_struct), pointer :: ele
type (coord_struct) start_orb, end_orb1, end_orb2, end_orb3, end_orb4, orb
type (track_struct) :: track
type (em_field_struct) :: field
real(rp) dt_drift
integer :: i, j
integer, parameter :: method(2) = [time_runge_kutta$, runge_kutta$]
logical field_ok, err
character(60) name

namelist / params / start_orb 

!

call bmad_parser ('lat.bmad', lat)

open (1, file = 'lat.bmad')
read (1, nml = params)

ele => lat%ele(1)
call init_coord (start_orb, start_orb%vec, ele, upstream_end$, lat%param%particle)


ele%tracking_method = time_runge_kutta$
call track1 (start_orb, ele, lat%param, end_orb1)


lat%ele%tracking_method = runge_kutta$
call track1 (start_orb, ele, lat%param, end_orb2)


open (1, file = 'output.now')
write (1, '(a, es20.10)') '"time_runge_kutta:diff:vec(1)" ABS  1E-10', end_orb1%vec(1) - end_orb2%vec(1)
write (1, '(a, es20.10)') '"time_runge_kutta:diff:vec(2)" ABS  1E-10', end_orb1%vec(2) - end_orb2%vec(2)
write (1, '(a, es20.10)') '"time_runge_kutta:diff:vec(3)" ABS  1E-10', end_orb1%vec(3) - end_orb2%vec(3)
write (1, '(a, es20.10)') '"time_runge_kutta:diff:vec(4)" ABS  1E-10', end_orb1%vec(4) - end_orb2%vec(4)
write (1, '(a, es20.10)') '"time_runge_kutta:diff:vec(5)" ABS  6E-09', end_orb1%vec(5) - end_orb2%vec(5)
write (1, '(a, es20.10)') '"time_runge_kutta:diff:vec(6)" ABS  4E-09', end_orb1%vec(6) - end_orb2%vec(6)
write (1, '(a, es20.10)') '"time_runge_kutta:diff:s"      ABS  2E-11', end_orb1%s - end_orb2%s
write (1, '(a, es20.10)') '"time_runge_kutta:diff:t"      ABS  1E-18', end_orb1%t - end_orb2%t

write(1, *) 
write (1, '(a, es20.10)') '"runge_kutta:vec(1)" ABS  1E-10', end_orb2%vec(1)
write (1, '(a, es20.10)') '"runge_kutta:vec(2)" ABS  1E-10', end_orb2%vec(2)
write (1, '(a, es20.10)') '"runge_kutta:vec(3)" ABS  1E-10', end_orb2%vec(3)
write (1, '(a, es20.10)') '"runge_kutta:vec(4)" ABS  1E-10', end_orb2%vec(4)
write (1, '(a, es20.10)') '"runge_kutta:vec(5)" ABS  1E-10', end_orb2%vec(5)
write (1, '(a, es20.10)') '"runge_kutta:vec(6)" ABS  1E-10', end_orb2%vec(6)
write (1, '(a, es20.10)') '"runge_kutta:s"      ABS  1E-10', end_orb2%s
write (1, '(a, es20.10)') '"runge_kutta:t"      ABS  1E-10', end_orb2%t

! RF cavities with zero active length. The field must be zero everywhere including at the center.
! If the field is NaN, tracking and autoscaling can hang so, in this case, do not track.

write (1, *)
call bmad_parser ('zero_active.bmad', lat)

ele => lat%ele(3)   ! Drift
call init_coord (start_orb, [1e-3_rp, 2e-3_rp, -1e-3_rp, 1e-3_rp, 1e-2_rp, 3e-3_rp], ele, upstream_end$)
call track1 (start_orb, ele, lat%param, end_orb1)
dt_drift = end_orb1%t - start_orb%t

do i = 1, 5
  if (i == 3) cycle
  ele => lat%ele(i)
  call em_field_calc (ele, lat%param, ele%value(l$)/2, start_orb, .true., field, .true., rf_time = 0.0_rp)
  field_ok = (all(field%e == 0) .and. all(field%b == 0) .and. all(field%de == 0) .and. all(field%db == 0))
  write (1, '(3a, l1, a)') '"Zero_Active:', trim(ele%name), ':Field_Is_Zero" STR  "', field_ok, '"'
  if (.not. field_ok) cycle

  do j = 1, 2
    ele%tracking_method = method(j)
    name = '"Zero_Active:' // trim(ele%name) // ':' // trim(tracking_method_name(method(j)))

    if (ele%value(voltage$) == 0) then   ! Must track like a drift.
      call init_coord (start_orb, start_orb%vec, ele, upstream_end$)
      call track1 (start_orb, ele, lat%param, end_orb2)
      write (1, '(2a, 6es12.2)') trim(name), ':Drift_Diff"    ABS  1E-12', end_orb2%vec - end_orb1%vec
      write (1, '(2a, es12.2)')  trim(name), ':Drift_Diff_t"  ABS  1E-18', end_orb2%t - start_orb%t - dt_drift
    else   ! Scaling is not possible with zero field. Must return with the amplitude not modified.
      call autoscale_phase_and_amp (ele, lat%param, err, call_bookkeeper = .false.)
      write (1, '(2a, es12.4)') trim(name), ':Autoscale"     ABS  1E-10', ele%value(field_autoscale$)
    endif
  enddo
enddo

stop

! Track backwards
call init_coord (start_orb, start_orb%vec, ele, element_end = downstream_end$, particle = lat%param%particle, direction = -1)

ele%tracking_method = time_runge_kutta$
call track1 (start_orb, ele, lat%param, end_orb3, track=track)

do i=1, track%n_pt
  orb = track%pt(i)%orb
  field = track%pt(i)%field
  write(*, '(5es18.10)') orb%t, orb%s, orb%vec(5), orb%vec(6), field%E(3)
enddo

lat%ele%tracking_method = runge_kutta$
call track1 (start_orb, ele, lat%param, end_orb4, track=track)

do i=1, track%n_pt
  orb = track%pt(i)%orb
  call convert_particle_coordinates_s_to_t (orb, orb%vec(5), ele%orientation)
  write(*, '(5es18.10)') orb%t, orb%s, orb%vec(5), orb%vec(6) , field%E(3)
enddo

write (1, '(a, es20.10)') '"reverse:time_runge_kutta:diff:vec(1)" ABS  1E-10', end_orb3%vec(1) - end_orb4%vec(1)
write (1, '(a, es20.10)') '"reverse:time_runge_kutta:diff:vec(2)" ABS  1E-10', end_orb3%vec(2) - end_orb4%vec(2)
write (1, '(a, es20.10)') '"reverse:time_runge_kutta:diff:vec(3)" ABS  1E-10', end_orb3%vec(3) - end_orb4%vec(3)
write (1, '(a, es20.10)') '"reverse:time_runge_kutta:diff:vec(4)" ABS  1E-10', end_orb3%vec(4) - end_orb4%vec(4)
write (1, '(a, es20.10)') '"reverse:time_runge_kutta:diff:vec(5)" ABS  6E-09', end_orb3%vec(5) - end_orb4%vec(5)
write (1, '(a, es20.10)') '"reverse:time_runge_kutta:diff:vec(6)" ABS  4E-09', end_orb3%vec(6) - end_orb4%vec(6)
write (1, '(a, es20.10)') '"reverse:time_runge_kutta:diff:s"      ABS  2E-11', end_orb3%s - end_orb4%s
write (1, '(a, es20.10)') '"reverse:time_runge_kutta:diff:t"      ABS  1E-18', end_orb3%t - end_orb4%t

write(1, *) 
write (1, '(a, es20.10)') '"reverse:runge_kutta:vec(1)" ABS  1E-10', end_orb4%vec(1)
write (1, '(a, es20.10)') '"reverse:runge_kutta:vec(2)" ABS  1E-10', end_orb4%vec(2)
write (1, '(a, es20.10)') '"reverse:runge_kutta:vec(3)" ABS  1E-10', end_orb4%vec(3)
write (1, '(a, es20.10)') '"reverse:runge_kutta:vec(4)" ABS  1E-10', end_orb4%vec(4)
write (1, '(a, es20.10)') '"reverse:runge_kutta:vec(5)" ABS  1E-10', end_orb4%vec(5)
write (1, '(a, es20.10)') '"reverse:runge_kutta:vec(6)" ABS  1E-10', end_orb4%vec(6)
write (1, '(a, es20.10)') '"reverse:runge_kutta:s"      ABS  1E-10', end_orb4%s
write (1, '(a, es20.10)') '"reverse:runge_kutta:t"      ABS  1E-10', end_orb4%t

end program
