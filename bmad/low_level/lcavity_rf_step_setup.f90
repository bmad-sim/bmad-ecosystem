!+
! Module lcavity_rf_step_setup_priv
!
! Private module used to pass state to the this_dt_track / this_dE_track callbacks (used by
! lcavity_rf_step_setup) without host association, which would force a stack trampoline and an
! executable stack.
!-

module lcavity_rf_step_setup_priv

use bmad_routine_interface
use super_recipes_mod, only: super_zbrent, super_bracket_root

implicit none

private
public this_dt_track, this_dE_track, lrf_ele_ptr, lrf_t_final_ptr

type (ele_struct), pointer :: lrf_ele_ptr
real(rp), pointer :: lrf_t_final_ptr
!$OMP THREADPRIVATE(lrf_ele_ptr, lrf_t_final_ptr)

contains

!----------------------------------------------------------------------------------------------------
! Made a module procedure (not nested) to avoid a stack trampoline.

function this_dt_track(delta_ref_time, status) result (dt_err)

type (rf_stair_step_struct), pointer :: step, step2

real(rp), intent(in) :: delta_ref_time
real(rp) dt_err, x_range(2), field_scale, dt, dE_rel_err

integer status, i, j, nn

! Symetrize reference times

nn = ubound(lrf_ele_ptr%rf%steps, 1) - 1
lrf_ele_ptr%rf%steps(nn+1)%time = delta_ref_time
lrf_ele_ptr%value(delta_ref_time$) = delta_ref_time
lrf_ele_ptr%ref_time = lrf_ele_ptr%value(ref_time_start$) + delta_ref_time

do i = 0, (nn+1)/2
  j = nn - i
  step => lrf_ele_ptr%rf%steps(i)
  step2 => lrf_ele_ptr%rf%steps(j)
  dt = 0.5_rp * (delta_ref_time - step%time - step2%time)
  step%time  = step%time  + dt
  if (j /= i) step2%time = step2%time + dt
enddo

!

x_range = super_bracket_root(this_dE_track, 0.99_rp*lrf_ele_ptr%value(field_autoscale$), 1.01_rp*lrf_ele_ptr%value(field_autoscale$), status)
field_scale = super_zbrent(this_dE_track, x_range(1), x_range(2), 1e-12_rp, 0.0_rp, status)
dE_rel_err = this_dE_track(field_scale, status)
dt_err = lrf_t_final_ptr - delta_ref_time

end function this_dt_track

!----------------------------------------------------------------------------------------------------
! Made a module procedure (not nested) to avoid a stack trampoline.

function this_dE_track(field_scale, status) result (dE_rel_err)

type (rf_stair_step_struct), pointer :: step

real(rp), intent(in) :: field_scale
real(rp) dE_rel_err, dE_track, E_tot, pc, beta, t, phase, dE, dt_err, dt
integer i, nn, status

! Track through lcavity to compute the difference between "actual" energy gain and wanted (reference) energy gain.

lrf_ele_ptr%value(field_autoscale$) = field_scale
nn = ubound(lrf_ele_ptr%rf%steps, 1) - 1
E_tot = lrf_ele_ptr%value(E_tot_start$)
pc = lrf_ele_ptr%value(p0c_start$)
t = 0

do i = 0, nn+1
  step => lrf_ele_ptr%rf%steps(i)
  beta = pc / E_tot
  t = t + (step%s - step%s0) / (c_light * beta)
  dt = t - step%time
  phase = twopi * (lrf_ele_ptr%value(phi0$) + lrf_ele_ptr%value(phi0_multipass$) + lrf_ele_ptr%value(rf_frequency$) * dt)
  dE = step%scale * lrf_ele_ptr%value(voltage$) * lrf_ele_ptr%value(field_autoscale$) * cos(phase)
  E_tot = E_tot + dE
  call convert_total_energy_to(E_tot, lrf_ele_ptr%ref_species, pc = pc)
enddo

lrf_t_final_ptr = t
dE_rel_err = (E_tot - lrf_ele_ptr%value(E_tot$)) / lrf_ele_ptr%value(E_tot$)

end function this_dE_track

end module lcavity_rf_step_setup_priv

!----------------------------------------------------------------------------------------------------
!----------------------------------------------------------------------------------------------------
!----------------------------------------------------------------------------------------------------

!+
! Subroutine lcavity_rf_step_setup(ele)
!
! Routine to construct the RF step parameters in ele%rf.
!
! If the element is a super_lord, the active region is divided into segments with the segment boundaries at the
! boundaries between the super_slaves. The steps are laid out separately in each segment with half kicks at both ends of
! a segment. At a super_slave boundary there is thus a half kick, a step of zero length, and another half kick. The
! reference energy of the zero length step, which is the reference energy at the boundary, does not depend
! upon the number of steps.
!
! The steps of a multipass_lord must be the same for all the multipass_slaves so the segment boundaries of a
! multipass_lord are the super_slave boundaries of all the passes.
!
! No step is longer than L_active / n_rf_steps. If there is only one segment, the number of steps is n_rf_steps.
! Otherwise the number of steps can be larger.
!
! Input:
!   ele                    -- ele_struct: Lcavity element.
!
! Output:
!   ele                    -- ele_struct: Element with ele%rf properly setup.
!-

recursive subroutine lcavity_rf_step_setup(ele)

use bmad_routine_interface, dummy => lcavity_rf_step_setup
use lcavity_rf_step_setup_priv
use super_recipes_mod, only: super_zbrent, super_bracket_root

implicit none

type (ele_struct), target :: ele
type (ele_struct), pointer :: lord, ele2
real(rp) field_scale, E_tot_final, x_range(2), delta_ref_time, dt_err
real(rp), target :: t_final
integer nn, status, i, ix_slave
logical err_flag

character(*), parameter :: r_name = 'lcavity_rf_step_setup'

! Note: ele could be an em_field element which does not have an n_rf_steps parameter.

ele2 => ele   ! To get around ifort debug problem.

! Note: With overlapping field elements, a slave of an lcavity lord may have other lords (EG solenoids)
! so the lcavity lord must be searched for. Also the number of rf steps must be obtained from the lord
! since a slave that is an em_field element does not have an n_rf_steps attribute.

if (ele%slave_status == super_slave$ .or. ele%slave_status == slice_slave$) then
  lord => pointer_to_super_lord(ele, ix_slave_back = ix_slave, lord_type = lcavity$)
  if (lord%key /= lcavity$ .or. nint(lord%value(n_rf_steps$)) < 1) return
  call this_super_slave_rf_setup(ele, lord, ix_slave)
  return
endif

!

nn = nint(ele%value(n_rf_steps$))
if (nn < 1) return

if (.not. associated(ele%rf)) allocate(ele%rf)

if (ele%slave_status /= multipass_slave$) then
  ele%value(phi0_autoscale$) = 0
  ele%value(field_autoscale$) = 1
endif

!

if (ele%slave_status == multipass_slave$) then
  lord => pointer_to_lord(ele, 1)
  call this_multipass_slave_rf_setup(ele, lord)

elseif (ele%lord_status == multipass_lord$) then
  ! The idea is that we want the kick reference times to have mirror symmetry to handle ERLs 
  ! where particles are both accelerated and decellarated.

  ! Initial guess. If the reference energy gain is small compared to the voltage, accept
  ! the initial guess as a reasonable approximation.

  call this_free_ele_rf_setup(ele)
  if (abs(ele%value(E_tot$) - ele%value(E_tot_start$)) < 0.01*ele%value(voltage$)) return

  lrf_ele_ptr => ele
  lrf_t_final_ptr => t_final

  ! Converge to a solution

  x_range = super_bracket_root(this_dt_track, 0.99_rp*ele%value(delta_ref_time$), 1.01_rp*ele%value(delta_ref_time$), status)
  delta_ref_time = super_zbrent(this_dt_track, x_range(1), x_range(2), 1e-12_rp, 0.0_rp, status)
  dt_err = this_dt_track(delta_ref_time, status)
  !! print *, 'dE_rel_err: ', this_dE_track(ele%value(field_autoscale$), status)

else ! Not multipass
  call this_free_ele_rf_setup(ele)
endif

!----------------------------------------------------------------------------------------------------
contains


!----------------------------------------------------------------------------------------------------
! contains


!----------------------------------------------------------------------------------------------------
! contains

subroutine this_free_ele_rf_setup(ele)

type (ele_struct), target :: ele
type (rf_stair_step_struct), pointer :: step

real(rp), allocatable :: s_seg(:)   ! Segment boundaries with respect to the start of the active region.
real(rp), allocatable :: width(:)   ! Step lengths normalized by the length of the active region.
real(rp) t, beta, dE_ref, s0, l_active
integer i, j, k, n_rf, nn, n_seg
integer, allocatable :: n_step(:)   ! Number of steps in a segment.

! Divide the active region into segments.

n_rf = nint(ele%value(n_rf_steps$))
l_active = ele%value(l_active$)
s0 = 0.5_rp * (ele%value(l$) - l_active)
call get_rf_segments(ele, s_seg)
n_seg = ubound(s_seg, 1)

allocate (n_step(n_seg))
if (n_seg == 1) then
  n_step(1) = n_rf
else
  do k = 1, n_seg     ! The 1e-6 is to avoid an extra step due to round-off.
    n_step(k) = max(1, ceiling(n_rf * (s_seg(k) - s_seg(k-1)) / l_active - 1e-6_rp))
  enddo
endif

nn = sum(n_step) + n_seg - 1    ! Includes the zero length steps in between segments.

if (allocated(ele%rf%steps)) then
  if (ubound(ele%rf%steps, 1) /= nn+1) deallocate(ele%rf%steps)
endif
if (.not. allocated(ele%rf%steps)) allocate(ele%rf%steps(0:nn+1))

! Step positions.
! Step #0 is the drift before the active region and step #(nn+1) is the drift after the active region.

allocate (width(0:nn+1))
width = 0
ele%rf%ds_step = l_active / n_rf
ele%rf%steps(0)%s0 = 0
ele%rf%steps(0)%s  = s0
i = 0

do k = 1, n_seg
  if (k > 1) then       ! Zero length step
    i = i + 1
    ele%rf%steps(i)%s0 = ele%rf%steps(i-1)%s
    ele%rf%steps(i)%s  = ele%rf%steps(i-1)%s
  endif

  do j = 1, n_step(k)
    i = i + 1
    width(i) = 1.0_rp / n_step(k)
    if (n_seg > 1) width(i) = width(i) * (s_seg(k) - s_seg(k-1)) / l_active
    ele%rf%steps(i)%s0 = ele%rf%steps(i-1)%s
    if (j == n_step(k) .and. k < n_seg) then
      ele%rf%steps(i)%s = s_seg(k) + s0
    else
      ele%rf%steps(i)%s = s_seg(k-1) + j * (l_active * width(i)) + s0
    endif
  enddo
enddo

! Reference energy and time.
! The kick at the end of a step is half the sum of the widths of the step and the next step.

dE_ref = ele%value(E_tot$) - ele%value(E_tot_start$)
t = 0

do i = 0, nn
  step => ele%rf%steps(i)
  step%ix_step = i
  step%scale = 0.5_rp * (width(i) + width(i+1))

  if (i == 0) then
    step%E_tot0 = ele%value(E_tot_start$)
    step%p0c = ele%value(p0c_start$)
    beta = step%p0c / step%E_tot0
    t = s0 / (c_light * beta)
  else
    step%E_tot0 = ele%rf%steps(i-1)%E_tot1
    step%p0c = ele%rf%steps(i-1)%p1c
    beta = step%p0c / step%E_tot0
    t = t + l_active * width(i) / (c_light * beta)
  endif

  step%time = t
  step%E_tot1 = step%E_tot0 + step%scale * dE_ref
  call convert_total_energy_to(step%E_tot1, ele%ref_species, pc = step%p1c)
enddo

ele%rf%steps(nn)%E_tot1 = ele%value(E_tot$)
ele%rf%steps(nn)%p1c = ele%value(p0c$)
t = t + s0 / (c_light * ele%value(p0c$) / ele%value(E_tot$))
ele%rf%steps(nn+1) = rf_stair_step_struct(ele%value(E_tot$), ele%value(E_tot$), ele%value(p0c$), &
                                         ele%value(p0c$), 0.0_rp, t, ele%value(l$)-s0, ele%value(l$), nn+1)
ele%ref_time = ele%value(ref_time_start$) + t
ele%value(delta_ref_time$) = t
 
end subroutine this_free_ele_rf_setup

!----------------------------------------------------------------------------------------------------
! contains

! Routine to return the boundaries s_seg(0:n_seg) of the segments with respect to the start of the active region.
! s_seg(0) is zero and s_seg(n_seg) is L_active.

subroutine get_rf_segments(ele, s_seg)

type (ele_struct), target :: ele
type (ele_struct), pointer :: slave

real(rp), allocatable :: s_seg(:)
integer i

!

allocate (s_seg(0:1))
s_seg(0) = 0
s_seg(1) = ele%value(l_active$)

if (ele%lord_status == super_lord$) then
  call add_super_slave_boundaries (ele, ele, .false., s_seg)

! With multipass the kick times are made to have mirror symmetry so the steps must have mirror symmetry as well.

elseif (ele%lord_status == multipass_lord$) then
  do i = 1, ele%n_slave
    slave => pointer_to_slave(ele, i)
    if (slave%lord_status == super_lord$) call add_super_slave_boundaries (ele, slave, .true., s_seg)
  enddo
endif

end subroutine get_rf_segments

!----------------------------------------------------------------------------------------------------
! contains

subroutine add_super_slave_boundaries (ele, super_lord, add_mirror, s_seg)

type (ele_struct) ele
type (ele_struct), target :: super_lord
type (ele_struct), pointer :: slave

real(rp), allocatable :: s_seg(:)
real(rp) s
integer i
logical add_mirror

!

do i = 1, super_lord%n_slave - 1
  slave => pointer_to_slave(super_lord, i)
  s = slave%s - super_lord%s_start - 0.5_rp * (ele%value(l$) - ele%value(l_active$))
  call add_boundary (s, s_seg)
  if (add_mirror) call add_boundary (ele%value(l_active$) - s, s_seg)
enddo

end subroutine add_super_slave_boundaries

!----------------------------------------------------------------------------------------------------
! contains

! Boundaries that are outside of the active region, or that are already in the list, are ignored.

subroutine add_boundary (s, s_seg)

real(rp) s
real(rp), allocatable :: s_seg(:), temp(:)
integer n, ix

!

n = ubound(s_seg, 1)
if (s < s_seg(0) .or. s > s_seg(n)) return
if (any(abs(s - s_seg) < bmad_com%significant_length)) return

ix = count(s_seg < s)     ! s_seg(0:ix-1) are before s.
allocate (temp(0:n+1))
temp(0:ix-1) = s_seg(0:ix-1)
temp(ix) = s
temp(ix+1:n+1) = s_seg(ix:n)
call move_alloc (temp, s_seg)

end subroutine add_boundary

!----------------------------------------------------------------------------------------------------
! contains

subroutine this_multipass_slave_rf_setup(ele, lord)

type (ele_struct), target :: ele, lord
type (ele_struct), pointer :: slave1
type (rf_stair_step_struct), pointer :: steps(:)
type (rf_stair_step_struct), pointer :: step

real(rp) time_ref, p0c, phase, dE, beta
integer i, nn

! It can happen that if the slave tracking_method is switched to bmad_standard, the lord has
! not yet been setup.

if (.not. associated(lord%rf)) call lcavity_rf_step_setup(lord)

! Now need to correct for each rf%step: %E_tot0, %E_tot1, %p0c, %p1c. Also element delta_ref_time.
! Everything else is the same as the lord.

ele%rf = lord%rf
steps => ele%rf%steps
nn = ubound(steps, 1) - 1

step => steps(0)
step%E_tot0 = ele%value(E_tot_start$)
step%p0c = ele%value(p0c_start$)
beta = step%p0c / step%E_tot0    ! Ref beta in drift after this step
time_ref = 0

do i = 0, nn+1
  step => steps(i)

  if (i > 0) then
    step%E_tot0 = steps(i-1)%E_tot1
    step%p0c = steps(i-1)%p1c
  endif

  beta = step%p0c / step%E_tot0
  time_ref = time_ref + (step%s - step%s0) / (c_light * beta)

  phase = twopi * (ele%value(phi0$) + ele%value(phi0_multipass$) + (time_ref - step%time) * ele%value(rf_frequency$))
  dE = step%scale * lord%value(voltage$) * lord%value(field_autoscale$) * cos(phase)

  if (i == nn) then   ! At the end must match desired ref energy
    steps(nn)%p1c      = ele%value(p0c$)
    steps(nn)%E_tot1   = ele%value(E_tot$)
  else
    step%E_tot1 = step%E_tot0 + dE
    call convert_total_energy_to(step%E_tot1, ele%ref_species, pc = step%p1c)
  endif
enddo

ele%value(delta_ref_time$) = time_ref
ele%ref_time = ele%value(ref_time_start$) + time_ref

end subroutine this_multipass_slave_rf_setup

!----------------------------------------------------------------------------------------------------
! contains

subroutine this_super_slave_rf_setup(ele, lord, ix_slave)

type (ele_struct), target :: ele, lord
type (rf_stair_step_struct), pointer :: step
real(rp) t, s_now, s_end, beta
integer i0, i1, ix_step, ix_slave

! It can happen that if the slave tracking_method is switched to bmad_standard, the lord has
! not yet been setup.

if (.not. associated(lord%rf)) call lcavity_rf_step_setup(lord)

!

if (ix_slave == 1) then
  i0 = 0
else
  i0 = ele_rf_step_index(-1.0_rp, ele%s_start - lord%s_start, lord)
endif

if (ix_slave == lord%n_slave) then
  i1 = ubound(lord%rf%steps, 1)
else
  i1 = ele_rf_step_index(-1.0_rp, ele%s - lord%s_start, lord)
endif

ele%value(E_tot$) = lord%rf%steps(i1)%E_tot0
ele%value(p0c$) = lord%rf%steps(i1)%p0c

t = 0
s_now = ele%s_start - lord%s_start
do ix_step = i0, i1
  step => lord%rf%steps(ix_step)
  if (ix_step == i1) then
    s_end = ele%s - lord%s_start
  else
    s_end = step%s 
  endif
  beta = step%p0c / step%E_tot0
  t = t + (s_end - s_now) / (c_light * beta)
  s_now = s_end
enddo

ele%ref_time = ele%value(ref_time_start$) + t
ele%value(delta_ref_time$) = t

end subroutine this_super_slave_rf_setup

end subroutine lcavity_rf_step_setup
