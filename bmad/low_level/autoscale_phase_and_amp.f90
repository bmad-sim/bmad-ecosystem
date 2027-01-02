!+
! Module autoscale_phase_and_amp_priv
!
! Private module used to pass state to the pz_calc / pz_calc_zbrent callbacks (used by
! autoscale_phase_and_amp) without host association, which would force a stack trampoline and an
! executable stack.
!-

module autoscale_phase_and_amp_priv

use bmad_interface

implicit none

private
public pz_calc, pz_calc_zbrent
public pza_ele_ptr, pza_param_ptr, pza_pz_target_ptr, pza_is_lost_ptr, pza_n_call_ptr

type (ele_struct), pointer :: pza_ele_ptr
type (lat_param_struct), pointer :: pza_param_ptr
real(rp), pointer :: pza_pz_target_ptr
logical, pointer :: pza_is_lost_ptr
integer, pointer :: pza_n_call_ptr
!$OMP THREADPRIVATE(pza_ele_ptr, pza_param_ptr, pza_pz_target_ptr, pza_is_lost_ptr, pza_n_call_ptr)

contains

!----------------------------------------------------------------
! Made a module procedure (not nested) to avoid a stack trampoline.

function pz_calc (phi_auto, err_flag) result (pz)

implicit none

type (coord_struct) start_orb, end_orb
real(rp), intent(in) :: phi_auto
real(rp) pz
logical err_flag

! 


time_runge_kutta_com%print_too_many_step_err = .false.
pza_ele_ptr%value(phi0_autoscale$) = phi_auto
call attribute_bookkeeper(pza_ele_ptr, .true.)
if (pza_ele_ptr%tracking_method == linear$) call make_mat6(pza_ele_ptr, pza_param_ptr)

call init_coord (start_orb, ele = pza_ele_ptr, element_end = upstream_end$)
call track1 (start_orb, pza_ele_ptr, pza_param_ptr, end_orb, err_flag = err_flag, ignore_radiation = .true.)
time_runge_kutta_com%print_too_many_step_err = .true.

pz = end_orb%vec(6) - pza_pz_target_ptr
pza_is_lost_ptr = .not. particle_is_moving_forward(end_orb)
if (pza_is_lost_ptr) pz = -2

pza_n_call_ptr = pza_n_call_ptr + 1

end function pz_calc

!----------------------------------------------------------------
! Made a module procedure (not nested) to avoid a stack trampoline.

function pz_calc_zbrent (phi_auto, status) result (pz)

implicit none

real(rp), intent(in) :: phi_auto
real(rp) pz
integer status
logical err_flag

! brent finds minima so need to flip the final energy

pz = pz_calc(phi_auto, err_flag)

end function pz_calc_zbrent

end module autoscale_phase_and_amp_priv

!----------------------------------------------------------------
!----------------------------------------------------------------
!----------------------------------------------------------------

!+
! Subroutine autoscale_phase_and_amp(ele, param, err_flag, scale_amp, scale_phase, call_bookkeeper)
!
! Routine to set the phase offset and amplitude scale of the accelerating field if
! this field is defined. This routine works on lcavity, rfcavity and e_gun elements.
!
! For e_gun elements there is no phase to calculate if the rf_frequency is zero.
!
! The "phase offset" is an addititive constant added to the RF phase so that ele%value(phi0$)
! is truely relative to the max accelerating phase for lcavities and relative to the accelerating
! zero crossing for rfcavities.
!
! The "amplitude scale" is a scaling factor for ele%value(voltage$) and ele%value(gradient$) so 
! that these quantities are reflect the actual on creast acceleration in volts and volts/meter.
!
! The amplitude scaling is done based upon the setting of:
!   Use the scale_amp arg if present.
!   If scale_amp arg is not present: Use ele%value(autoscale_amplitude$)
! A similar procedure is used for phase scaling.
!
! All calculations are done with a particle with the energy of the reference particle and 
! with z = 0.
!
! First: With the phase set for maximum acceleration, set the field_scale for the
! correct change in energy:
!     dE = ele%value(gradient$) * ele%value(l$) for lcavity elements.
!        = ele%value(voltage$)                  for rfcavity elements.
!
! Second:
! If the element is an lcavity then the RF phase is set for maximum acceleration.
! If the element is an rfcavity then the RF phase is set for zero acceleration and
! dE/dz will be negative (particles with z > 0 will be deaccelerated).
!
! Note: If |dE| is too small, this routine cannot scale and will do nothing.
!
! Tolerances use by the calculation are set by:
!   bmad_com        -- bmad_common_struct: Global parameters used by Bmad.
!     %autoscale_amp_abs_tol      -- Absolute amplitude tolerance. Default is 0.1 eV.
!     %autoscale_amp_rel_tol      -- Relative amplitude tolerance. Default is 1d-6.
!     %autoscale_phase_tol        -- Absolute phase tolerance. Default is 1d-5 rad/2pi.
!     %rf_phase_below_transition_ref -- Use phi0 = 0.5 as reference phase instead of 0?
!
! Input:
!   ele             -- ele_struct: RF element or e_gun.
!   param           -- lat_param_struct: lattice parameters
!   scale_amp       -- Logical, optional: Scale the amplitude? See above.
!   scale_phase     -- Logical, optional: Scale the phase? See above.
!   call_bookkeeper -- Logical, optional: Call lattice_bookkeeper at end? Default is True.
!
! Output:
!   ele      -- ele_struct: element with phase and amplitude adjusted. 
!   err_flag -- Logical, Set true if there is an error. False otherwise.
!-

subroutine autoscale_phase_and_amp(ele, param, err_flag, scale_phase, scale_amp, call_bookkeeper)

use super_recipes_mod, only: super_zbrent
use bmad_interface, dummy => autoscale_phase_and_amp
use autoscale_phase_and_amp_priv

implicit none

type (ele_struct), target :: ele
type (lat_param_struct), target :: param
type (coord_struct) orbit0
type (em_field_struct) field1, field2
integer, parameter :: n_sample = 16

real(rp) pz, phi, phi0, pz_max, phi_max, e_tot, scale_correct, dE_peak_wanted, dE_cut, pauto
real(rp) dphi, e_tot_start, pz_plus, pz_minus, b, c, phi_tol, scale_tol, phi_max_old
real(rp) value_saved(num_ele_attrib$), phi0_autoscale_original, pz_arr(0:n_sample-1), pz_max1, pz_max2
real(rp) dE_max1, dE_max2, integral, int_tot, int_old, s, dE_wanted
real(rp), target :: pz_target

integer i, j, tracking_method_saved, num_times_lost, i_max1, i_max2
integer n_pts, n_pts_tot, n_loop, n_loop_max, status, sign_of_dE, tm
integer, target :: n_call ! Used for debugging.

logical, target :: is_lost
logical step_up_seen, err_flag, do_scale_phase, do_scale_amp, phase_scale_good, amp_scale_good
logical, optional :: scale_phase, scale_amp, call_bookkeeper
logical :: debug = .false.

character(*), parameter :: r_name = 'autoscale_phase_and_amp'

! Check if auto scale is needed.

err_flag = .false.
if (.not. ele%is_on) return

pz_target = 0     ! Used with super_zbrent

! Set state for the pz_calc / pz_calc_zbrent callbacks (see module autoscale_phase_and_amp_priv).
pza_ele_ptr => ele
pza_param_ptr => param
pza_pz_target_ptr => pz_target
pza_is_lost_ptr => is_lost
pza_n_call_ptr => n_call
do_scale_phase = logic_option(is_true(ele%value(autoscale_phase$)), scale_phase)
do_scale_amp   = logic_option(is_true(ele%value(autoscale_amplitude$)), scale_amp)

if (ele%key == e_gun$ .and. ele%value(rf_frequency$) == 0) then
  do_scale_phase = .false.
endif

if (.not. do_scale_phase .and. .not. do_scale_amp) return

! Init.
! Note: phi0_autoscale is set in neg_pz_calc

! Autoscaling with linear tracking does not make sense so just do nothing.

tm = ele%tracking_method
if (tm == mad$) return
if (tm == linear$) return

! bmad_standard tracking does not need autoscale.
! Zero length rfcavity elements use bmad_standard tracking

if (tm == bmad_standard$ .or. (ele%key == rfcavity$ .and. ele%value(l$) == 0 .and. (tm == runge_kutta$ .or. &
          tm == fixed_step_runge_kutta$ .or. tm == time_runge_kutta$ .or. tm == fixed_step_time_runge_kutta$))) then
  ele%value(phi0_autoscale$) = 0
  return
endif

phi0_autoscale_original = ele%value(phi0_autoscale$)

! Compute Energy gain at peak (zero phase)

select case (ele%key)
case (rfcavity$)
  dE_peak_wanted = ele%value(voltage$)
  e_tot_start = ele%value(e_tot$)
case (lcavity$)
  dE_peak_wanted = ele%value(gradient$) * ele%value(l$)
  e_tot_start = ele%value(e_tot_start$)
case (e_gun$)
  dE_peak_wanted = ele%value(gradient$) * ele%value(l$)
  e_tot_start = ele%value(e_tot_ref_init$)
case default
  call out_io (s_fatal$, r_name, 'CONFUSED ELEMENT TYPE!')
  if (global_com%exit_on_error) call err_exit ! exit on error.
  return
end select

sign_of_dE = sign_of(dE_peak_wanted)

! At low energies scaling to max deceleration gives different results from scaling to max acceleration.

dE_wanted = dE_peak_wanted * cos(twopi*ele%value(phi0$))
if (dE_wanted < -0.8_rp * abs(dE_peak_wanted)) then
  dE_peak_wanted = -abs(dE_peak_wanted)
  sign_of_dE = -1
endif

! Auto scale amplitude when dE_peak_wanted is zero or very small is not possible.
! Therefore if dE_peak_wanted is less than dE_cut then do nothing.

! scale_tol is the tolerance for scale_correct.
! scale_tol = E_tol / dE_peak_wanted corresponds to a tolerance in dE_peak_wanted of E_tol. 

if (do_scale_amp) then
  dE_cut = 10 ! eV
  if (abs(dE_peak_wanted) < dE_cut) then
    call out_io (s_warn$, r_name, 'No autoscaling will be performed for: ' // ele_full_name(ele) // &
                          ' since the voltage is below ' // real_str(dE_cut, n_decimal = 1) // ' eV.')
    return
  endif
  scale_tol = max(bmad_com%autoscale_amp_rel_tol, bmad_com%autoscale_amp_abs_tol / abs(dE_peak_wanted))
else
  if (dE_peak_wanted == 0) sign_of_dE = 1    ! Assume want accelerating.
  scale_tol = 1
endif

if (ele%value(field_autoscale$) == 0) then
  ! Cannot autophase if not allowed to make the ele%value(field_autoscale$) non-zero.
  if (.not. do_scale_amp) then
    call out_io (s_fatal$, &
            r_name, 'CANNOT AUTO PHASE IF NOT ALLOWED TO MAKE THE FIELD_SCALE NON-ZERO FOR: ' // ele_full_name(ele))
    if (global_com%exit_on_error) call err_exit ! exit on error.
    return 
  endif
  ele%value(field_autoscale$) = 1.0_rp  ! Initial guess.
endif

! scale_correct is the correction factor applied to ele%value(field_autoscale$) on each iteration:
!  ele%value(field_autoscale$)(new) = ele%value(field_autoscale$)(old) * scale_correct

phi_tol = bmad_com%autoscale_phase_tol

!------------------------------------------------------
! zero frequency e_gun

if (ele%key == e_gun$ .and. ele%value(rf_frequency$) == 0) then
  tracking_method_saved = ele%tracking_method
  if (ele%tracking_method == taylor$) ele%tracking_method = symp_lie_ptc$
  if (ele%tracking_method == bmad_standard$) ele%tracking_method = time_runge_kutta$
  value_saved = ele%value

  pz_max = pz_calc(0.0_rp, err_flag)
  if (err_flag) return
  if (is_lost) ele%value(field_autoscale$) = -ele%value(field_autoscale$) ! Maybe field in wrong direction?

  do i = 1, 100
    pz_max = pz_calc(0.0_rp, err_flag)
    if (err_flag) return
    scale_correct = dE_peak_wanted / dE_particle(pz_max)
    if (abs(scale_correct) > 1000) scale_correct = scale_correct / 10
    if (abs(scale_correct) > 1000) scale_correct = sign(1000.0_rp, scale_correct)
    ele%value(field_autoscale$) = ele%value(field_autoscale$) * scale_correct
    if (abs(scale_correct - 1) < scale_tol) exit
  enddo

  if (i == 101) then
    call out_io (s_fatal$, r_name, 'CANNOT FIND CORRECT AMPLITUDE SCALE FOR: ' // ele_full_name(ele))
    if (global_com%exit_on_error) call err_exit ! exit on error.
  endif

  ele%tracking_method = tracking_method_saved
  ele%value = value_saved

  if (logic_option(.true., call_bookkeeper) .and. ele%ix_ele > 0) call lattice_bookkeeper(ele%branch%lat)
  return
endif

!------------------------------------------------------
! Set error fields to zero

value_saved = ele%value
ele%value(phi0$) = 0
ele%value(phi0_multipass$) = 0
if (ele%key == lcavity$) then
  ele%value(gradient_err$) = 0
  ele%value(phi0_err$) = 0
endif

tracking_method_saved = ele%tracking_method

if (ele%tracking_method == taylor$) ele%tracking_method = symp_lie_ptc$

if (ele%tracking_method == bmad_standard$) then
  if (ele%key == e_gun$) then
    ele%tracking_method = time_runge_kutta$
  else
    ele%tracking_method = runge_kutta$
  endif
endif

phi_max = ele%value(phi0_autoscale$)   ! Init guess
if (ele%key == rfcavity$) phi_max = ele%value(phi0_max$)

phi_max_old = 100 ! Number far from unity

! See if ele%value(phi0_autoscale$) and ele%value(field_autoscale$) are already set correctly.
! If so we can quit.

phase_scale_good = .true.
amp_scale_good = .true. 

pz_max = pz_calc(phi_max, err_flag)
if (err_flag) return

if (.not. is_lost) then
  if (do_scale_phase) then
    pz_plus  = pz_calc(phi_max + 2 * phi_tol, err_flag); if (err_flag) return
    pz_minus = pz_calc(phi_max - 2 * phi_tol, err_flag); if (err_flag) return
    phase_scale_good = (pz_max >= pz_plus .and. pz_max >= pz_minus)
  endif

  if (do_scale_amp) then
    scale_correct = dE_peak_wanted / dE_particle(pz_max) 
    amp_scale_good = (abs(scale_correct - 1) < 2 * scale_tol)
  endif

  if (phase_scale_good .and. amp_scale_good) then
    ele%value(phi0_autoscale$) = phi0_autoscale_original
    call cleanup_this()
    return
  endif
endif

! The ele%value(field_autoscale$) may be orders of magnitude off so do an initial guess
! based upon the integral of abs(voltage) through the element.

if (do_scale_amp .and. ele%value(l$) /= 0) then
  n_pts = 1
  int_tot = 0
  n_pts_tot = 0

  do 
    integral = 0
    do i = 1, n_pts
      s = ele%value(l$) * (2*i - 1.0) / (2*n_pts)
      ! Sample field at two phases and take the max. This is crude but effective.
      ele%value(phi0_autoscale$) = 0
      call em_field_calc (ele, param, s, orbit0, .true., field1)
      ele%value(phi0_autoscale$) = pi/2
      call em_field_calc (ele, param, s, orbit0, .true., field2)
      integral = integral + max(abs(field1%e(3)), abs(field2%e(3))) * ele%value(l$) / n_pts
    enddo

    n_pts_tot = n_pts_tot + n_pts
    int_old = int_tot
    int_tot = ((n_pts_tot - n_pts) * int_tot + n_pts * integral) / n_pts_tot
    if (n_pts_tot > 16) then
      if (int_tot == 0 .and. int_old == 0) then
        call out_io (s_error$, r_name, 'FIELD IS ZERO FOR: ' // ele_full_name(ele)) 
        call cleanup_this()
        return
      endif

      if (abs(int_tot - int_old) <= 0.2 * (int_tot + int_old)) then
        ele%value(field_autoscale$) = ele%value(field_autoscale$) * abs(dE_peak_wanted) / integral
        exit
      endif
    endif

    n_pts = 2 * n_pts

  enddo
endif

! OK so the input ele%value(phi0_autoscale$) or ele%value(field_autoscale$) are not set correctly...
! First choose a starting phi_max by finding an approximate phase for max acceleration.
! We start by testing n_sample phases.
! pz_max1 gives the maximal acceleration. pz_max2 gives the second largest.

pz_arr(0) = pz_max
dphi = 1.0_rp / n_sample

do i = 1, n_sample - 1
  pz_arr(i) = pz_calc(phi_max + i*dphi, err_flag); if (err_flag) return
enddo

i_max1 = maxloc(sign_of_dE*pz_arr, 1) - 1
pz_max1 = pz_arr(i_max1)
dE_max1 = dE_particle(pz_max1)

pz_arr(i_max1) = -sign_of_dE  ! To find next max
i_max2 = maxloc(sign_of_dE*pz_arr, 1) - 1
pz_max2 = pz_arr(i_max2)
dE_max2 = dE_particle(pz_max2)

! If we do not have any phase that shows acceleration this generally means that the
! initial particle energy is low and the ele%value(field_autoscale$) is much to large.

if (sign_of_dE*dE_max1 <= 0) then
  call out_io (s_error$, r_name, 'CANNOT FIND ACCELERATING PHASE REGION FOR: ' // ele_full_name(ele))
  err_flag = .true.
  return
endif

! If dE_max1 is large compared to dE_max2 then just use the dE_max1 phase. 
! Otherwise take half way between dE_max1 and dE_max2 phases.

if (2*abs(dE_max2) < abs(dE_max1)) then  ! Just use dE_max1 point
  phi_max = phi_max + dphi * i_max1
  pz_max = pz_max1
! wrap around case when i_max1 = 0 and i_max2 = n_sample-1 or vice versa.
elseif (2*abs(i_max1 - i_max2) > n_sample) then   
  phi_max = phi_max + dphi * (i_max1 + i_max2 - n_sample) / 2.0
  pz_max = pz_calc(phi_max, err_flag); if (err_flag) return
else
  phi_max = phi_max + dphi * (i_max1 + i_max2) / 2.0
  pz_max = pz_calc(phi_max, err_flag); if (err_flag) return
endif

! Now adjust ele%value(field_autoscale$) for the correct acceleration at the phase for maximum acceleration. 

n_call = 0  ! For debug purposes.
n_loop_max = 10000
num_times_lost = 0
dphi = 0.05

if (debug) print *, '------------------------------------------'
if (debug) print *, 'TOL: ', scale_tol, phi_tol

main_loop: do n_loop = 1, n_loop_max

  ! Find approximately the phase for maximum acceleration.
  ! First go in +phi direction until pz decreases.

  step_up_seen = .false.

  do i = 1, 100
    phi = phi_max + dphi
    pz = pz_calc(phi, err_flag); if (err_flag) return
    if (debug) print *, 'FWD:', i, trim(ele%name), '  ', phi, pz

    if (is_lost) then
      do j = -19, 20
        if (debug) print *, j, phi_max+j/40.0, pz_calc(phi_max + j / 40.0, err_flag)
      enddo
      call out_io (s_error$, r_name, 'CANNOT STABLY TRACK PARTICLE FOR ELEMENT: ' // ele_full_name(ele))
      err_flag = .true.
      return
    endif

    if (sign_of_dE*pz < sign_of_dE*pz_max) then
      pz_plus = pz
      exit
    endif

    pz_minus = pz_max
    pz_max = pz
    phi_max = phi
    step_up_seen = .true.
  enddo

  ! If needed: Now go in -phi direction until pz decreases

  if (.not. step_up_seen) then
    do
      phi = phi_max - dphi
      pz = pz_calc(phi, err_flag); if (err_flag) return
      if (debug) print *, 'REV:', i, trim(ele%name), '  ', phi, pz
      if (sign_of_dE*pz < sign_of_dE*pz_max) then
        pz_minus = pz
        exit
      endif
      pz_plus = pz_max
      pz_max = pz
      phi_max = phi
    enddo
  endif

  ! Quadradic interpolation to get the maximum phase.
  ! Formula: pz = a + b*dt + c*dt^2 where dt = (phi-phi_max) / dphi

  b = (pz_plus - pz_minus) / 2
  c = pz_plus - pz_max - b

  phi_max = phi_max - b * dphi / (2 * c)
  pz_max = pz_calc(phi_max, err_flag); if (err_flag) return

  if (debug) print '(a, 3es18.10, f10.6)', 'MAX:', phi_max, pz_max, ele%value(field_autoscale$), dphi

  ! Now scale ele%value(field_autoscale$)
  ! scale_correct = dE(design) / dE (from tracking)
  ! Can overshoot so if scale_correct is too large then scale back by a factor of 10

  if (do_scale_amp) then
    scale_correct = dE_peak_wanted / dE_particle(pz_max)
    if (scale_correct > 1000) scale_correct = max(1000.0_rp, scale_correct / 10)
    ele%value(field_autoscale$) = ele%value(field_autoscale$) * scale_correct
  else
    scale_correct = 1
  endif

  if (debug) print '(a, i5, 2es12.3)', 'TEST:', n_loop, abs(scale_correct - 1), abs(phi_max-phi_max_old) 

  if (abs(scale_correct - 1) < scale_tol .and. abs(phi_max-phi_max_old) < phi_tol) exit
  phi_max_old = phi_max

  dphi = 0.05
  if (abs(scale_correct - 1) < 0.1) dphi = max(phi_tol, 0.1*sqrt(2*abs(scale_correct - 1))/twopi)

  if (do_scale_phase) then
    pz_max = pz_calc(phi_max, err_flag); if (err_flag) return
  endif

  if (n_loop == n_loop_max) then
    call out_io (s_warn$, r_name, 'AUTO SCALING NOT CONVERGING FOR ELEMENT: ' // ele_full_name(ele))
  endif

enddo main_loop

! For an rfcavity find the zero crossing with negative slope which is about 90deg away from max acceleration.

if (ele%key == rfcavity$) then
  value_saved(phi0_max$) = ele%value(phi0_autoscale$)  ! Save for use with OPAL
  if (do_scale_phase) then
    dphi = 0.1
    if (bmad_com%rf_phase_below_transition_ref) dphi = -dphi

    phi_max = phi_max - dphi
    do
      phi = phi_max - dphi
      pz = pz_calc(phi, err_flag); if (err_flag) return
      if (pz < 0) exit
      phi_max = phi
    enddo

    ele%value(phi0_autoscale$) = modulo2(super_zbrent(pz_calc_zbrent, phi_max-dphi, phi_max, &
                                                                1e-15_rp, 1d-9, status), 0.5_rp)
  endif
endif

! For an lcavity find the phase at which the energy change matches the reference energy change
! and set phi0_autoscale appropriately. Since this can be inaccurate when phi0 is near 0 or 0.5,
! Interpolate

if (ele%key == lcavity$ .and. do_scale_phase) then
  phi0 = value_saved(phi0$)
  pauto = ele%value(phi0_autoscale$)
  if (abs(modulo2(phi0, 0.5_rp)) < 0.01) then
    phi_max = modulo2(phi0, 0.5_rp)
    ele%value(phi0_autoscale$) = ((0.01_rp + phi_max) * this_phi0_auto(0.01_rp, pauto, ele) + (0.01_rp - phi_max) * this_phi0_auto(-0.01_rp, pauto, ele)) / 0.02_rp
  elseif (abs(modulo2(phi0+0.5_rp, 0.5_rp)) < 0.01) then
    phi_max = modulo2(phi0+0.5_rp, 0.5_rp)
    ele%value(phi0_autoscale$) = ((0.01_rp + phi_max) * this_phi0_auto(0.51_rp, pauto, ele) + (0.01_rp - phi_max) * this_phi0_auto(0.49_rp, pauto, ele)) / 0.02_rp
  else
    ele%value(phi0_autoscale$) = this_phi0_auto(phi0, pauto, ele)
  endif
endif

! Cleanup

call cleanup_this()

if (associated (ele%branch)) then
  if (do_scale_amp)   call set_flags_for_changed_attribute (ele, ele%value(field_autoscale$))
  if (do_scale_phase) call set_flags_for_changed_attribute (ele, ele%value(phi0_autoscale$))
endif

if (logic_option(.true., call_bookkeeper) .and. ele%ix_ele > 0) call lattice_bookkeeper(ele%branch%lat)

!------------------------------------
contains

subroutine cleanup_this ()

value_saved(field_autoscale$) = ele%value(field_autoscale$) 
value_saved(phi0_autoscale$) = ele%value(phi0_autoscale$)

ele%value = value_saved
if (.not. do_scale_phase) ele%value(phi0_autoscale$) = phi0_autoscale_original

ele%tracking_method = tracking_method_saved

end subroutine cleanup_this

!----------------------------------------------------------------
! contains

function this_phi0_auto(phi0, phi_auto_start, ele) result (phi0_auto)

type (ele_struct) ele
real(rp) phi0, phi0_auto
real(rp) phi1, phi2, pz1, pz2, phi_auto_start, dE_target, pzt
integer i, dir

!

phi0_auto = 0
ele%value(phi0$) = phi0
dE_target = ele%value(voltage$) * cos(twopi*phi0)
pz_target = (dpc_given_dE(ele%value(p0c_start$), mass_of(ele%ref_species), dE_target) + ele%value(p0c_start$)) / ele%value(p0c$) - 1.0_rp 
pzt = pz_target  ! For debugging.

dphi = 0.005_rp
phi1 = phi_auto_start - dphi
phi2 = phi_auto_start + dphi
pz1 = pz_calc(phi1, err_flag); if (err_flag) return
pz2 = pz_calc(phi2, err_flag); if (err_flag) return
dir = 0

do i = 1, 200
  if (pz1*pz2 < 0) exit
  if (abs(pz1) < abs(pz2)) then
    phi1 = phi1 - dphi
    pz1 = pz_calc(phi1, err_flag); if (err_flag) return
    dir = -1
  else
    phi2 = phi2 + dphi
    pz2 = pz_calc(phi2, err_flag); if (err_flag) return
    dir = +1
  endif

  if (i == 200) then
    call out_io (s_error$, r_name, 'CANNOT FIND ACCEPTABLE PHI0_AUTOSCALE FOR: ' // ele_full_name(ele))
    err_flag = .true.
    return
  endif
enddo

select case (dir)
case (-1);   phi0_auto = modulo2(super_zbrent(pz_calc_zbrent, phi1, phi1+dphi, 1e-15_rp, 1d-9, status), 0.5_rp)
case ( 0);   phi0_auto = modulo2(super_zbrent(pz_calc_zbrent, phi1, phi2, 1e-15_rp, 1d-9, status), 0.5_rp)
case (+1);   phi0_auto = modulo2(super_zbrent(pz_calc_zbrent, phi2-dphi, phi2, 1e-15_rp, 1d-9, status), 0.5_rp)
end select

end function this_phi0_auto

!----------------------------------------------------------------
! contains


!------------------------------------
! contains
! Function returns the energy gain of a particle given final pz

function dE_particle(pz) result (de)

real(rp) pz, e_tot, de

!

if (pz < -1) then
  e_tot = -1  ! If particle has been lost.
else
  call convert_pc_to ((1 + pz) * ele%value(p0c$), ele%ref_species, e_tot = e_tot)
endif

de = e_tot - e_tot_start

end function dE_particle

!----------------------------------------------------------------
! contains


end subroutine autoscale_phase_and_amp
