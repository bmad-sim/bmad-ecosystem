!+
! Function ele_rf_step_index(E_ref, s_rel, ele) result (ix_step)
!
! Routine to return the step index in the ele%rf%steps(:) array at a particular s-position or referece energy.
!
! E_ref is used in the computation instead of s_rel since s_rel is ambiguous if
! s_rel corresponds to a slice boundary.
!
! When s_rel must be used, s_rel can have round-off error since it is generally computed by subtracting two
! s-positions. To prevent RF kicks from being missed, a point within bmad_com%significant_length of
! the first kick is considered to be before the kick and a point within bmad_com%significant_length of
! any other kick, or of the exit end, is considered to be after the kick.
!
! Input:
!   E_ref         -- real(rp): Reference energy of step. If negative, ignore and use s_rel.
!   s_rel         -- real(rp): S-position relative to the beginning of the element
!   ele           -- real(rp): RF cavity.
!
! Output:
!   ix_step       -- integer: Corresponding index in the ele%rf%steps(:) array.
!-

function ele_rf_step_index(E_ref, s_rel, ele) result (ix_step)

use bmad_routine_interface, dummy => ele_rf_step_index

implicit none

type (ele_struct) :: ele
real(rp) E_ref, dE, s_rel, s_act, s_tol
integer ix_step, n_step
character(*), parameter :: r_name = 'ele_rf_step_index'

!

ix_step = -1

if (.not. associated(ele%rf)) then
  call out_io(s_error$, r_name, 'MISSING RF STEP BOOKKEEPING PARAMETERS. PLEASE REPORT THIS! FOR ELEMENT ' // ele_full_name(ele))
  return
endif

n_step = ubound(ele%rf%steps, 1) - 1  ! Number of slices
dE = ele%value(E_tot$) - ele%value(E_tot_start$)

! dE == 0 case. Must use s_rel in this case.

if (dE == 0 .or. E_ref < 0) then
  if (ele%rf%ds_step == 0) then   ! That is, L_active = 0
    s_tol = min(bmad_com%significant_length, 0.1_rp * abs(ele%value(l$)))
    if (s_rel < ele%value(l$) - s_tol) then
      ix_step = 0
    else
      ix_step = n_step + 1
    endif
  else
    s_tol = min(bmad_com%significant_length, 0.1_rp * ele%rf%ds_step)
    s_act = s_rel - 0.5_rp * (ele%value(l$) - ele%value(l_active$))  ! Position relative to the first kick.
    if (s_act <= s_tol) then
      ix_step = 0
    else
      ix_step = min(int((s_act + s_tol) / ele%rf%ds_step), n_step) + 1
    endif
  endif

  return
endif

! dE /= 0 case.
! Remember: The zeroth and Nth steps have half the energy change as the steps in between.

ix_step = nint(2.0_rp * n_step * (E_ref - ele%value(E_tot_start$)) / dE)
if (ix_step == 2*n_step) then
  ix_step = n_step + 1
elseif (ix_step > 0) then
  ix_step = (ix_step + 1) / 2
endif

! Sanity check

if (ix_step < 0 .or. ix_step > n_step+1) then
  call out_io(s_error$, r_name, 'RF STEP INDEX BOOKKEEPING FAILURE. PLEASE REPORT THIS!  FOR ELEMENT ' // ele_full_name(ele))
  return
endif

if (abs(E_ref - ele%rf%steps(ix_step)%E_tot0) > 1.0e-10 * (ele%value(E_tot$) + ele%value(E_tot_start$))) then
  call out_io(s_error$, r_name, 'RF STEP ENERGY BOOKKEEPING FAILURE. PLEASE REPORT THIS!  FOR ELEMENT ' // ele_full_name(ele))
  return
endif

end function ele_rf_step_index
