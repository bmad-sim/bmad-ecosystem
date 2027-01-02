!+
! Function ele_rf_step_index(E_ref, s_rel, ele) result (ix_step)
!
! Routine to return the step index in the ele%rf%steps(:) array at a particular s-position or referece energy.
!
! There is an RF kick at the end of a step so, at a kick point, the step index is ambiguous if only s_rel is used.
! E_ref is used to resolve this. If E_ref is not used:
!   * A point at a super_slave boundary, where there are two kicks, is taken to be in the zero length step in between.
!   * A point at the first kick is taken to be before the kick.
!   * A point at any other kick is taken to be after the kick.
! s_rel is generally calculated by subtracting two s-positions so a tolerance is used for the comparison.
!
! Input:
!   E_ref         -- real(rp): Reference energy of step. If negative, only use s_rel.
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
real(rp) E_ref, s_rel, s_tol, dE, dE_min
integer ix_step, n_step, i, i0, i1
character(*), parameter :: r_name = 'ele_rf_step_index'

!

ix_step = -1

if (.not. associated(ele%rf)) then
  call out_io(s_error$, r_name, 'MISSING RF STEP BOOKKEEPING PARAMETERS. PLEASE REPORT THIS! FOR ELEMENT ' // ele_full_name(ele))
  return
endif

n_step = ubound(ele%rf%steps, 1) - 1  ! Step #(n_step) has the last kick.

s_tol = min(bmad_com%significant_length, 0.1_rp * abs(ele%value(l$)))
if (ele%rf%ds_step > 0) s_tol = min(s_tol, 0.1_rp * ele%rf%ds_step)

! Find the step using s_rel.

if (s_rel <= ele%rf%steps(0)%s + s_tol) then
  ix_step = 0

elseif (s_rel >= ele%rf%steps(n_step)%s - s_tol) then
  ix_step = n_step + 1

else
  ! Binary search: The kick of step i0 is before s_rel and the kick of step i1 is after s_rel.
  i0 = 0
  i1 = n_step
  do
    if (i1 == i0 + 1) exit
    i = (i0 + i1) / 2
    if (s_rel >= ele%rf%steps(i)%s - s_tol) then
      i0 = i
    else
      i1 = i
    endif
  enddo

  ix_step = i1
  ! At a super_slave boundary?
  if (ele%rf%steps(i0)%s == ele%rf%steps(i0)%s0 .and. abs(s_rel - ele%rf%steps(i0)%s) <= s_tol) ix_step = i0
endif

if (E_ref < 0) return

! Use the reference energy to choose between the steps on either side of a kick.
! If L_active is zero, all of the kicks are at the same place and there is only before and after the kicks.

i0 = ix_step

if (ele%rf%ds_step == 0) then
  if (abs(E_ref - ele%rf%steps(0)%E_tot0) < abs(E_ref - ele%rf%steps(n_step+1)%E_tot0)) ix_step = 0
  if (abs(E_ref - ele%rf%steps(0)%E_tot0) > abs(E_ref - ele%rf%steps(n_step+1)%E_tot0)) ix_step = n_step + 1

else
  dE_min = abs(E_ref - ele%rf%steps(i0)%E_tot0)
  do i = max(0, i0-1), min(n_step+1, i0+1)
    dE = abs(E_ref - ele%rf%steps(i)%E_tot0)
    if (dE >= dE_min) cycle
    dE_min = dE
    ix_step = i
  enddo
endif

! Sanity check

if (abs(E_ref - ele%rf%steps(ix_step)%E_tot0) > 1.0e-10 * (ele%value(E_tot$) + ele%value(E_tot_start$))) then
  call out_io(s_error$, r_name, 'RF STEP ENERGY BOOKKEEPING FAILURE. PLEASE REPORT THIS!  FOR ELEMENT ' // ele_full_name(ele))
  return
endif

end function ele_rf_step_index
