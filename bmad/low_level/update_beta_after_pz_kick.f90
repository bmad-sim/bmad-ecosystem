!+
! Subroutine update_beta_after_pz_kick (orbit, pz_old)
!
! Routine to make orbit%beta and orbit%vec(5) consistent with orbit%vec(6) after a kick has changed
! orbit%vec(6) from pz_old to its present value. The particle time, orbit%t, is left unchanged. This is
! for kicks like CSR, space charge and wakefields that are applied at a point and change only the momentum.
!
! orbit%beta and orbit%vec(5) are scaled by beta_new/beta_old = 1 + d where d is computed from the change
! in orbit%vec(6) alone, without cancellation:
!   eps = (pz_new - pz_old) / (1 + pz_old)                 ! Relative momentum change.
!   g   = eps * (2 + eps)                                  ! (pc_new^2 - pc_old^2) / pc_old^2
!   s   = E_new / E_old = sqrt(1 + g * (pc_old/E_old)^2)
!   d   = g * (mc^2/E_old)^2 / (s * (1 + eps + s))
! The resulting orbit%vec(5) is correctly rounded and a particle that was not kicked is left bit-for-bit
! unchanged. Recomputing beta from orbit%vec(6) and scaling orbit%vec(5) by the ratio of two independently
! rounded betas would instead shift z by a few ulps, differently on different platforms, even with no kick.
!
! A particle whose momentum is zero or negative after the kick is marked as lost_pz$.
!
! This routine is thread safe.
!
! Input:
!   orbit     -- coord_struct: Particle after the kick.
!   pz_old    -- real(rp): orbit%vec(6) before the kick.
!
! Output:
!   orbit     -- coord_struct: Particle with %beta and %vec(5) updated and %state set to lost_pz$ if needed.
!-

subroutine update_beta_after_pz_kick (orbit, pz_old)

use bmad_routine_interface, except_dummy => update_beta_after_pz_kick

implicit none

type (coord_struct) orbit
real(rp) pz_old, eps, g, s, d, mc2, pc_old, e2_old

!

if (orbit%state /= alive$ .or. orbit%beta == 0) return
if (orbit%vec(6) == pz_old) return

if (orbit%vec(6) <= -1) then
  orbit%state = lost_pz$
  return
endif

mc2 = mass_of(orbit%species)
pc_old = orbit%p0c * (1 + pz_old)
e2_old = pc_old**2 + mc2**2
eps = (orbit%vec(6) - pz_old) / (1 + pz_old)
g = eps * (2 + eps)
s = sqrt(1 + g * pc_old**2 / e2_old)
d = g * (mc2**2 / e2_old) / (s * (1 + eps + s))

orbit%vec(5) = orbit%vec(5) + orbit%vec(5) * d
orbit%beta   = orbit%beta + orbit%beta * d

end subroutine update_beta_after_pz_kick
