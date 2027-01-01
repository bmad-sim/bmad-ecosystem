!+
! Module gen_gradients_mod
!
! Routines to evaluate the magnetic field B = (Bx,By,Bs), the vector potential
! A = (Ax,Ay,As), and the Jacobian dA(i,j) = dA_i/du_j (u = x,y,s) from a set of
! generalized-gradient (GG) derivative values, in a straight OR constant-curvature
! (g_ref = 1/rho) reference frame. The monomial coefficient table lives in
! gg_coef_table_mod and is ported from GeneralizedGradients.jl (issue #2086).
!
! The low-level kernel gg_field_potential_calc is decoupled from any lattice
! structure: it takes the GG values already interpolated to the evaluation
! s-plane. Higher-level routines (in em_field_calc, etc.) build that value array
! from a gen_gradients_struct map and call the kernel.
!-

module gen_gradients_mod

use gg_coef_table_mod

implicit none

! Index of gg_coef_table: the terms of (comp, kind, n, m) are gg_ix_term1(comp, kind, n, m) through
! gg_ix_term2(comp, kind, n, m) of the table, and there are none if gg_ix_term2 is less than gg_ix_term1.
! The table is sorted by comp, kind, n and m, so such a range has all the terms. If a table should ever come in
! another order, gg_table_is_indexed is False and gg_accumulate_coefs goes through the whole table.

integer, private, save :: gg_ix_term1(6, 3, 0:gg_coef_max_n$, 0:gg_coef_max_m$) = 1
integer, private, save :: gg_ix_term2(6, 3, 0:gg_coef_max_n$, 0:gg_coef_max_m$) = 0
logical, private, save :: gg_table_is_indexed = .false.
logical, private, save :: gg_index_initted = .false.

contains

!+
! Subroutine gg_field_potential_calc (g_ref, gval, x, y, calc_field, calc_potential, B, A, dA)
!
! Evaluate B, A, and dA at transverse position (x, y) from GG derivative values.
!
! Each table entry contributes  comp += coef * g_ref**k * x**p * y**q * G(kind,n,m)
! to output component `comp` (1=Bx 2=By 3=Bs 4=Ax 5=Ay 6=As). The (x,y) partials
! of A come from the monomial partials; the d/ds partial comes from bumping the GG
! derivative order (G(kind,n,m) -> G(kind,n,m+1)), so gval must be supplied up to
! order gg_coef_max_m$+1.
!
! Input:
!   g_ref           -- real(rp): Reference-frame curvature 1/rho (0 => straight).
!   gval(:,:,:)     -- real(rp): GG derivative values, indexed
!                         (kind = gg_a$/gg_b$/gg_bs$, n = 0:gg_coef_max_n$, m = 0:gg_coef_max_m$+1).
!                         Absent orders/harmonics are zero. For gg_bs$ use n = 0.
!   x, y            -- real(rp): Transverse position relative to the GG expansion axis.
!   calc_field      -- logical: Compute B?
!   calc_potential  -- logical: Compute A and dA?
!
! Output:
!   B(3)            -- real(rp): (Bx, By, Bs) if calc_field, else 0.
!   A(3)            -- real(rp): (Ax, Ay, As) if calc_potential, else 0.
!   dA(3,3)         -- real(rp): dA(i,j) = dA_i/du_j, (u1,u2,u3)=(x,y,s), if calc_potential, else 0.
!-

subroutine gg_field_potential_calc (g_ref, gval, x, y, calc_field, calc_potential, B, A, dA)

real(rp), intent(in) :: g_ref, x, y
real(rp), intent(in) :: gval(3, 0:gg_coef_max_n$, 0:gg_coef_max_m$+1)
logical, intent(in) :: calc_field, calc_potential
real(rp), intent(out) :: B(3), A(3), dA(3,3)

real(rp) :: kcoef(6, 0:gg_coef_max_pq$, 0:gg_coef_max_pq$)   ! (x,y) coef array per comp
real(rp) :: kbump(4:6, 0:gg_coef_max_pq$, 0:gg_coef_max_pq$) ! bumped-order coefs for dA/ds
real(rp) :: xp(0:gg_coef_max_pq$), yq(0:gg_coef_max_pq$)
real(rp) :: c, val, dvx, dvy
integer comp, i, j

!

B = 0; A = 0; dA = 0
if (.not. calc_field .and. .not. calc_potential) return

call gg_accumulate_coefs (g_ref, gval, calc_field, calc_potential, kcoef, kbump)

! Powers of x, y.

xp(0) = 1; yq(0) = 1
do i = 1, gg_coef_max_pq$
  xp(i) = xp(i-1) * x
  yq(i) = yq(i-1) * y
enddo

! Field: value only.

if (calc_field) then
  do comp = 1, 3
    val = 0
    do i = 0, gg_coef_max_pq$
      do j = 0, gg_coef_max_pq$
        if (kcoef(comp,i,j) /= 0) val = val + kcoef(comp,i,j) * xp(i) * yq(j)
      enddo
    enddo
    B(comp) = val
  enddo
endif

! Vector potential: value plus (x,y) partials from the same array, d/ds from bumped array.

if (calc_potential) then
  do comp = 4, 6
    val = 0; dvx = 0; dvy = 0
    do i = 0, gg_coef_max_pq$
      do j = 0, gg_coef_max_pq$
        c = kcoef(comp,i,j)
        if (c /= 0) then
          val = val + c * xp(i) * yq(j)
          if (i > 0) dvx = dvx + c * i * xp(i-1) * yq(j)
          if (j > 0) dvy = dvy + c * j * xp(i) * yq(j-1)
        endif
      enddo
    enddo
    A(comp-3) = val
    dA(comp-3, 1) = dvx
    dA(comp-3, 2) = dvy

    val = 0
    do i = 0, gg_coef_max_pq$
      do j = 0, gg_coef_max_pq$
        if (kbump(comp,i,j) /= 0) val = val + kbump(comp,i,j) * xp(i) * yq(j)
      enddo
    enddo
    dA(comp-3, 3) = val
  enddo
endif

end subroutine gg_field_potential_calc

!------------------------------------------------------------------------------------------
!------------------------------------------------------------------------------------------
!+
! Subroutine gg_accumulate_coefs (g_ref, gval, do_field, do_potential, kcoef, kbump)
!
! Accumulate the monomial (x,y) coefficient arrays for the field and/or vector potential from a
! set of GG derivative values. For output component comp (1=Bx 2=By 3=Bs 4=Ax 5=Ay 6=As):
!   comp-polynomial = Sum_{p,q} kcoef(comp,p,q) * x^p * y^q
! and, for the A components (4:6), kbump holds the same sum with GG orders bumped by one (used to
! form dA/ds). This is the shared core of gg_field_potential_calc and the gg_taylor builders.
!
! Input:
!   g_ref           -- real(rp): Reference-frame curvature 1/rho.
!   gval(:,:,:)     -- real(rp): GG derivative values (kind, n, m); m up to gg_coef_max_m$+1.
!   do_field        -- logical: Accumulate the B components (1:3)?
!   do_potential    -- logical: Accumulate the A components (4:6) and kbump?
!
! Output:
!   kcoef(6,0:,0:)  -- real(rp): Monomial coefficient array per component.
!   kbump(4:6,0:,0:)-- real(rp): Bumped-order (dA/ds) coefficient array for the A components.
!-

subroutine gg_accumulate_coefs (g_ref, gval, do_field, do_potential, kcoef, kbump)

real(rp), intent(in) :: g_ref
real(rp), intent(in) :: gval(3, 0:gg_coef_max_n$, 0:gg_coef_max_m$+1)
logical, intent(in) :: do_field, do_potential
real(rp), intent(out) :: kcoef(6, 0:gg_coef_max_pq$, 0:gg_coef_max_pq$)
real(rp), intent(out) :: kbump(4:6, 0:gg_coef_max_pq$, 0:gg_coef_max_pq$)

real(rp) :: gpow(0:gg_coef_max_k$), c, g, g_bump
integer it, comp, comp1, comp2, knd, n, m, p, q, kk, i
logical is_straight, is_initted

!

! The first call may come from several OpenMP threads at once. A thread that sees gg_index_initted set by the
! atomic write in gg_coef_table_index_init also sees the table and the index. The check is here, and not in
! gg_coef_table_index_init, to save a subroutine call at every field evaluation.

!$OMP atomic read seq_cst
is_initted = gg_index_initted
if (.not. is_initted) call gg_coef_table_index_init()

kcoef = 0; kbump = 0
if (.not. do_field .and. .not. do_potential) return

gpow(0) = 1
do i = 1, gg_coef_max_k$
  gpow(i) = gpow(i-1) * g_ref
enddo

! Only the terms of the table that belong to a nonzero GG value are gone through. For each output component
! they come in the order of the table, so the sums are those of a pass through the whole table to the last bit.
! In a straight frame the terms with a power of g_ref add zero and are left out.

if (gg_table_is_indexed) then
  comp1 = 1; comp2 = 6
  if (.not. do_field) comp1 = 4
  if (.not. do_potential) comp2 = 3
  is_straight = (g_ref == 0)

  do knd = 1, 3
    do n = 0, gg_coef_max_n$
      do m = 0, gg_coef_max_m$
        g = gval(knd, n, m)
        g_bump = gval(knd, n, m+1)
        if (g == 0 .and. (g_bump == 0 .or. .not. do_potential)) cycle

        do comp = comp1, comp2
          if (g == 0 .and. comp <= 3) cycle
          do it = gg_ix_term1(comp, knd, n, m), gg_ix_term2(comp, knd, n, m)
            kk = gg_coef_table(it)%k
            if (is_straight .and. kk /= 0) cycle
            p = gg_coef_table(it)%p
            q = gg_coef_table(it)%q
            c = gg_coef_table(it)%coef * gpow(kk)
            if (g /= 0) kcoef(comp, p, q) = kcoef(comp, p, q) + c * g
            if (comp >= 4 .and. g_bump /= 0) kbump(comp, p, q) = kbump(comp, p, q) + c * g_bump
          enddo
        enddo
      enddo
    enddo
  enddo

  return
endif

! A table that is not sorted: all of it.

do it = 1, gg_n_coef_term$
  comp = gg_coef_table(it)%comp
  if (comp <= 3 .and. .not. do_field) cycle
  if (comp >= 4 .and. .not. do_potential) cycle

  knd = gg_coef_table(it)%kind
  n   = gg_coef_table(it)%n
  m   = gg_coef_table(it)%m
  p   = gg_coef_table(it)%p
  q   = gg_coef_table(it)%q
  kk  = gg_coef_table(it)%k
  c   = gg_coef_table(it)%coef * gpow(kk)

  g = gval(knd, n, m)
  if (g /= 0) kcoef(comp, p, q) = kcoef(comp, p, q) + c * g

  if (comp >= 4) then
    g = gval(knd, n, m+1)
    if (g /= 0) kbump(comp, p, q) = kbump(comp, p, q) + c * g
  endif
enddo

end subroutine gg_accumulate_coefs

!------------------------------------------------------------------------------------------
!------------------------------------------------------------------------------------------
!+
! Subroutine gg_coef_table_index_init ()
!
! Sets up gg_coef_table and, on the first call, the index of its terms by (comp, kind, n, m).
! See gg_ix_term1 at the top of this module.
!
! If several OpenMP threads call this at once, one of them does the setup and the others wait for it.
!-

subroutine gg_coef_table_index_init ()

integer ix1(6, 3, 0:gg_coef_max_n$, 0:gg_coef_max_m$), ix2(6, 3, 0:gg_coef_max_n$, 0:gg_coef_max_m$)
integer it, comp, knd, n, m, key, last_key(6)
logical is_sorted

!

!$OMP critical (gg_index_init)
if (.not. gg_index_initted) then   ! Another thread may have done the setup in the meantime.
  call gg_coef_table_init()

  ix1 = 1
  ix2 = 0
  last_key = -1
  is_sorted = .true.

  do it = 1, gg_n_coef_term$
    comp = gg_coef_table(it)%comp
    knd  = gg_coef_table(it)%kind
    n    = gg_coef_table(it)%n
    m    = gg_coef_table(it)%m
    if (ix2(comp, knd, n, m) == 0) then
      ix1(comp, knd, n, m) = it
    elseif (ix2(comp, knd, n, m) /= it - 1) then
      is_sorted = .false.       ! The terms of this (comp, kind, n, m) are not next to each other.
    endif
    ix2(comp, knd, n, m) = it

    ! And for each comp, kind, n and m must come in rising order: that is the order gg_accumulate_coefs takes them in.
    key = m + (gg_coef_max_m$ + 1) * (n + (gg_coef_max_n$ + 1) * knd)
    if (key < last_key(comp)) is_sorted = .false.
    last_key(comp) = key
  enddo

  gg_ix_term1 = ix1
  gg_ix_term2 = ix2
  gg_table_is_indexed = is_sorted

  ! The flag is set last. See gg_accumulate_coefs for the atomic read that goes with this write.

  !$OMP atomic write seq_cst
  gg_index_initted = .true.
endif
!$OMP end critical (gg_index_init)

end subroutine gg_coef_table_index_init

end module gen_gradients_mod
