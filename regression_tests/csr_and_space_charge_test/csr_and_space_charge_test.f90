program csr_and_space_charge_test

use beam_mod

!

type (lat_struct), target :: lat, lat_p, lat_split, lat_big, lat_flat, lat_pitch, lat_hh, lat_vv, lat_hv, lat_hv_rot, lat_low, lat_jump
type (ele_struct), pointer :: ele
type (bunch_struct), target :: bunch_init, bunch0, bunch, bunch2
type (coord_struct), allocatable :: centroid(:)
type (coord_struct), pointer :: p0, p, p2
type (beam_init_struct) beam_init
type (branch_struct), pointer :: branch

real(rp) dvec_csr(6), dvec_shield(6), dvec_sc(6)
real(rp), allocatable :: dkick(:,:), dkick_split(:,:), dkick_std(:,:), dkick_auto(:,:)

integer i, ix_split, iu, ios, n_warn, n_pair

logical err, split_done

character(200) line

!

open (1, file = 'output.now')

call bmad_parser ('csr_and_space_charge_test.bmad', lat)

! Branch 1: e_gun with cathode

branch => lat%branch(1)
call ran_seed_put(1)
beam_init%n_particle = 100
beam_init%a_norm_emit = 1.0e-6
beam_init%b_norm_emit = 1.0e-6
beam_init%dPz_dz = 0.0
beam_init%bunch_charge = 77.0e-12
beam_init%sig_pz = 0e-9
beam_init%sig_z = 0.000899377 ! 3 ps * cLight

call init_bunch_distribution (branch%ele(0), branch%param, beam_init, 0, bunch_init)

bunch2 = bunch_init
!!call track1_bunch(bunch2, branch%ele(1), err)

! Branch 0: CSR

branch => lat%branch(0)
call ran_seed_put(1)
beam_init%n_particle = 1000
beam_init%a_norm_emit = 1.0e-6
beam_init%b_norm_emit = 1.0e-6
beam_init%dPz_dz = 0.0
beam_init%bunch_charge = 77.0e-12
beam_init%sig_pz = 0e-9
beam_init%sig_z = 0.000899377 ! 3 ps * cLight

call init_bunch_distribution (branch%ele(0), branch%param, beam_init, 0, bunch_init)

!

call reallocate_coord(centroid, lat, branch%ix_branch)
call init_coord (centroid(0), lat%particle_start, branch%ele(0), downstream_end$)
call track_all (lat, centroid, branch%ix_branch)

ele => branch%ele(1)
bunch0 = bunch_init
call track1_bunch(bunch0, ele, err, centroid)
p0 => bunch0%particle(10)
write (1, '(a, 6es16.8)') '"No-CSR-Space-Ch" ABS 1e-14', p0%vec

space_charge_com%beam_chamber_height = 0.0254 !1 inch full height
space_charge_com%n_shield_images = 0
space_charge_com%ds_track_step = 0.01
space_charge_com%n_bin = 40
space_charge_com%particle_bin_span = 2
space_charge_com%lsc_sigma_cutoff = 0.1

!

bmad_com%csr_and_space_charge_on = .true.
ele%csr_method = one_dim$
bunch = bunch_init
call track1_bunch(bunch, ele, err, centroid)
p => bunch%particle(10)
write (1, '(a, 6es16.8)') '"CSR"             ABS 1e-14', p%vec - p0%vec
dvec_csr = p%vec - p0%vec

!

space_charge_com%n_shield_images = 4
space_charge_com%beam_chamber_height = 0.01
bunch2 = bunch_init
call track1_bunch(bunch2, ele, err, centroid)
p2 => bunch2%particle(10)
write (1, '(a, 6es16.8)') '"CSR-with-Shield1" ABS 1e-14', p2%vec(1:5) - p%vec(1:5)
write (1, '(a, 6es16.8)') '"CSR-with-Shield1" ABS 3e-13', p2%vec(6) - p%vec(6)
dvec_shield = p2%vec - p0%vec

!

ele%csr_method = off$
ele%space_charge_method = slice$
bunch = bunch_init
call track1_bunch(bunch, ele, err, centroid)
p => bunch%particle(10)
write (1, '(a, 6es16.8)') '"Space_Charge"    ABS 1e-14', p%vec - p0%vec
dvec_sc = p%vec - p0%vec

!-------------------------------------------------------------
! Protons with the same gamma and orbit as the electrons above and with the bunch charge scaled by m_proton/m_electron.
! Since the classical radius scales as 1/mass, the CSR and space charge kicks must be the same as for the electrons.
! This checks the particle mass dependence of the kick coefficients.
! The proton minus electron kick differences written below should be zero up to roundoff.

call bmad_parser ('csr_and_space_charge_proton.bmad', lat_p)
branch => lat_p%branch(0)
ele => branch%ele(1)

call ran_seed_put(1)
beam_init%bunch_charge = beam_init%bunch_charge * mass_of(proton$) / mass_of(electron$)  ! Same scaled charge as electrons.
call init_bunch_distribution (branch%ele(0), branch%param, beam_init, 0, bunch_init)

call reallocate_coord(centroid, lat_p, branch%ix_branch)
call init_coord (centroid(0), lat_p%particle_start, branch%ele(0), downstream_end$)
call track_all (lat_p, centroid, branch%ix_branch)

bunch0 = bunch_init
call track1_bunch(bunch0, ele, err, centroid)
p0 => bunch0%particle(10)

space_charge_com%beam_chamber_height = 0.0254
space_charge_com%n_shield_images = 0
ele%csr_method = one_dim$
bunch = bunch_init
call track1_bunch(bunch, ele, err, centroid)
p => bunch%particle(10)
write (1, '(a, 6es16.8)') '"CSR-Proton-Minus-Electron" ABS 1e-14', (p%vec - p0%vec) - dvec_csr

space_charge_com%n_shield_images = 4
space_charge_com%beam_chamber_height = 0.01
bunch2 = bunch_init
call track1_bunch(bunch2, ele, err, centroid)
p2 => bunch2%particle(10)
write (1, '(a, 6es16.8)') '"CSR-with-Shield1-Proton-Minus-Electron" ABS 1e-14', (p2%vec(1:5) - p0%vec(1:5)) - dvec_shield(1:5)
write (1, '(a, 6es16.8)') '"CSR-with-Shield1-Proton-Minus-Electron" ABS 3e-13', (p2%vec(6) - p0%vec(6)) - dvec_shield(6)

ele%csr_method = off$
ele%space_charge_method = slice$
bunch = bunch_init
call track1_bunch(bunch, ele, err, centroid)
p => bunch%particle(10)
write (1, '(a, 6es16.8)') '"Space_Charge-Proton-Minus-Electron" ABS 1e-14', (p%vec - p0%vec) - dvec_sc

!-------------------------------------------------------------
! Checks of the centroid spline geometry used by the 1D CSR calculation.
! The CSR kicks with a bend as one element are compared to the kicks with the bend split into pieces.
! With many pieces, the spline fit to the centroid orbit in each piece is very accurate.

branch => lat%branch(0)
call ran_seed_put(1)
beam_init%bunch_charge = 77.0e-12
call init_bunch_distribution (branch%ele(0), branch%param, beam_init, 0, bunch_init)

lat_split = lat
do i = 1, 9
  call split_lat (lat_split, i * 0.01_rp, 0, ix_split, split_done)
enddo
call lattice_bookkeeper (lat_split)

! ben01 (7 degree bend) as one element versus split into 10 pieces. No shielding.

space_charge_com%n_shield_images = 0
space_charge_com%ds_track_step = 0.01
call csr_kicks (lat, bunch_init, dkick)
call csr_kicks (lat_split, bunch_init, dkick_split)
write (1, '(a, es16.8)') '"CSR-Single-vs-Split-dpz" ABS 1e-8', rms_rel_diff(dkick(6,:), dkick_split(6,:))

! Image charge sources can be ahead of the kick point. With the split bend, the kicks at the exit end of one piece
! and the entrance end of the next piece are at the same point and must be the same.
! A small chamber height is used so that there are image charge sources ahead of the kick point.
! The kicks at each step are obtained from the diagnostic output file.

space_charge_com%n_shield_images = 4
space_charge_com%beam_chamber_height = 0.001
space_charge_com%diagnostic_output_file = 'csr_wake.dat'
open (newunit = iu, file = space_charge_com%diagnostic_output_file)
close (iu, status = 'delete')
call csr_kicks (lat_split, bunch_init, dkick_split)
space_charge_com%diagnostic_output_file = ''
write (1, '(a, es16.8)') '"CSR-Image-Boundary-Kick-Diff" ABS 1e-6', &
                                      boundary_kick_diff('csr_wake.dat', space_charge_com%n_bin, n_pair)
! Number of element boundaries compared. Guards against the above check passing because nothing was compared.
write (1, '(a, i0)') '"CSR-Image-Boundary-Pairs" ABS 0 ', n_pair

! 150 degree bend as one element versus split into 20 pieces. No shielding.
! The large angle warning must be issued once for the unsplit bend even though it is tracked twice.
! Warnings are directed to a file so they can be counted.

call bmad_parser ('csr_large_bend.bmad', lat_big)
branch => lat_big%branch(0)
call ran_seed_put(1)
call init_bunch_distribution (branch%ele(0), branch%param, beam_init, 0, bunch_init)

space_charge_com%n_shield_images = 0
space_charge_com%beam_chamber_height = 0.0254
space_charge_com%ds_track_step = 0.005

! Note: output_direct needs a positive unit number so newunit cannot be used.
iu = lunget()
open (iu, file = 'csr_warn.dat', status = 'replace')
call output_direct (file_unit = iu, min_level = s_warn$, max_level = s_warn$)

call csr_kicks (lat_big, bunch_init, dkick)
call csr_kicks (lat_big, bunch_init, dkick)

lat_split = lat_big
do i = 1, 19
  call split_lat (lat_split, i * 0.005_rp, 0, ix_split, split_done)
enddo
call lattice_bookkeeper (lat_split)
call csr_kicks (lat_split, bunch_init, dkick_split)

call output_direct (file_unit = -1, min_level = s_warn$, max_level = s_warn$)
rewind (iu)
n_warn = 0
do
  read (iu, '(a)', iostat = ios) line
  if (ios /= 0) exit
  if (index(line, 'THE BEAM CENTROID DIRECTION AT AN END OF ELEMENT') /= 0) n_warn = n_warn + 1
enddo
close (iu, status = 'delete')

write (1, '(a, es16.8)') '"CSR-Large-Bend-Single-vs-Split-dpz" ABS 1e-6', rms_rel_diff(dkick(6,:), dkick_split(6,:))
write (1, '(a, i0)') '"CSR-Large-Angle-Warnings" ABS 0 ', n_warn

!-------------------------------------------------------------
! Slice space charge in a drift is independent of the floor orientation of the beam line.
! The pitched lattice is the same drift with the beam line pitched upward by 0.3 radian.

call bmad_parser ('csr_flat_drift.bmad', lat_flat)
call bmad_parser ('csr_pitched_drift.bmad', lat_pitch)
branch => lat_flat%branch(0)
call ran_seed_put(1)
call init_bunch_distribution (branch%ele(0), branch%param, beam_init, 0, bunch_init)

space_charge_com%n_shield_images = 0
space_charge_com%ds_track_step = 0.01
call csr_kicks (lat_flat, bunch_init, dkick, slice$)
call csr_kicks (lat_pitch, bunch_init, dkick_split, slice$)
write (1, '(a, es16.8)') '"SC-Pitched-vs-Flat-dpz" ABS 1e-10', rms_rel_diff(dkick_split(6,:), dkick(6,:))

! The space charge kicks are applied at the step ends with half weight at the element ends.
! For a short drift the total 3D FFT space charge kick must be nearly independent of the number of steps.

space_charge_com%ds_track_step = 0.1    ! One step: Kicks at the two ends of the drift.
call csr_kicks (lat_flat, bunch_init, dkick, fft_3d$)
space_charge_com%ds_track_step = 0.01   ! Ten steps.
call csr_kicks (lat_flat, bunch_init, dkick_split, fft_3d$)
write (1, '(a, es16.8)') '"FFT3D-1-vs-10-Steps-dpz" ABS 1e-8', rms_rel_diff(dkick(6,:), dkick_split(6,:))

!-------------------------------------------------------------
! 1D CSR with orbits that are not in the horizontal plane.
! The kicks for two vertical bends must be the same as for two horizontal bends, with and without shielding.
! With a horizontal bend followed by a vertical bend, the kicks must not depend on the floor orientation of the beam line.
! The beam has zero transverse size and no energy spread so that the longitudinal motion is independent of the bend plane.

call bmad_parser ('csr_bends_hh.bmad', lat_hh)
call bmad_parser ('csr_bends_vv.bmad', lat_vv)
call bmad_parser ('csr_bends_hv.bmad', lat_hv)
call bmad_parser ('csr_bends_hv_rot.bmad', lat_hv_rot)

branch => lat_hh%branch(0)
call ran_seed_put(1)
call init_bunch_distribution (branch%ele(0), branch%param, beam_init, 0, bunch_init)
do i = 1, size(bunch_init%particle)
  bunch_init%particle(i)%vec(1:4) = 0
  bunch_init%particle(i)%vec(6) = 0
enddo

space_charge_com%n_shield_images = 0
space_charge_com%ds_track_step = 0.02
call csr_kicks (lat_hh, bunch_init, dkick)
call csr_kicks (lat_vv, bunch_init, dkick_split)
write (1, '(a, es16.8)') '"CSR-Vertical-vs-Horizontal-dpz" ABS 1e-9', rms_rel_diff(dkick_split(6,:), dkick(6,:))

call csr_kicks (lat_hv, bunch_init, dkick)
call csr_kicks (lat_hv_rot, bunch_init, dkick_split)
write (1, '(a, es16.8)') '"CSR-HV-Floor-Rotation-dpz" ABS 1e-8', rms_rel_diff(dkick_split(6,:), dkick(6,:))
write (1, '(a, es16.8)') '"CSR-HV-dpz" ABS 1e-14', dkick(6,10)

space_charge_com%n_shield_images = 4
space_charge_com%beam_chamber_height = 0.01
call csr_kicks (lat_hh, bunch_init, dkick)
call csr_kicks (lat_vv, bunch_init, dkick_split)
write (1, '(a, es16.8)') '"CSR-Shielded-Vertical-vs-Horizontal-dpz" ABS 1e-8', rms_rel_diff(dkick_split(6,:), dkick(6,:))

call csr_kicks (lat_hv, bunch_init, dkick)
write (1, '(a, es16.8)') '"CSR-Shielded-HV-dpz" ABS 1e-12', dkick(6,10)

!-------------------------------------------------------------
! Orbit discontinuities, patches, and shielding with a weak or finely split vertical bend. 
! See csr_jumps_and_patches.bmad for the branches. This uses the bunch from above.

call bmad_parser ('csr_jumps_and_patches.bmad', lat_jump)

space_charge_com%n_shield_images = 0
call csr_kicks (lat_jump, bunch_init, dkick, ix_branch = 0)
call csr_kicks (lat_jump, bunch_init, dkick_split, ix_branch = 1)
write (1, '(a, es16.8)') '"CSR-Vertical-Orbit-Jump-dpz" ABS 1e-6', rms_rel_diff(dkick_split(6,:), dkick(6,:))

call csr_kicks (lat_jump, bunch_init, dkick, ix_branch = 2)
call csr_kicks (lat_jump, bunch_init, dkick_split, ix_branch = 3)
write (1, '(a, es16.8)') '"CSR-Patch-Ref-Coords-dpz" ABS 1e-8', rms_rel_diff(dkick_split(6,:), dkick(6,:))

space_charge_com%n_shield_images = 4
call csr_kicks (lat_jump, bunch_init, dkick, ix_branch = 4)
call csr_kicks (lat_jump, bunch_init, dkick_split, ix_branch = 5)
write (1, '(a, es16.8)') '"CSR-Shielded-Weak-Vertical-Bend-dpz" ABS 1e-5', rms_rel_diff(dkick_split(6,:), dkick(6,:))

call csr_kicks (lat_jump, bunch_init, dkick, ix_branch = 6)
call csr_kicks (lat_jump, bunch_init, dkick_split, ix_branch = 7)
write (1, '(a, es16.8)') '"CSR-Shielded-Split-Vertical-vs-Horizontal-dpz" ABS 1e-7', rms_rel_diff(dkick_split(6,:), dkick(6,:))

!-------------------------------------------------------------
! There is no 1D CSR kick in a straight line.

call bmad_parser ('csr_low_energy_drift.bmad', lat_low)
branch => lat_low%branch(0)
call ran_seed_put(1)
call init_bunch_distribution (branch%ele(0), branch%param, beam_init, 0, bunch_init)

space_charge_com%n_shield_images = 0
space_charge_com%ds_track_step = 0.02
call csr_kicks (lat_low, bunch_init, dkick)
write (1, '(a, es16.8)') '"CSR-Low-Energy-Drift-dpz" ABS 1e-14', maxval(abs(dkick(6,:)))

!-------------------------------------------------------------
! Branch 2: Planar model wiggler with 1D CSR. The CSR calculation subdivides the wiggler into chord segments
! so that the centroid spline follows the wiggling orbit.
! "Wiggler-CSR" uses the default bmad_standard tracking, where the wiggler is like a drift in the horizontal plane.
! In this case the centroid orbit within the wiggler is found with runge_kutta tracking.

space_charge_com%ds_track_step = 0.01
space_charge_com%n_shield_images = 4
space_charge_com%beam_chamber_height = 0.01

branch => lat%branch(2)
call ran_seed_put(1)
beam_init%n_particle = 1000
beam_init%a_norm_emit = 1.0e-6
beam_init%b_norm_emit = 1.0e-6
beam_init%dPz_dz = 0.0
beam_init%bunch_charge = 77.0e-12
beam_init%sig_pz = 0e-9
beam_init%sig_z = 0.000899377
call init_bunch_distribution (branch%ele(0), branch%param, beam_init, 0, bunch_init)

call csr_kicks (lat, bunch_init, dkick_std, ix_branch = 2)
write (1, '(a, 6es16.8)') '"Wiggler-CSR"     VEC_REL 1e-6', dkick_std(:,10)

! Same wiggler with runge_kutta tracking: Subdivided by the CSR calculation versus split by hand into the same
! 50 pieces. The pieces of the hand split wiggler are short enough to not be subdivided so this is the calculation
! that a user had to set up before the CSR calculation did the subdivision. The two agree to about a part in 10^9.
! The pz kick is used for the comparison since the CSR kick is a pz kick.

space_charge_com%n_shield_images = 0
branch%ele(1)%tracking_method = runge_kutta$
call csr_kicks (lat, bunch_init, dkick_auto, ix_branch = 2)

lat_split = lat
do i = 1, 49
  call split_lat (lat_split, i * 0.01_rp, 2, ix_split, split_done)
enddo
call lattice_bookkeeper (lat_split)
call csr_kicks (lat_split, bunch_init, dkick_split, ix_branch = 2)

write (1, '(a, 6es16.8)') '"Wiggler-CSR-RK"  VEC_REL 1e-6', dkick_auto(:,10)
write (1, '(a, i0)')      '"Wiggler-Split-N-Ele" ABS 0 ', lat_split%branch(2)%n_ele_track
write (1, '(a, es16.8)')  '"Wiggler-CSR-Auto-vs-Split-dpz" ABS 1e-5', &
                                    maxval(abs(dkick_auto(6,:) - dkick_split(6,:))) / maxval(abs(dkick_split(6,:)))

! Same comparison with shielding. The small chamber height gives image charge sources ahead of the kick point.

space_charge_com%n_shield_images = 4
space_charge_com%beam_chamber_height = 0.003
call csr_kicks (lat, bunch_init, dkick_auto, ix_branch = 2)
call csr_kicks (lat_split, bunch_init, dkick_split, ix_branch = 2)
write (1, '(a, es16.8)')  '"Wiggler-Shield-Auto-vs-Split-dpz" ABS 1e-5', &
                                    maxval(abs(dkick_auto(6,:) - dkick_split(6,:))) / maxval(abs(dkick_split(6,:)))

!-------------------------------------------------------------
contains

! Change in particle coordinates due to the 1D CSR kicks when tracking a bunch through a lattice branch.
! The default branch is branch 0.
! If sc_method is present, the change is due to space charge with space_charge_method = sc_method instead.

subroutine csr_kicks (lat, bunch_init, dkick, sc_method, ix_branch)

type (lat_struct), target :: lat
type (bunch_struct) bunch_init, bunch_off, bunch_on
type (branch_struct), pointer :: branch
type (coord_struct), allocatable :: centroid(:)
real(rp), allocatable :: dkick(:,:)
integer, optional :: sc_method, ix_branch
integer i, j, ib
logical err

!

ib = integer_option(0, ix_branch)
branch => lat%branch(ib)
call reallocate_coord(centroid, lat, ib)
call init_coord (centroid(0), lat%particle_start, branch%ele(0), downstream_end$)
call track_all (lat, centroid, ib)

bunch_off = bunch_init
bunch_on = bunch_init
do i = 1, branch%n_ele_track
  branch%ele(i)%space_charge_method = off$
  branch%ele(i)%csr_method = off$
  call track1_bunch(bunch_off, branch%ele(i), err, centroid)
  if (present(sc_method)) then
    branch%ele(i)%space_charge_method = sc_method
  else
    branch%ele(i)%csr_method = one_dim$
  endif
  call track1_bunch(bunch_on, branch%ele(i), err, centroid)
enddo

if (allocated(dkick)) deallocate(dkick)
allocate (dkick(6, size(bunch_on%particle)))
do j = 1, size(bunch_on%particle)
  dkick(:,j) = bunch_on%particle(j)%vec - bunch_off%particle(j)%vec
enddo

end subroutine csr_kicks

!-------------------------------------------------------------
! RMS of (a - b) relative to the RMS of b.

function rms_rel_diff (a, b) result (diff)

real(rp) a(:), b(:), diff

diff = sqrt(sum((a - b)**2) / sum(b**2))

end function rms_rel_diff

!-------------------------------------------------------------
! Reads a CSR diagnostic output file and returns the maximum, over all element boundaries, of the difference between
! the CSR kicks at the last step of an element and the first step of the next element, relative to the largest kick.
! n_pair is the number of element boundaries compared.

function boundary_kick_diff (file_name, n_bin, n_pair) result (max_diff)

character(*) file_name
character(200) line
real(rp) max_diff, vals(5), kick_max
real(rp), allocatable :: kick(:,:)
integer n_bin, n_pair, iu, ios, n, n_step, ix_now, ib, j
integer, allocatable :: ix_ele(:), ix_step(:)

! First pass: Count the steps so the arrays can be sized.

open (newunit = iu, file = file_name, status = 'old')
n_step = 0
do
  read (iu, '(a)', iostat = ios) line
  if (ios /= 0) exit
  if (index(line, '! Step index:') == 1) n_step = n_step + 1
enddo

allocate (kick(n_bin, n_step), ix_ele(n_step), ix_step(n_step))
kick = 0
n = 0
ix_now = -1
ib = 0

! Second pass: Read the kicks. Data lines are the lines that parse as five numbers.

rewind (iu)
do
  read (iu, '(a)', iostat = ios) line
  if (ios /= 0) exit
  if (line(1:6) == '!-----') then      ! Element header. The next line has the element index.
    read (iu, '(a)', iostat = ios) line
    if (ios /= 0) exit
    read (line(2:), *, iostat = ios) ix_now
    if (ios /= 0) ix_now = -1
  elseif (index(line, '! Step index:') == 1) then
    n = n + 1
    ix_ele(n) = ix_now
    read (line(14:), *, iostat = ios) ix_step(n)
    if (ios /= 0) ix_step(n) = -1
    ib = 0
  elseif (n > 0 .and. line(1:1) /= '!') then
    read (line, *, iostat = ios) vals
    if (ios /= 0) cycle
    ib = ib + 1
    if (ib <= n_bin) kick(ib, n) = vals(3)
  endif
enddo
close (iu, status = 'delete')

max_diff = 0
n_pair = 0
do j = 1, n-1
  if (ix_ele(j) < 0 .or. ix_ele(j+1) /= ix_ele(j) + 1 .or. ix_step(j+1) /= 0) cycle
  kick_max = maxval(abs(kick(:, j+1)))
  if (kick_max == 0) cycle
  n_pair = n_pair + 1
  max_diff = max(max_diff, maxval(abs(kick(:, j) - kick(:, j+1))) / kick_max)
enddo

end function boundary_kick_diff

end program
