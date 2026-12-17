program csr_and_space_charge_test

use beam_mod

!

type (lat_struct), target :: lat, lat_p, lat_split
type (ele_struct), pointer :: ele
type (bunch_struct), target :: bunch_init, bunch0, bunch, bunch2
type (coord_struct), allocatable :: centroid(:)
type (coord_struct), pointer :: p0, p, p2
type (beam_init_struct) beam_init
type (branch_struct), pointer :: branch

real(rp) dvec_csr(6), dvec_shield(6), dvec_sc(6)
real(rp), allocatable :: dkick_std(:,:), dkick_auto(:,:), dkick_split(:,:)

integer i, ix_split
logical err, split_done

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
! Branch 2: Planar model wiggler with 1D CSR. The CSR calculation subdivides the wiggler into chord segments
! so that the centroid spline follows the wiggling orbit.
! "Wiggler-CSR" uses the default bmad_standard tracking, where the wiggler is like a drift in the horizontal plane.
! In this case the centroid orbit within the wiggler is found with runge_kutta tracking.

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

call wiggler_csr_kicks (lat, 2, dkick_std)
write (1, '(a, 6es16.8)') '"Wiggler-CSR"     VEC_REL 1e-6', dkick_std(:,10)

! Same wiggler with runge_kutta tracking: Subdivided by the CSR calculation versus split by hand into the same
! 50 pieces. The pieces of the hand split wiggler are short enough to not be subdivided so this is the calculation
! that a user had to set up before the CSR calculation did the subdivision. The two agree to a few parts in 10^6.
! The pz kick is used for the comparison since the CSR kick is a pz kick.
! Shielding is off since image charge source points ahead of the kick point are only searched for in the
! chord segment containing the kick point. With the hand split wiggler, half of the kick at a piece boundary
! is computed at the exit end of the upstream piece where no source points ahead are found.

space_charge_com%n_shield_images = 0
branch%ele(1)%tracking_method = runge_kutta$
call wiggler_csr_kicks (lat, 2, dkick_auto)

lat_split = lat
do i = 1, 49
  call split_lat (lat_split, i * 0.01_rp, 2, ix_split, split_done)
enddo
call lattice_bookkeeper (lat_split)
call wiggler_csr_kicks (lat_split, 2, dkick_split)

write (1, '(a, 6es16.8)') '"Wiggler-CSR-RK"  VEC_REL 1e-6', dkick_auto(:,10)
write (1, '(a, i0)')      '"Wiggler-Split-N-Ele" ABS 0 ', lat_split%branch(2)%n_ele_track
write (1, '(a, es16.8)')  '"Wiggler-CSR-Auto-vs-Split-dpz" ABS 1e-5', &
                                    maxval(abs(dkick_auto(6,:) - dkick_split(6,:))) / maxval(abs(dkick_split(6,:)))

!-------------------------------------------------------------
contains

! Track the bunch through all the elements of the branch with and without CSR.
! dkick(:,j) is the difference between with and without CSR for particle j.

subroutine wiggler_csr_kicks (lat, ix_branch, dkick)

type (lat_struct), target :: lat
type (branch_struct), pointer :: branch
type (bunch_struct) bunch_off, bunch_on
type (coord_struct), allocatable :: centroid(:)
real(rp), allocatable :: dkick(:,:)
integer ix_branch, i, j
logical err

!

branch => lat%branch(ix_branch)
call reallocate_coord(centroid, lat, ix_branch)
call init_coord (centroid(0), lat%particle_start, branch%ele(0), downstream_end$)
call track_all (lat, centroid, ix_branch)

bunch_off = bunch_init
bunch_on = bunch_init
do i = 1, branch%n_ele_track
  branch%ele(i)%csr_method = off$
  call track1_bunch(bunch_off, branch%ele(i), err, centroid)
  branch%ele(i)%csr_method = one_dim$
  call track1_bunch(bunch_on, branch%ele(i), err, centroid)
enddo

if (allocated(dkick)) deallocate(dkick)
allocate (dkick(6, size(bunch_on%particle)))
do j = 1, size(bunch_on%particle)
  dkick(:,j) = bunch_on%particle(j)%vec - bunch_off%particle(j)%vec
enddo

end subroutine wiggler_csr_kicks

end program
