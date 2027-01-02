program cathode_sc_test

use bmad
use space_charge_mod
use beam_utils, only: init_beam_distribution
use beam_mod, only: track1_bunch, track_beam
use open_spacecharge_mod, only: osc_freespace_solver2, osc_get_cgrn_freespace

implicit none

type (lat_struct) :: lat
type (ele_struct), pointer :: ele
type (beam_struct), target :: beam, beam0
type (bunch_struct), pointer :: bunch
type (coord_struct), pointer :: p
type (coord_struct) :: p0, delp
type (beam_init_struct) beam_init
type (coord_struct), allocatable :: centroid(:)

real(rp) sigma(2), nk(2), dnk(2,2), sig_x(2)
logical err
integer i

integer, parameter :: nx = 10, ny = 10, nz = 14
real(rp) rho(nx,ny,nz), e_fft(nx,ny,nz,3), e_sum(nx,ny,nz), delta(3), offset(3), diff(3)
complex(rp) cgrn(2*nx,2*ny,2*nz)
integer j, k, ir, jr, kr, ic, it
character(40) name

!

open (1, file = 'output.now')

! Disable lazy mesh resizing so regression results match the original tight-fit behavior.
space_charge_com%mesh_growth_factor = 0
space_charge_com%mesh_shrink_factor = 0

! bbi_kick test

sigma = [10.0_rp, 10.0_rp]
call bbi_kick(0.01_rp, 0.02_rp, sigma, nk, dnk)
write (1, '(a, 2es20.10)') '"bbi_kick1-rnd-nk"   ABS 1e-10', nk
write (1, '(a, 4es20.10)') '"bbi_kick1-rnd-dnk"  ABS 1e-10', dnk

sigma = [10.0_rp, 10.1_rp]
call bbi_kick(0.01_rp, 0.02_rp, sigma, nk, dnk, .false.)
write (1, '(a, 2es20.10)') '"bbi_kick1-nk"   ABS 1e-10', nk
write (1, '(a, 4es20.10)') '"bbi_kick1-dnk"  ABS 1e-10', dnk


sigma = [10.0_rp, 10.1_rp]
call bbi_kick(20.0_rp, 40.0_rp, sigma, nk, dnk, .false.)
write (1, '(a, 2es20.10)') '"bbi_kick2-nk"   ABS 1e-10', nk
write (1, '(a, 4es20.10)') '"bbi_kick2-dnk"  ABS 1e-10', dnk

sigma = [10.0_rp, 10.0_rp]
call bbi_kick(20.0_rp, 40.0_rp, sigma, nk, dnk)
write (1, '(a, 2es20.10)') '"bbi_kick2-rnd-nk"   ABS 1e-10', nk
write (1, '(a, 4es20.10)') '"bbi_kick2-rnd-dnk"  ABS 1e-10', dnk


sigma = [10.0_rp, 10.1_rp]
call bbi_kick(200.0_rp, 400.0_rp, sigma, nk, dnk, .false.)
write (1, '(a, 2es20.10)') '"bbi_kick3-nk"   ABS 1e-10', nk
write (1, '(a, 4es20.10)') '"bbi_kick3-dnk"  ABS 1e-10', dnk

sigma = [10.0_rp, 10.0_rp]
call bbi_kick(200.0_rp, 400.0_rp, sigma, nk, dnk)
write (1, '(a, 2es20.10)') '"bbi_kick3-rnd-nk"   ABS 1e-10', nk
write (1, '(a, 4es20.10)') '"bbi_kick3-rnd-dnk"  ABS 1e-10', dnk


sigma = [20.0_rp, 10.0_rp]
call bbi_kick(0.01_rp, 0.04_rp, sigma, nk, dnk)
write (1, '(a, 2es20.10)') '"bbi_kick4-nk"   ABS 1e-10', nk
write (1, '(a, 4es20.10)') '"bbi_kick4-dnk"  ABS 1e-10', dnk

sigma = [20.0_rp, 10.1_rp]
call bbi_kick(0.01_rp, 0.04_rp, sigma, nk, dnk, .true.)
write (1, '(a, 2es20.10)') '"bbi_kick4-lin-nk"   ABS 1e-10', nk
write (1, '(a, 4es20.10)') '"bbi_kick4-lin-dnk"  ABS 1e-10', dnk

!sigma = [2.0_rp, 1.0_rp]
!call bbi_kick(1.0_rp, 5.0_rp, sigma, nk, dnk)
!write (1, '(a, 2es20.10)') '"bbi_kick-nk"   ABS 1e-10', nk
!write (1, '(a, 4es20.10)') '"bbi_kick-dnk"  ABS 1e-10', dnk

!sigma = [2.0_rp, 1.0_rp]
!call bbi_kick(1.0_rp, 0.5_rp, sigma, nk, dnk, .true.)
!write (1, '(a, 2es20.10)') '"bbi_kick-nk"   ABS 1e-10', nk
!write (1, '(a, 4es20.10)') '"bbi_kick-dnk"  ABS 1e-10', dnk

! Gun test

call bmad_parser('gun.bmad', lat)
call hdf5_read_beam('initial_particles.h5', beam, err, lat%ele(0))
bunch => beam%bunch(1)

do i = 1, lat%n_ele_track
  ele => lat%ele(i)
  call track1_bunch_space_charge(bunch, ele, err)
enddo
  
p => bunch%particle(1)
write (1, '(a, es20.10)') '"cathode_sc:vec(1)" ABS  2e-07', p%vec(1)
write (1, '(a, es20.10)') '"cathode_sc:vec(2)" ABS  2e-07', p%vec(2)
write (1, '(a, es20.10)') '"cathode_sc:vec(3)" ABS  2e-07', p%vec(3)
write (1, '(a, es20.10)') '"cathode_sc:vec(4)" ABS  4e-07', p%vec(4)
write (1, '(a, es20.10)') '"cathode_sc:vec(5)" ABS  5e-07', p%vec(5)
write (1, '(a, es20.10)') '"cathode_sc:vec(6)" ABS  5e-06', p%vec(6)
write (1, '(a, es20.10)') '"cathode_sc:s"      ABS  1e-10', p%s
write (1, '(a, es20.10)') '"cathode_sc:t"      ABS  1e-10', p%t

! Grid test

call bmad_parser('grid.bmad', lat)

call twiss_and_track(lat, centroid, orb_start = lat%particle_start)

space_charge_com%n_bin = 6
space_charge_com%ds_track_step = 0.1
space_charge_com%space_charge_mesh_size = [32, 32, 32]

beam_init%position_file = 'particles_grid.h5'
beam_init%n_particle = 100
call init_beam_distribution(lat%ele(0), lat%param, beam_init, beam)

p0 = bunch%particle(10)
p => bunch%particle(10)
call track1_bunch(bunch, lat%ele(1), err, centroid)
delp%vec = p%vec - p0%vec

write (1, '(a, es20.10)') '"grid:vec(1)" ABS  2e-12', delp%vec(1)
write (1, '(a, es20.10)') '"grid:vec(2)" ABS  2e-12', delp%vec(2)
write (1, '(a, es20.10)') '"grid:vec(3)" ABS  2e-12', delp%vec(3)
write (1, '(a, es20.10)') '"grid:vec(4)" ABS  2e-12', delp%vec(4)
write (1, '(a, es20.10)') '"grid:vec(5)" ABS  3e-12', delp%vec(5)
write (1, '(a, es20.10)') '"grid:vec(6)" ABS  3e-12', delp%vec(6)
write (1, '(a, es20.10)') '"grid:s"      ABS  1e-10', p%s
write (1, '(a, es20.10)') '"grid:t"      ABS  1e-17', p%t

! Space charge in a cavity with a large energy gain must not depend on how the cavity is cut into super slaves.

beam_init = beam_init_struct()
beam_init%n_particle = 1000
beam_init%random_engine = 'quasi'
beam_init%a_norm_emit = 1e-6_rp
beam_init%b_norm_emit = 1e-6_rp
beam_init%sig_z = 1e-3_rp
beam_init%sig_pz = 1e-3_rp
beam_init%bunch_charge = 100e-12_rp

do i = 1, 2
  if (i == 1) call bmad_parser('cavity.bmad', lat)
  if (i == 2) call bmad_parser('cavity_cut.bmad', lat)
  call reallocate_coord(centroid, lat)
  call init_coord(centroid(0), lat%particle_start, lat%ele(0), downstream_end$)
  call track_all(lat, centroid)
  if (i == 1) then
    call init_beam_distribution(lat%ele(0), lat%param, beam_init, beam)
    beam0 = beam
  endif
  beam = beam0   ! Same particles in both cases.
  call track_beam(lat, beam, err = err, centroid = centroid)
  bunch => beam%bunch(1)
  sig_x(i) = sqrt(sum(bunch%particle%vec(1)**2) / size(bunch%particle))
enddo

write (1, '(a, es12.2)') '"cavity:cut-vs-whole" ABS  1e-6', sig_x(2) / sig_x(1) - 1

! The FFT convolution of the free space solver against the direct sum over the mesh with the same Green function.
! Normalize each component's error by its peak direct-sum field. The offset case models the image charge.

do k = 1, nz
  do j = 1, ny
    do i = 1, nx
      rho(i,j,k) = 1e-12_rp * (1 + sin(1.3_rp*i + 2.1_rp*j + 0.7_rp*k))
    enddo
  enddo
enddo

delta = [1.0e-4_rp, 1.2e-4_rp, 2.0e-5_rp]

do it = 1, 2
  offset = 0
  if (it == 2) offset(3) = 40 * nz * delta(3)
  call osc_freespace_solver2 (rho, 1.002_rp, delta, efield = e_fft, offset = offset)

  do ic = 1, 3
    call osc_get_cgrn_freespace (cgrn, delta, 1.002_rp, ic, offset = offset)
    do k = 1, nz
      do j = 1, ny
        do i = 1, nx
          e_sum(i,j,k) = 0
          do kr = 1, nz
            do jr = 1, ny
              do ir = 1, nx
                e_sum(i,j,k) = e_sum(i,j,k) + rho(ir,jr,kr) * real(cgrn(i-ir+nx, j-jr+ny, k-kr+nz), rp)
              enddo
            enddo
          enddo
        enddo
      enddo
    enddo
    e_sum = e_sum / (fourpi * eps_0_vac)
    diff(ic) = maxval(abs(e_fft(:,:,:,ic) - e_sum)) / maxval(abs(e_sum))
  enddo

  name = '"fft_vs_sum"'
  if (it == 2) name = '"fft_vs_sum:offset"'
  write (1, '(2a, 3es12.2)') trim(name), ' ABS  1e-11', diff
enddo

end program
