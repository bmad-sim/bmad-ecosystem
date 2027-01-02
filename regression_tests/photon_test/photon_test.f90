program photon_test

use photon_init_mod
use photon_init_spline_mod
use photon_target_mod

implicit none

type vst
  real(rp) vec(2)
end type

type (lat_struct), target :: lat
type (ele_struct), pointer :: ele
type (coord_struct) orbit, orb_start, orb_end
type (vst) :: start(6) = [vst([0.0_rp, 0.0_rp]), vst([0.2_rp, 0.1_rp]), vst([0.4_rp, 0.0_rp]), &
                          vst([0.0_rp, 0.3_rp]), vst([0.0_rp, 0.5_rp]), vst([0.2_rp, 0.5_rp])]
type (photon_reflect_table_struct), pointer :: rt

real(rp) E_rel, prob, vec(6), r_vert(12), vert_angle(12)
integer i, ix_pt, iy_pt, ix_sec

!

open (1, file = 'output.now', recl = 200)

!

call ran_seed_put(123456)
call ran_engine(set = 'quasi')
call ran_uniform(prob)

call bmad_parser ('photon_test.bmad', lat)

call init_photon_from_a_photon_init_ele (lat%ele(1), lat%param, orb_start)
orb_start%field = [1.0_rp, 2.0_rp]

write (1, '(a, 6es16.8)') '"photon_init-vec" ABS 1E-10', orb_start%vec 
write (1, '(a, f14.8)')   '"photon_init-p0c" ABS 1E-8', orb_start%p0c

orb_start%p0c = lat%ele(1)%value(p0c$)
call track1 (orb_start, lat%ele(2), lat%param, orb_end)
write (1, '(a, 6es16.8)') '"reflect_table-vec"   ABS 1E-10', orb_end%vec
write (1, '(a, 2f16.10)') '"reflect_table-field" ABS 1E-7', orb_end%field

!

ele => lat%ele(3)
call track1(orb_start, ele, lat%param, orb_end)
write (1, '(a, 6es16.8)') '"h_misalign-bragg-vec"   ABS 1E-10', orb_end%vec
write (1, '(a, 2f16.10)') '"h_misalign-bragg-field" ABS 2E-8', orb_end%field

!

ele => lat%ele(4)
call track1(orb_start, ele, lat%param, orb_end)
write (1, '(a, 6es16.8)') '"h_misalign-laue-vec"   ABS 1E-10', orb_end%vec
write (1, '(a, 2f16.10)') '"h_misalign-laue-field" ABS 2E-8', orb_end%field

!

ele => lat%ele(5)
call track1(orb_start, ele, lat%param, orb_end)
write (1, '(a, 6es16.8)') '"displacement-vec"   ABS 1E-10', orb_end%vec
write (1, '(a, 2f16.10)') '"displacement-field" ABS 2E-8', orb_end%field

!

call bmad_parser ('mask.bmad', lat)
ele => lat%ele(1)
do i = 1, size(start)
  vec = [0, 0, 0, 0, 0, 1]
  vec(1:3:2) = start(i)%vec
  call init_coord (orb_start, vec, lat%ele(0), downstream_end$)
  orb_start%field = [1.0_rp, 2.0_rp]
  call track1(orb_start, ele, lat%param, orb_end)
  ix_sec = diffraction_plate_or_mask_hit_spot (ele, orb_start)
  write (1, '(a, i0, a, 2i5, 2f10.6)') '"mask-', i, '" ABS 1e-5  ', orb_end%state, ix_sec, orb_end%field
enddo

!

call bmad_parser ('grid.bmad', lat)
call init_coord (orb_start, vec0$, lat%ele(0), downstream_end$)

!

ele => lat%ele(2)
orbit = orb_start
orbit%vec = [0.010, 0.2, 0.020, 0.3, 0.0, sqrt(1.0 - 0.2**2 - 0.3**2)]
orbit%field = [1, 2]

call to_surface_coords (orbit, ele, orbit)
call photon_add_to_detector_statistics (orb_start, orbit, lat%ele(2), ix_pt, iy_pt) 

write (1, '(a, 6f16.10)') '"Pix-Orb" ABS 1E-8 ', orbit%vec
write (1, '(a, 2i4)')     '"Pix-Ix"  ABS 1E-8 ', ix_pt, iy_pt
write (1, '(a, 6f16.10)') '"Pix-Pix" ABS 1E-8 ', ele%photon%pixel%pt(ix_pt,iy_pt)%orbit

!

orb_start%vec(1) = 1d-4
orb_start%vec(3) = 2d-4
call track1 (orb_start, lat%ele(1), lat%param, orb_end)

write (1, '(a, 6f12.8)') '"Grid-orb" ABS 1e-12', orb_end%vec

!

do i = 0, 5
  E_rel = bend_photon_e_rel_init(i / 5.0_rp)
  write (1, '(a, i0, a, f16.10)') '"E_rel_', i, '" ABS 0', E_rel 
enddo

! Vertical angle vs integrated probability. The angle must increase smoothly and must be zero at a probability of 0.5.

r_vert = [0.01_rp, 0.4_rp, 0.44_rp, 0.4501_rp, 0.48_rp, 0.499_rp, 0.501_rp, 0.52_rp, 0.5499_rp, 0.56_rp, 0.6_rp, 0.99_rp]
do i = 1, size(r_vert)
  vert_angle(i) = 1d4 * bend_photon_vert_angle_init(1.0_rp, 1d4, r_vert(i))
enddo
write (1, '(a, 6f14.8)') '"Vert_angle1"  ABS 1E-6', vert_angle(1:6)
write (1, '(a, 6f14.8)') '"Vert_angle2"  ABS 1E-6', vert_angle(7:12)

call ran_engine ('quasi')
call bend_photon_init (0.10_rp, 0.02_rp, 1d4, orbit, 1.0d3, 1.1d3)
prob = bend_photon_energy_integ_prob(1.0d3, 0.10_rp, 1d4)
write (1, '(a, 6f14.8)') '"Photon_vec"   ABS 0', orbit%vec
write (1, '(a, 6f14.4)') '"Photon_p0c"   ABS 0', orbit%p0c
write (1, '(a, 6f14.8)') '"Photon_field" ABS 0', orbit%field
write (1, '(a, 6f14.8)') '"Photon_prob"  ABS 0', prob

call bend_photon_init (0.10_rp, 0.02_rp, 1d4, orbit, 0d0, 0d0)
write (1, '(a, 6f14.8)') '"Photon2_vec"   ABS 0', orbit%vec
write (1, '(a, 6f14.4)') '"Photon2_p0c"   ABS 0', orbit%p0c
write (1, '(a, 6f14.8)') '"Photon2_field" ABS 0', orbit%field

end program
