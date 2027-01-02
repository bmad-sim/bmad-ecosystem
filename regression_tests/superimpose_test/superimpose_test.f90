!+
! Program superimpose_test
!
! This program is part of the Bmad regression testing suite.
!-

program superimpose_test

use bmad

implicit none

type (lat_struct), target :: lat
type (branch_struct), pointer :: branch
type (ele_struct), pointer :: ele, lord
type (coord_struct), allocatable :: orb(:)

real(rp) :: mat6(6,6), vec0(6)
integer i, j, iarr(10)

character(200) line, names(20)
!

call bmad_parser ('superimpose_test.bmad', lat)
open (1, file = 'output.now')

call transfer_matrix_calc (lat, mat6, vec0)
do i = 1, 6
  write (1, '(a, i0, a, 6f14.8)') '"mat_row', i, '" ABS 1E-7', mat6(i,:)
enddo

call reallocate_coord (orb, lat)
orb(0) = lat%particle_start
call track_all (lat, orb)
write (1, '(a, 6f14.8)') '"track" ABS 1E-7', orb(lat%n_ele_track)%vec

!--------------------------

ele => lat%branch(1)%ele(2)
write (1, '(2a)') '"Reversed-Name" STR ', quote(ele%name)
write (1, '(a, es12.4)') '"Reversed-S" ABS 1E-8 ', ele%s

ele => lat%branch(2)%ele(2)
write (1, '(2a)') '"Reflected-Name" STR ', quote(ele%name)
write (1, '(a, es12.4)') '"Reflected-S" ABS 1E-8 ', ele%s

!--------------------------

branch => lat%branch(3)
line = ''
do i = 1, branch%n_ele_track
  line = trim(line) // ' ' // branch%ele(i)%name
enddo

write (1, '(2a)') '"B3-names" STR ', quote(line)

do i = 1, branch%n_ele_track
  ele => branch%ele(i)
  if (ele%slave_status /= super_slave$) cycle
  do j = 1, ele%n_lord
    lord => pointer_to_lord(ele, j)
    iarr(j) = lord%ix_ele
    names(j) = lord%name
  enddo

  write (1, '(a, i0, a, 99i4)') '"B3-ix-', i, '" ABS 1E-8', ele%n_lord, iarr(ele%n_lord)
  write (1, '(a, i0, a, 99es16.8)') '"B3-s-', i, '" ABS 1E-8', ele%s, ele%ref_time
enddo

!--------------------------

branch => pointer_to_branch('LT', lat)
write (1, '(2a)') '"M-markers" STR ', quote(trim(branch%ele(2)%name) // ' ' // &
                                          trim(branch%ele(3)%name) // ' ' // trim(branch%ele(4)%name))
write (1, '(2a)') '"P-markers" STR ', quote(trim(branch%ele(6)%name) // ' ' // &
                                          trim(branch%ele(7)%name) // ' ' // trim(branch%ele(8)%name))

!--------------------------

branch => lat%branch(5)
do i = 1, branch%n_ele_track
  ele => branch%ele(i)
  write (1, '(a, i0, a, 99es16.8)') '"Lcav-', i, '" REL 1E-8', ele%s, ele%ref_time, ele%value(p0c$)
enddo

!--------------------------
! Lcavity with superimposed elements and bmad_standard tracking.

call bmad_parser ('lcavity_superimpose.bmad', lat)
call lcavity_slave_test (4)
call lcavity_slave_test (9)

close (1)

!--------------------------------------------------------------------------
contains

subroutine lcavity_slave_test (n_rf_steps)

type (ele_struct), pointer :: lord, slave
type (coord_struct) orb0, orb_lord, orb_slave
real(rp) mat_lord(6,6), mat_slave(6,6), x, dE_ref, dE_max, d_vec(2), d_mat(2)
integer n_rf_steps, ie, is, ix, idir
character(40) name

!

do ie = lat%n_ele_track+1, lat%n_ele_max
  lord => lat%ele(ie)
  if (lord%key /= lcavity$ .or. lord%slave_status == multipass_slave$) cycle
  lord%value(n_rf_steps$) = n_rf_steps
  call set_flags_for_changed_attribute (lord, lord%value(n_rf_steps$))
enddo

call lattice_bookkeeper (lat)
call lat_make_mat6 (lat, -1)
call twiss_propagate_all (lat)

do ie = 1, lat%n_ele_track
  ele => lat%ele(ie)
  if (ele%key /= marker$) cycle
  write (1, '(3a, i0, a, f16.3, 2f16.8)') '"', trim(ele%name), '-N', n_rf_steps, '" REL 1E-7', ele%value(e_tot$), ele%a%beta, ele%a%alpha
enddo

do ie = lat%n_ele_track+1, lat%n_ele_max
  lord => lat%ele(ie)
  if (lord%key /= lcavity$ .or. lord%lord_status /= super_lord$) cycle
  name = trim(lord%name) // '-N' // int_str(n_rf_steps)

  ! The reference energy varies linearly in the active region.
  ! In a multipass_slave the reference energy depends upon the phase slippage so the variation is not exactly linear.

  dE_ref = lord%value(E_tot$) - lord%value(E_tot_start$)
  dE_max = 0
  do is = 1, lord%n_slave
    slave => pointer_to_slave(lord, is)
    x = (slave%s - lord%s_start - 0.5_rp * (lord%value(l$) - lord%value(l_active$))) / lord%value(l_active$)
    x = min(1.0_rp, max(0.0_rp, x))
    dE_max = max(dE_max, abs(slave%value(E_tot$) - lord%value(E_tot_start$) - x * dE_ref))
  enddo

  if (lord%slave_status /= multipass_slave$) write (1, '(3a, f16.4)') '"', trim(name), ':dE-Linear"   ABS 1E-3', dE_max

  ! Tracking through the lord is the same as tracking through the slaves.

  do idir = 1, -1, -2
    ix = (3 - idir) / 2
    call init_coord (orb0, [1e-3_rp, 2e-4_rp, -1e-3_rp, 1e-4_rp, 1e-3_rp, 1e-3_rp], lord, &
                                                   merge(upstream_end$, downstream_end$, idir == 1), direction = idir)
    orb_lord = orb0
    call mat_make_unit (mat_lord)
    call track1_bmad (orb_lord, lord, lat%param, mat6 = mat_lord, make_matrix = .true.)

    orb_slave = orb0
    call mat_make_unit (mat_slave)
    do is = merge(1, lord%n_slave, idir == 1), merge(lord%n_slave, 1, idir == 1), idir
      slave => pointer_to_slave(lord, is)
      orb_slave%location = merge(upstream_end$, downstream_end$, idir == 1)
      orb_slave%s = merge(slave%s_start, slave%s, idir == 1)
      call track1_bmad (orb_slave, slave, lat%param, mat6 = mat_slave, make_matrix = .true.)
    enddo

    d_vec(ix) = maxval(abs(orb_slave%vec - orb_lord%vec))
    d_mat(ix) = maxval(abs(mat_slave - mat_lord))
  enddo

  write (1, '(3a, i4)') '"', trim(name), ':N-Kicks"     ABS 0', ubound(lord%rf%steps, 1)
  write (1, '(3a, 2f16.12)') '"', trim(name), ':Lord-Slave-Orbit"  ABS 1E-11', d_vec
  write (1, '(3a, 2f16.12)') '"', trim(name), ':Lord-Slave-Mat"    ABS 1E-10', d_mat
enddo

end subroutine lcavity_slave_test

end program
