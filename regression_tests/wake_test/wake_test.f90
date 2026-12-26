program wake_test

use beam_mod
use bmad

type (lat_struct), target :: lat, lat0
type (ele_struct), pointer :: ele, ele_z1, ele_p1, ele_p2
type (wake_sr_mode_struct), pointer :: w
type (coord_struct) :: orb0
type (coord_struct) :: p1, p2
type (beam_init_struct) :: beam_init
type (bunch_struct) :: bunch, bunch_init, bunch0, bunch2, bunch3
type (bunch_params_struct) bparams

real(rp) dz, z0, p0c_ref(2), dp_lr(2,2), dp_sr(2,2), dt_wake(2), dt_trail(2)

integer i, nargs, n, ie, i0, i1, ib

logical print_extra, err_flag

character(100) :: lat_file

!------------------------------------------

lat_file = 'wake_test.bmad'

print_extra = .false.
nargs = command_argument_count()
if (nargs == 1)then
   call get_command_argument(1, lat_file)
   print *, 'Using ', trim(lat_file)
   print_extra = .true.
elseif (nargs > 1) then
  print *, 'Only one command line arg permitted.'
  call err_exit
endif

call bmad_parser (lat_file, lat0)
call write_bmad_lattice_file('lat2.bmad', lat0)
call bmad_parser('lat2.bmad', lat)

call ran_seed_put(123456)

open (1, file = 'output.now')

!---------------------------------
! Transfer test

ele_z1 => lat%branch(1)%ele(1)   ! z1 element
ele_p1 => lat%ele(1)             ! p1 element
ele_p2 => lat%ele(2)             ! p2 element

write (1, '(a, 2l1, a)') '"Wake-Transfer" STR "', ele_z1%wake%sr == ele_p1%wake%sr, ele_z1%wake%lr == ele_p2%wake%lr, '"'

! Short range wake test.

ele => lat%ele(1)
write (1, '(a, 2i4, f10.2)') '"SR-Size" ABS 0' , &
                size(ele%wake%sr%long), size(ele%wake%sr%trans), ele%wake%sr%z_max

do i = 1, size(ele%wake%sr%trans)
  w => ele%wake%sr%trans(i)
  write (1, '(a, i0, a, 4es14.6, 2i4)') '"SR-T', i, '" ABS 0', &
                                w%amp, w%damp, w%k, twopi*w%phi, w%polarization, w%position_dependence
enddo

do i = 1, size(ele%wake%sr%long)
  w => ele%wake%sr%long(i)
  write (1, '(a, i0, a, 4es14.6, i4)') '"SR-L', i, '" ABS 0', &
                               w%amp, w%damp, w%k, twopi*w%phi, w%position_dependence
enddo

!

z0 = 7e-3_rp

p1%vec = 0
p1%vec(1) = 1e-3
p1%vec(3) = -2e-3
p1%vec(5) = z0

call init_coord (p1, p1%vec, lat%ele(0), element_end = upstream_end$)
call init_coord (p2, p1%vec, lat%ele(0), element_end = upstream_end$)

p1%charge = 1
p2%charge = 0

ele => lat%ele(1)

! Make wake from first particle

ele%wake%sr%long%b_sin = 0
ele%wake%sr%long%b_cos = 0
ele%wake%sr%long%a_sin = 0
ele%wake%sr%long%a_cos = 0
ele%wake%sr%z_ref_long = p1%vec(5)

ele%wake%sr%trans%b_sin = 0
ele%wake%sr%trans%b_cos = 0
ele%wake%sr%trans%a_sin = 0
ele%wake%sr%trans%a_cos = 0
ele%wake%sr%z_ref_trans = p1%vec(5)

call sr_longitudinal_wake_particle (ele, p1)
call sr_transverse_wake_particle (ele, p1)

! Add in a second wake

p1%vec(5) = z0 + lat%particle_start%vec(5)
call sr_longitudinal_wake_particle (ele, p1)
call sr_transverse_wake_particle (ele, p1)

!

dz = -2e-3

do i = 1, 2
  p2%vec = 0
  p2%vec(5) = i*dz + z0
  call sr_longitudinal_wake_particle (ele, p2)
  call sr_transverse_wake_particle (ele, p2)
  write (1, '(a, i0, a, 3es20.9)') '"SR', i, '" REL 1E-8' , p2%vec(2:6:2)
enddo

! Beam tracking

beam_init%n_particle = 100
beam_init%random_engine = 'quasi'
beam_init%a_norm_emit = 3e-9
beam_init%b_norm_emit = 1e-9
beam_init%dPz_dz = 0.0
beam_init%bunch_charge = 1 !100.0e-12
beam_init%sig_pz = 1e-12
beam_init%sig_z = 5.99585e-3  ! 200 ps * cLight

call init_bunch_distribution (lat%ele(0), lat%param, beam_init, 0, bunch_init)
bunch = bunch_init

call calc_bunch_params(bunch_init, bparams, err_flag)
write (1, '(a, 6es16.8)') '"BP-Charge" ABS 1E-8', bparams%charge_live, bparams%charge_tot
write (1, '(a, 6es16.8)') '"BP-ST" ABS 1E-8', bparams%s, bparams%t
write (1, '(a, 6es16.8)') '"BP-Centroid" ABS 1E-8', bparams%centroid%vec
write (1, '(a, 6es16.8)') '"BP-Sig1" ABS 1E-8', bparams%sigma(1,:)
write (1, '(a, 6es16.8)') '"BP-Sig2" ABS 1E-8', bparams%sigma(2,:)
write (1, '(a, 6es16.8)') '"BP-Sig3" ABS 1E-8', bparams%sigma(3,:)
write (1, '(a, 6es16.8)') '"BP-Sig4" ABS 1E-8', bparams%sigma(4,:)
write (1, '(a, 6es16.8)') '"BP-Sig5" ABS 1E-8', bparams%sigma(5,:)
write (1, '(a, 6es16.8)') '"BP-Sig6" ABS 1E-8', bparams%sigma(6,:)
write (1, '(a, 6es16.8)') '"BP-Amode" ABS 1E-8', bparams%a%beta, bparams%a%alpha, bparams%a%emit, bparams%a%norm_emit
write (1, '(a, 6es16.8)') '"BP-Bmode" ABS 1E-8', bparams%b%beta, bparams%b%alpha, bparams%b%emit, bparams%b%norm_emit
write (1, '(a, 6es16.8)') '"BP-Xmode" ABS 1E-8', bparams%x%beta, bparams%x%alpha, bparams%x%emit, bparams%x%norm_emit
write (1, '(a, 6es16.8)') '"BP-Ymode" ABS 1E-8', bparams%y%beta, bparams%y%alpha, bparams%y%emit, bparams%y%norm_emit
write (1, '(a, 6es16.8)') '"BP-Zmode" ABS 1E-8', bparams%z%beta, bparams%z%alpha, bparams%z%emit, bparams%z%norm_emit

!

call track1_bunch (bunch, ele, err_flag)

bmad_com%sr_wakes_on = .false.
bunch0 = bunch_init
call track1_bunch (bunch0, ele, err_flag)

write (1, '(a, 6es18.9)') '"SR-P20" REL 1E-8', bunch%particle(20)%vec - bunch0%particle(20)%vec
write (1, '(a, 6es18.9)') '"SR-P40" REL 1E-8', bunch%particle(40)%vec - bunch0%particle(40)%vec

! Long range wake test

ele => lat%ele(2)

bunch = bunch_init

do n = 1, 3
  call track1_bunch (bunch, ele, err_flag)
  do i = 1, size(bunch%particle)
    bunch%particle(i)%t = bunch%particle(i)%t + 1e-7
  enddo
enddo

bmad_com%lr_wakes_on = .false.

bunch0 = bunch_init

do n = 1, 3
  call track1_bunch (bunch0, ele, err_flag)
  do i = 1, size(bunch0%particle)
    bunch0%particle(i)%t = bunch0%particle(i)%t + 1e-7
  enddo
enddo

write (1, '(a, 6es18.9)') '"LR-P20" ABS 1E-19' , bunch%particle(20)%vec - bunch0%particle(20)%vec
write (1, '(a, 6es18.9)') '"LR-P40" ABS 1E-19' , bunch%particle(40)%vec - bunch0%particle(40)%vec

! Long range wake with superimposed element.

bmad_com%lr_wakes_on = .true.
ele => lat%ele(3)

bunch2 = bunch_init

do n = 1, 3
  do ie = 3, 5
    call track1_bunch (bunch2, lat%ele(ie), err_flag)
  enddo
  do i = 1, size(bunch2%particle)
    bunch2%particle(i)%t = bunch2%particle(i)%t + 1e-7
  enddo
enddo

write (1, '(a, 6es18.9)') '"dB-LR-Pipe-P20" ABS 1E-20' , dvec(bunch2%particle(20)%vec - bunch%particle(20)%vec)
write (1, '(a, 6es18.9)') '"dB-LR-Pipe-P40" ABS 1E-20' , dvec(bunch2%particle(40)%vec - bunch%particle(40)%vec)

! Long range wake in rf cavity

bunch0 = bunch_init
do n = 1, 3
  call track1_bunch (bunch0, lat%ele(6), err_flag)
enddo

bunch2 = bunch_init
do n = 1, 3
  call track1_bunch (bunch2, lat%ele(7), err_flag)
enddo

bunch2%particle%vec(5) = bunch2%particle%vec(5) - 6d-17       ! Correction due to rf2 having finite length
bunch2%particle%vec(6) = bunch2%particle%vec(6) + 6.9414d-12  ! Correction due to rf2 having finite length

write (1, '(a, 6es18.9)') '"dB-LR-RF-P20" ABS 1E-15' , dvec(bunch2%particle(20)%vec - bunch0%particle(20)%vec)
write (1, '(a, 6es18.9)') '"dB-LR-RF-P40" ABS 1E-15' , dvec(bunch2%particle(40)%vec - bunch0%particle(40)%vec)

!---------------------------------
! Sort test

bunch%particle(1)%state = lost$
bunch%particle(3)%state = lost$
bunch%particle(10)%state = lost$
call order_particles_in_z (bunch)

do i = 1, size(bunch%particle) - 1
  i0 = bunch%ix_z(i)
  i1 = bunch%ix_z(i+1)

  if (bunch%particle(i1)%state /= alive$) then
    if (i /= bunch%n_live) then
      print *, 'Sort problem1'
      call err_exit
    endif
    exit
  endif

  if (bunch%particle(i0)%vec(5) < bunch%particle(i1)%vec(5)) then
    print *, 'Sort problem2'
    call err_exit
  endif
enddo

!------------------------------------------------------------------
! SR z_long wake test

ele => lat%branch(2)%ele(1)
bunch = bunch_init
bmad_com%sr_wakes_on = .true.
call track1_bunch (bunch, ele, err_flag)

write (1, '(a, 6es18.9)') '"SRZ-A" REL 1E-8', bunch%particle(1:5)%vec(6) - bunch_init%particle(1:5)%vec(6)
write (1, '(a, 6es18.9)') '"SRZ-B" REL 1E-8', bunch%particle(21:25)%vec(6) - bunch_init%particle(21:25)%vec(6)

!------------------------------------------------------------------
! Wakes in an accelerating lcavity.
! The wake kick is applied at the cavity center where the particle reference momentum is not the
! element (exit) reference momentum. The momentum kick (dpx * p0c) must not depend upon which
! reference momentum the particle coordinates are normalized to.

ele => lat%branch(3)%ele(1)
bmad_com%lr_wakes_on = .true.
bmad_com%sr_wakes_on = .true.
p0c_ref = [ele%value(p0c_start$), ele%value(p0c$)]

do n = 1, 2
  ! Long range: A leading bunch at x = 1 mm excites the mode.
  ! A trailing bunch a quarter period behind gets kicked.
  ele%wake%lr%mode%b_sin = 0;  ele%wake%lr%mode%b_cos = 0
  ele%wake%lr%mode%a_sin = 0;  ele%wake%lr%mode%a_cos = 0
  ele%wake%lr%t_ref = 0

  call reallocate_bunch(bunch3, 1)
  bunch3%n_live = 1
  bunch3%ix_z = 1
  do i = 1, 2
    call init_coord (bunch3%particle(1), [1d-3*(2-i), 0d0, 0d0, 0d0, 0d0, 0d0], ele, upstream_end$)
    bunch3%particle(1)%p0c = p0c_ref(n)
    bunch3%particle(1)%charge = 1d-9
    bunch3%particle(1)%t = (i-1) * 0.25_rp / ele%wake%lr%mode(1)%freq
    call track1_lr_wake (bunch3, ele)
  enddo
  dp_lr(:,n) = [bunch3%particle(1)%vec(2), bunch3%particle(1)%vec(6)] * p0c_ref(n)

  ! Short range transverse.
  ele%wake%sr%trans%b_sin = 0;  ele%wake%sr%trans%b_cos = 0
  ele%wake%sr%trans%a_sin = 0;  ele%wake%sr%trans%a_cos = 0
  call reallocate_bunch(bunch3, 2)
  do i = 1, 2
    call init_coord (bunch3%particle(i), [1d-3*(2-i), 0d0, 0d0, 0d0, -(i-1)*1d-3, 0d0], ele, upstream_end$)
    bunch3%particle(i)%p0c = p0c_ref(n)
    bunch3%particle(i)%charge = 1d-9
  enddo
  ele%wake%sr%z_ref_trans = bunch3%particle(1)%vec(5)
  call sr_transverse_wake_particle (ele, bunch3%particle(1))
  call sr_transverse_wake_particle (ele, bunch3%particle(2))
  dp_sr(:,n) = [bunch3%particle(2)%vec(2), bunch3%particle(2)%vec(4)] * p0c_ref(n)
enddo

write (1, '(a, 4es18.9)') '"LCAV-LR-dP" REL 1E-8', dp_lr
write (1, '(a, 4es18.9)') '"LCAV-SR-dP" REL 1E-8', dp_sr
if (print_extra) print '(a, 2f12.1)', 'p0c start/end:', p0c_ref

!------------------------------------------------------------------
! Short-range wake in a low energy lcavity. The wake kick changes the trailing particle's energy and,
! at 7 MeV, its velocity and so its arrival time at the cavity exit. The particle that loses energy
! arrives later. bmad_standard tracking used the velocity from before the wake kick, which gave a
! time shift of the wrong sign. It must agree with runge_kutta tracking.

bmad_com%lr_wakes_on = .false.

do ib = 1, 2  ! branch 4: bmad_standard, branch 5: runge_kutta
  ele => lat%branch(3+ib)%ele(1)
  do n = 1, 2
    bmad_com%sr_wakes_on = (n == 2)
    call reallocate_bunch(bunch3, 2)
    do i = 1, 2
      call init_coord (bunch3%particle(i), [0d0, 0d0, 0d0, 0d0, -(i-1)*1d-3, 0d0], ele, upstream_end$)
      bunch3%particle(i)%charge = 1d-9
    enddo
    call track1_bunch (bunch3, ele, err_flag)
    dt_trail(n) = bunch3%particle(2)%t - bunch3%particle(1)%t
  enddo
  dt_wake(ib) = dt_trail(2) - dt_trail(1)
enddo

write (1, '(a, 2es18.9)') '"LCAV-SR-dt" REL 1E-6', dt_wake
if (print_extra) print '(a, 2es14.6)', 'Wake arrival time shift, bmad_standard, runge_kutta:', dt_wake

!------------------------------------------------------------------
! A wake kick that leaves a particle with zero or negative momentum must mark it as lost. The
! self-wake of the leading, high charge, particle reverses its momentum. The trailing particle survives.

bmad_com%sr_wakes_on = .true.
ele => lat%branch(4)%ele(1)
call reallocate_bunch(bunch3, 2)
do i = 1, 2
  call init_coord (bunch3%particle(i), [0d0, 0d0, 0d0, 0d0, -(i-1)*5d-3, 0d0], ele, upstream_end$)
enddo
bunch3%particle%charge = [1d-7, 1d-12]
call order_particles_in_z (bunch3)
call track1_sr_wake (bunch3, ele)
write (1, '(a, 2i4)') '"SR-Lost-Pz" ABS 0', bunch3%particle%state

!------------------------------------------------------------------
contains

! vec(6) is much larger than the other components so rescale to be of the same magnitude

function dvec(vec_in) result (vec_out)
real(rp) vec_in(6), vec_out(6)
vec_out = vec_in
vec_out(6) = 1d-4 * vec_in(6)
end function dvec

end program
