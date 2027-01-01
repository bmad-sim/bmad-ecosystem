!+
! See the paper:
!   "Coherent Synchrotron Radiation Simulations for Off-Axis Beams Using the Bmad Toolkit"
!   D. Sagan & C. Mayes
!   Proceedings of IPAC2017, Copenhagen, Denmark THPAB076
!   https://accelconf.web.cern.ch/ipac2017/papers/thpab076.pdf
!-

module csr_and_space_charge_mod

use beam_utils
use bmad_interface
use spline_mod
use super_recipes_mod, only: super_zbrent
use open_spacecharge_mod
use csr3d_mod, only: csr3d_steady_state_solver

! csr_ele_info_struct holds info for a particular lattice element
! The centroid "chord" is the line from the centroid position at the element entrance to
! the centroid position at the element exit end.

type csr_ele_info_struct
  type (ele_struct), pointer :: ele            ! lattice element
  type (coord_struct) orbit0, orbit1           ! centroid orbit at entrance/exit ends
  type (floor_position_struct) floor0, floor1  ! Floor position of centroid at entrance/exit ends. %w is not the centroid direction.
  real(rp) :: dir0(3) = 0, dir1(3) = 0         ! Unit vectors (floor coords) of centroid motion at entrance/exit ends.
  type (spline_struct) spline_x, spline_y      ! Splines for centroid orbit transverse to the chord as a function of distance
                                               !   along the chord. The splines are zero at the ends by construction.
  real(rp) :: w_chord(3,3) = 0                 ! Columns are the chord frame (x, y, s) axes in floor coordinates.
                                               !   The s-axis points along the direction of motion.
  real(rp) L_chord                             ! Chord Length. Negative if bunch moves backwards in element.
  real(rp) dL_s                                ! L_s(of element) - L_chord
  real(rp) :: dr_jump(3) = 0                   ! Centroid position discontinuity (floor coords) across the element. Nonzero for match
                                               !   elements and zero length elements like gkickers. These have %L_chord = 0.
  real(rp) :: theta_end = 0                    ! Max of the centroid end angles with respect to the chord.
  ! Sums over the elements between this one and the kicked element, both excluded. See csr_kick_ele_setup.
  real(rp) :: dL_sum = 0                       ! Sum of dL_s + L_chord * (1 - c_s)
  real(rp) :: L_cos_sum = 0                    ! Sum of L_chord * c_s
  real(rp) :: L_sin_sum(2) = 0                 ! Sum of L_chord * [c_x, c_y]
  real(rp) :: dtheta_max = 0                   ! Max angle between the chord and the chord of the kicked element.
  real(rp) :: dr_shift(3) = 0                  ! Shift of the centroid position (floor coords) that removes the orbit discontinuities
                                               !   between this element and the kicked element. See csr_kick_ele_setup.
  real(rp) :: dL_perp_sum = 0                  ! Sum of csr_perp_len over the elements between this one and the kicked element, both
                                               !   excluded. Only used with image charges. See csr_perp_sum_calc.
  logical :: large_angle = .false.             ! theta_end > csr_spline_theta_max and not yet warned about? See csr_spline_slope.
end type

! Beyond this angle between the centroid direction at an element end and the centroid chord, the spline
! end slope is not tan(angle). See csr_spline_slope. If changed, also change the warning in csr_large_angle_warn.

real(rp), parameter, private :: csr_spline_theta_max = pi / 6

! Elements already warned about in csr_large_angle_warn. Used so the warning is only issued once per element.
! Each entry is the element name, lattice location, angle in degrees, and lattice file name.

character(500), allocatable, private :: csr_large_angle_warned(:)

type csr_bunch_slice_struct  ! Structure for a single particle bin.
  real(rp) :: x0 = 0, y0 = 0 ! Transverse center of the particle distrubution
  real(rp) :: z0_edge = 0    ! Left (min z) edge of bin
  real(rp) :: z1_edge = 0    ! Right (max z) edge of bin
  real(rp) :: z_center = 0   ! z at center of bin.
  real(rp) :: sig_x = 0      ! particle's RMS width
  real(rp) :: sig_y = 0      ! particle's RMS width
  real(rp) :: charge = 0     ! charge of the particles
  real(rp) :: dcharge_density_dz = 0      ! Charge density gradient 
  real(rp) :: edge_dcharge_density_dz = 0 ! gradient between this and preceeding bin. [Evaluated at bin edge.]
  real(rp) :: kick_csr = 0                ! CSR kick
  real(rp) :: coef_lsc_plus(0:2,0:2) = 0  ! LSC Kick coefs.
  real(rp) :: coef_lsc_minus(0:2,0:2) = 0 ! LSC Kick coefs.
  real(rp) :: kick_lsc = 0
  real(rp) :: n_particle = 0 ! Number of particles in slice can be a fraction since particles span multiple bins.
end type

! csr_kick1_struct stores the CSR kick, kick integral etc. for a given source and kick positions.
! This structure also holds info on parameters that go into the kick calculation.
! Since an integration step involves one kick position and many source positions,
! the information that is only kick position dependent is held in the csr_struct and
! the csr_struct holds an array of csr_kick1_structs, one for each dz.

type csr_kick1_struct ! Sub-structure for csr calculation cache
  real(rp) I_csr            ! Kick integral.
  real(rp) I_int_csr        ! Integrated Kick integral.
  real(rp) I_int_image      ! Image charge kick integral integrated from %dz_particles to %dz_particles + bin width.
                            !   See image_charge_int_calc.
  real(rp) L_vec(3)         ! L vector in global coordinates.
  real(rp) L                ! Distance between source and kick points.
  real(rp) dL               ! = epsilon_L = Ls - L
  real(rp) dz_particles     ! Kicked particle - source particle position at constant time.
  real(rp) s_chord_source   ! Source point coordinate along chord.
  real(rp) ang_sl2          ! theta_sl^2. theta_sl = angle between velocity of particle at source pt and L
  real(rp) ang_sl_lk        ! Dot product of the (2D) theta_sl and theta_lk angle vectors. For an orbit in a plane this is the
                            !   ordinary product. theta_lk = angle between L and velocity of kicked particle.
  real(rp) dir_s(3)         ! Direction of motion of the source particle in global coordinates.
  integer ix_ele_source     ! Source element index.
  type (floor_position_struct) floor_s  ! Floor position of source pt
end type

type csr_particle_position_struct
  real(rp) :: r(3)       ! particle position
  real(rp) :: charge     ! particle charge
end type

type csr_struct           ! Structurture for binning particle averages
  real(rp) gamma, gamma2        ! Relativistic gamma factor.
  real(rp) beta                 ! Relativistic beta factor.
  real(rp) :: dz_slice = 0      ! Bin width
  real(rp) ds_track_step        ! True step size
  real(rp) s_kick               ! Kick point longitudinal location (element ref coords) from entrance end
  real(rp) s_chord_kick         ! Kick point along beam centroid line
  real(rp) dL_s_kick            ! = dspline_len(0, s_chord_kick, kick element spline). Ls - L_chord up to the kick pt.
  real(rp) y_source             ! Distance of the (image) source particle from the centroid orbit along n_plate.
  real(rp) :: n_plate(3) = 0    ! Unit normal (global coords) of the shielding plates. See csr_plate_calc.
  real(rp) :: dL_perp_kick = 0  ! csr_perp_len from the kick element entrance to the kick point.
  integer :: ix_perp0 = 0, ix_perp1 = 0 ! Range of elements where %eleinfo(:)%dL_perp_sum is valid. See csr_perp_sum_calc.
  real(rp) dir_k(3)             ! Direction of centroid motion at the kick point in global coordinates.
  logical :: plate_warn = .false. ! Already warned about shielding with a nonplanar orbit in this element?
  real(rp) kick_factor          ! Coefficient to scale the kick. = step_factor * image charge factor.
  real(rp) :: step_factor = 1   ! Trapezoidal weight of the step: 1/2 at the first and last steps of an element, 1 otherwise.
  real(rp) actual_track_step    ! ds_track_step scaled by Length_centroid_orbit / Length_element ratio
  real(rp) x0_bunch, y0_bunch   ! Bunch centroid
  type(floor_position_struct) floor_k   ! Floor coords at kick point
  integer species                       ! Particle type
  integer ix_ele_kick                   ! Same as element being tracked through.
  type (csr_bunch_slice_struct), allocatable :: slice(:)    ! slice(i) refers to the i^th bunch slice.
  type (csr_kick1_struct), allocatable :: kick1(:)          ! kick1(i) referes to the kick between two slices i bins apart.
  type (csr_ele_info_struct), allocatable :: eleinfo(:)     ! Element-by-element information.
  type (ele_struct), pointer :: kick_ele                    ! Element where the kick pt is == ele tracked through.
  type (mesh3d_struct) :: mesh3d
  type (csr_particle_position_struct), allocatable :: position(:)
end type

! Used to pass state to the ddz_calc_csr callback without host association (which would force
! a stack trampoline and an executable stack). See s_source_calc.
type (csr_kick1_struct), pointer, private :: csr_kick1_ptr
type (csr_struct), pointer, private :: csr_csr_ptr
type (csr_ele_info_struct), pointer, private :: csr_einfo_s_ptr
!$OMP THREADPRIVATE(csr_kick1_ptr, csr_csr_ptr, csr_einfo_s_ptr)

private csr_spline_slope, csr_large_angle_warn, csr_centroid_r, csr_centroid_dir, csr_centroid_curvature, csr_angle_calc
private csr_plate_calc, csr_perp_sum_calc, csr_perp_len

contains

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine track1_bunch_csr (bunch, ele, centroid, err, s_start, s_end, bunch_track)
!
! Routine to track a bunch of particles through an element with csr radiation effects.
!
! Input:
!   bunch         -- Bunch_struct: Starting bunch position.
!   ele           -- Ele_struct: The element to track through. Must be part of a lattice.
!   centroid(0:)  -- coord_struct, Approximate beam centroid orbit for the lattice branch.
!                      Calculate this before beam tracking by tracking a single particle.
!   s_start       -- real(rp), optional: Starting position relative to ele. Default = 0
!   s_end         -- real(rp), optional: Ending position. Default is ele length.
!   bunch_track   -- bunch_track_struct, optional: Existing tracks. If bunch_track%n_pt = -1 then
!                        Overwrite any existing track.
!
! Output:
!   bunch       -- Bunch_struct: Ending bunch position.
!   err         -- Logical: Set true if there is an error. EG: Too many particles lost.
!   bunch_track -- bunch_track_struct, optional: track information if the tracking method does
!                        tracking step-by-step. When tracking through multiple elements, the 
!                        trajectory in an element is appended to the existing trajectory. 
!-

subroutine track1_bunch_csr (bunch, ele, centroid, err, s_start, s_end, bunch_track)

implicit none

type (bunch_struct), target :: bunch
type (coord_struct), pointer :: pt, c0
type (ele_struct), target :: ele
type (bunch_track_struct), optional :: bunch_track
type (branch_struct), pointer :: branch
type (ele_struct) :: runt
type (ele_struct), pointer :: ele0
type (csr_struct), target :: csr
type (csr_ele_info_struct), pointer :: eleinfo
type (coord_struct), target :: centroid(0:)

real(rp), optional :: s_start, s_end
real(rp) s0_step, ds_step

integer i, j, n, ie, ns, nb, n_step, n_live, i_step
integer :: iu_wake

character(*), parameter :: r_name = 'track1_bunch_csr'
logical err, err_flag

! Init

err = .true.
csr%kick_ele => ele    ! Element where the kick pt is == ele tracked through.
branch => pointer_to_branch(ele)

if (ele%space_charge_method == fft_3d$) then
  c0 => centroid(ele%ix_ele)
  call convert_pc_to((1+c0%vec(6)) * c0%p0c, c0%species, gamma = csr%mesh3d%gamma)
  csr%mesh3d%nhi = space_charge_com%space_charge_mesh_size
endif

if (centroid(ele%ix_ele)%state /= alive$) then
  call out_io (s_error$, r_name, &
          'CENTROID REFERENCE PARTICLE FOR CSR SPACE CHARGE CALC HAS BEEN LOST AT ELEMENT: ' // ele_full_name(ele), &
          'THE CALCULATION CANNOT BE DONE.', &
          'ALL PARTICLES IN THE BUNCH WILL BE MARKED AS LOST.')
  bunch%particle%state = lost$
  return
endif

! No CSR for a zero length element.
! And taylor elements get ignored.

if (ele%value(l$) == 0 .or. ele%key == taylor$) then
  call track1_bunch_hom (bunch, ele)
  err = .false.
  return
endif

! n_step is the number of steps to take when tracking through the element.
! csr%ds_step is the true step length.

if (ele%csr_method == one_dim$ .and. (ele%key == wiggler$ .or. ele%key == undulator$) .and. &
                                (ele%field_calc == planar_model$ .or. ele%field_calc == helical_model$)) then
  call out_io (s_warn$, r_name, 'CALCULATION OF CSR EFFECTS IN PLANAR OR HELICAL MODEL WIGGLERS MAY BE INVALID SINCE', &
                                'CSR TRACKING USES A SPLINE FIT FOR THE CENTROID ORBIT WHICH IS INACCURATE FOR A WIGGLING ORBIT.', &
                                'FOR: ' // ele%name)
endif

if (space_charge_com%n_bin <= space_charge_com%particle_bin_span + 1) then
  if (space_charge_com%n_bin == 0) then
    call out_io (s_error$, r_name, &
            'SPACE_CHARGE_COM%N_BIN IS ZERO WHICH INDICATES THAT THE SPACE_CHARGE_COM STRUCTURE HAS NOT BEEN SET BY THE USER.', &
            'ALL PARTICLES IN THE BUNCH WILL BE MARKED AS LOST.')
  else
    call out_io (s_error$, r_name, &
            'SPACE_CHARGE_COM%N_BIN (= \i0\) MUST BE GREATER THAN SPACE_CHARGE_COM%PARTICLE_BIN_SPAN+1 (= \i0\+1)!', &
            'ALL PARTICLES IN THE BUNCH WILL BE MARKED AS LOST.', &
             i_array = [space_charge_com%n_bin, space_charge_com%particle_bin_span])
  endif
  bunch%particle%state = lost$
  return
endif

! make sure that ele_len / track_step is an integer.

call csr_track_step_calc (ele, n_step, csr%ds_track_step, err_flag)
if (err_flag) return

! Calculate beam centroid info at element edges, etc.

n = min(ele%ix_ele+10, branch%n_ele_track)
allocate (csr%eleinfo(0:n))

call csr_ele_geometry_calc (ele, centroid, csr, 0, n, err_flag)
if (err_flag) return

! The 1-dim CSR and slice space charge calculations assume that the centroid moves forward through
! the element where the kick is applied. An element where the centroid takes a backstep (EG an off-center beam
! in a patch with a pitch) is treated like a zero length element.

if (csr%eleinfo(ele%ix_ele)%L_chord < 0) then
  call out_io (s_warn$, r_name, 'BEAM CENTROID TAKES A BACKSTEP THROUGH ELEMENT: ' // ele_full_name(ele), &
                                'NO CSR OR SPACE CHARGE KICKS WILL BE APPLIED IN THIS ELEMENT.')
  call track1_bunch_hom (bunch, ele)
  err = .false.
  return
endif

!

csr%species = bunch%particle(1)%species
call csr_kick_ele_setup (ele, csr)

eleinfo => csr%eleinfo(ele%ix_ele)

! The spline of the element tracked through is used for the kick weight and the kick point geometry.
! Other elements are checked when used by the source point search. See s_source_calc.

if (eleinfo%large_angle) then
  call csr_large_angle_warn (eleinfo)
  eleinfo%large_angle = .false.
endif

call save_a_bunch_step (ele, bunch, bunch_track, s_start)

!----------------------------------------------------------------------------------------
! Loop over the tracking steps
! runt is the element that is tracked through at each step.

do i_step = 0, n_step

  ! track through the runt

  if (i_step /= 0) then
    call element_slice_iterator (ele, branch%param, i_step, n_step, runt, s_start, s_end)
    call track1_bunch_hom (bunch, runt)
  endif

  s0_step = i_step * csr%ds_track_step
  if (present(s_start)) s0_step = s0_step + s_start

  ! Cannot do a realistic calculation if there are less particles than bins

  n_live = count(bunch%particle%state == alive$)
  if (n_live < space_charge_com%n_bin) then
    call out_io (s_error$, r_name, 'NUMBER OF LIVE PARTICLES: \i0\ ', &
                          'LESS THAN NUMBER OF BINS FOR CSR CALC.', &
                          'AT ELEMENT: ' // trim(ele%name) // '  [# \i0\] ', &
                          i_array = [n_live, ele%ix_ele ])
    return
  endif

  call csr_bin_particles (ele, bunch%particle, csr, err_flag); if (err_flag) return

  ! The energy at the kick point and the position of the kick point on the centroid orbit.

  call csr_kick_point_calc (ele, s0_step, csr)

  ! ns = 0 is the unshielded kick.

  csr%step_factor = 1
  if (i_step == 0 .or. i_step == n_step) csr%step_factor = 0.5_rp

  if (ele%space_charge_method == slice$ .or. ele%csr_method == one_dim$) then
    do ns = 0, space_charge_com%n_shield_images
      ! The factor of -1^ns accounts for the sign of the image currents
      ! Take into account that at the endpoints we are only putting in a half kick.
      ! The factor of two is due to there being image currents both above and below.

      csr%kick_factor = (-1)**ns * csr%step_factor
      if (ns /= 0) csr%kick_factor = 2 * csr%kick_factor

      csr%y_source = ns * space_charge_com%beam_chamber_height

      ! The plate orientation depends upon the source points that were found in the ns = 0 calculation.

      if (ns == 1) call csr_plate_calc (csr)

      call csr_bin_kicks (ele, s0_step, csr, err_flag)
      if (err_flag) return
    enddo
  endif

  ! Give particles a kick

  call csr_and_sc_apply_kicks (ele, csr, bunch%particle)

  call save_a_bunch_step (ele, bunch, bunch_track, s0_step)

  ! Record wake to file?

  if (space_charge_com%diagnostic_output_file /= '') then
    iu_wake = lunget()
    open (iu_wake, file = space_charge_com%diagnostic_output_file, access = 'append')
    if (i_step == 0) then
      write (iu_wake, '(a)') '!------------------------------------------------------------'
      write (iu_wake, '(a, i6, 2x, a)') '! ', ele%ix_ele, trim(ele%name)
    endif
    write (iu_wake, '(a)') '!#-----------------------------'
    write (iu_wake, '(a, i4, f12.6)') '! Step index:', i_step
    write (iu_wake, '(a, f12.6)') '! S-position:', s0_step
    write (iu_wake, '(a)') '!         Z   Charge/Meter    CSR_Kick/m       I_CSR/m      S_Source' 
    if (allocated(csr%kick1)) then
      ! Note: csr%kick_factor is not used here since it includes the image charge factor of the last image.
      ds_step = csr%step_factor * csr%actual_track_step
      do j = 1, space_charge_com%n_bin
        ele0 => branch%ele(csr%kick1(j)%ix_ele_source)
        write (iu_wake, '(f14.10, 4es14.6)') csr%slice(j)%z_center, &
                    csr%slice(j)%charge/csr%dz_slice, csr%slice(j)%kick_csr/ds_step, &
                    csr%kick1(j)%I_csr/ds_step, ele0%s_start + csr%kick1(j)%s_chord_source
      enddo
    elseif (i_step == 0) then
      write (iu_wake, '(a)') 'Note: CSR wake not calculated for element: ' // ele%name
      write (iu_wake, '(a)') '      Check settings of ele%space_charge_method and ele%csr_method.'
    endif
    close (iu_wake)
  endif

enddo

err = .false.

end subroutine track1_bunch_csr

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine csr_track_step_calc (ele, n_step, ds_track_step, err_flag)
!
! Routine to calculate the number of steps and the step length used for tracking through an element
! with CSR and/or space charge. The step length is such that the element length is an integer 
! number of steps.
!
! Input:
!   ele           -- ele_struct: Element to track through.
!
! Output:
!   n_step        -- integer: Number of steps.
!   ds_track_step -- real(rp): Step length along the reference orbit. 
!   err_flag      -- logical: Set True if neither ele%value(csr_ds_step$) nor 
!                      space_charge_com%ds_track_step is set. False otherwise.
!-

subroutine csr_track_step_calc (ele, n_step, ds_track_step, err_flag)

implicit none

type (ele_struct) ele
real(rp) ds_track_step
integer n_step
logical err_flag

character(*), parameter :: r_name = 'csr_track_step_calc'

!

err_flag = .true.
n_step = 0

ds_track_step = ele%value(csr_ds_step$)
if (ds_track_step == 0) ds_track_step = space_charge_com%ds_track_step
if (ds_track_step == 0) then
  call out_io (s_fatal$, r_name, 'NEITHER SPACE_CHARGE_COM%DS_TRACK_STEP NOR CSR_TRACK_STEP FOR THIS ELEMENT ARE SET! ' // ele%name)
  if (global_com%exit_on_error) call err_exit
  return
endif

n_step = max (1, nint(ele%value(l$) / ds_track_step))
ds_track_step = ele%value(l$) / n_step
err_flag = .false.

end subroutine csr_track_step_calc

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine csr_ele_geometry_calc (ele, centroid, csr, ix_ele0, ix_ele1, err_flag)
!
! Routine to calculate the beam centroid geometry (chord, splines, etc.) for a range of elements.
! The geometry of element i uses the exit end of element i-1 so, if ix_ele0 > 0, csr%eleinfo(ix_ele0-1)
! must have been calculated previously.
!
! Input:
!   ele           -- ele_struct: The element being tracked through. Used to locate the lattice branch.
!   centroid(0:)  -- coord_struct, Approximate beam centroid orbit for the lattice branch.
!   csr           -- csr_struct: 
!     %eleinfo(0:)     -- Must be allocated with an upper bound of at least ix_ele1.
!   ix_ele0       -- integer: Index of first element to calculate the geometry for.
!   ix_ele1       -- integer: Index of last element to calculate the geometry for.
!
! Output:
!   csr           -- csr_struct: 
!     %eleinfo(ix_ele0:ix_ele1)  -- Centroid geometry.
!   err_flag      -- logical: Set True if there is an error. False otherwise.
!-

subroutine csr_ele_geometry_calc (ele, centroid, csr, ix_ele0, ix_ele1, err_flag)

implicit none

type (ele_struct), target :: ele
type (coord_struct), target :: centroid(0:)
type (csr_struct), target :: csr
type (branch_struct), pointer :: branch
type (ele_struct), pointer :: s_ele
type (csr_ele_info_struct), pointer :: eleinfo
type (floor_position_struct) floor

real(rp) vec(6), theta0, theta1, pz, r_chord(3), v0(3), v1(3)
integer ix_ele0, ix_ele1, i
logical err_flag, parallel0, parallel1, has_jump

character(*), parameter :: r_name = 'csr_ele_geometry_calc'

!

err_flag = .false.
branch => pointer_to_branch(ele)

do i = ix_ele0, ix_ele1
  eleinfo => csr%eleinfo(i)
  eleinfo%ele => branch%ele(i)  ! Pointer to the P' element
  s_ele => eleinfo%ele
  eleinfo%orbit1 = centroid(i)
  vec = eleinfo%orbit1%vec

  ! The centroid is in the coordinates of the exit end. For a patch, coords_local_curvilinear_to_floor uses the
  ! coordinates set by %value(ref_coords$), which may be those of the entrance end. So it cannot be used here.

  if (s_ele%key == patch$) then
    eleinfo%floor1 = s_ele%floor
    eleinfo%floor1%r = s_ele%floor%r + matmul(s_ele%floor%w, [vec(1), vec(3), 0.0_rp])
  else
    floor%r = [vec(1), vec(3), s_ele%value(l$)]
    eleinfo%floor1 = coords_local_curvilinear_to_floor (floor, s_ele)
  endif

  ! Direction of centroid motion. If the particle has zero momentum (EG: beginning of an e_gun), use the ref direction.

  pz = sqrt(max(0.0_rp, (1 + vec(6))**2 - vec(2)**2 - vec(4)**2))
  if (pz == 0) pz = 1
  eleinfo%dir1 = matmul(eleinfo%floor1%w, [vec(2), vec(4), pz])
  eleinfo%dir1 = eleinfo%dir1 / norm2(eleinfo%dir1)

  if (i == 0) then
    eleinfo%floor0   = csr%eleinfo(i)%floor1
    eleinfo%dir0     = csr%eleinfo(i)%dir1
    eleinfo%orbit0   = csr%eleinfo(i)%orbit1
  else
    eleinfo%floor0   = csr%eleinfo(i-1)%floor1
    eleinfo%dir0     = csr%eleinfo(i-1)%dir1
    eleinfo%orbit0   = csr%eleinfo(i-1)%orbit1
  endif

  ! A match element, or an element of zero length like a gkicker, can have an orbit discontinuity. This is not motion of the
  ! beam along the orbit. So the element is treated as having zero chord length, like a marker, and the centroid
  ! positions are shifted to remove the discontinuity. See csr_kick_ele_setup. Any angle discontinuity is ignored.
  ! With a zero length patch the coordinates change so the beam can move through a finite distance.

  has_jump = (s_ele%key == match$ .or. (s_ele%value(l$) == 0 .and. s_ele%key /= patch$ .and. &
                                                  s_ele%key /= floor_shift$ .and. s_ele%key /= fiducial$))

  r_chord = eleinfo%floor1%r - eleinfo%floor0%r
  eleinfo%dr_jump = 0
  if (has_jump) then
    eleinfo%dr_jump = r_chord
    r_chord = 0
  endif

  eleinfo%L_chord = norm2(r_chord)
  if (eleinfo%L_chord < 1d-8) then   ! 1d-8 is rather arbitrary.
    r_chord = eleinfo%dir1
  else
    r_chord = r_chord / eleinfo%L_chord
  endif

  ! Chord frame. The chord x-axis is in the plane perpendicular to the element ref frame y-axis or, if the chord is 
  ! nearly parallel to the y-axis, perpendicular to the z-axis.

  eleinfo%w_chord(:,1) = cross_product(eleinfo%floor0%w(:,2), r_chord)
  if (norm2(eleinfo%w_chord(:,1)) < 0.1_rp) eleinfo%w_chord(:,1) = cross_product(eleinfo%floor0%w(:,3), r_chord)
  eleinfo%w_chord(:,1) = eleinfo%w_chord(:,1) / norm2(eleinfo%w_chord(:,1))
  eleinfo%w_chord(:,2) = cross_product(r_chord, eleinfo%w_chord(:,1))
  eleinfo%w_chord(:,3) = r_chord

  if (eleinfo%L_chord < 1d-8) then
    eleinfo%spline_x = spline_struct()
    eleinfo%spline_y = spline_struct()
    eleinfo%dL_s = 0
    cycle
  endif

  ! With a negative step length, %L_chord is negative
  parallel0 = (dot_product(eleinfo%dir0, r_chord) > 0)
  parallel1 = (dot_product(eleinfo%dir1, r_chord) > 0)
  if (parallel0 .neqv. parallel1) then
    call out_io (s_fatal$, r_name, 'VERY CONFUSED CSR CALCULATION! PLEASE SEEK HELP ' // ele%name)
    if (global_com%exit_on_error) call err_exit
    err_flag = .true.
    return
  endif
  ! When the centroid takes a backstep, also rotate the chord frame by pi about its y-axis so that the frame s-axis points
  ! along the direction of motion. Then s = %L_chord (negative) maps to the exit point, and the direction of motion at a
  ! point on the spline is along the spline tangent as in a forward element.

  if (.not. parallel0) then
    eleinfo%L_chord = -eleinfo%L_chord
    eleinfo%w_chord(:,1) = -eleinfo%w_chord(:,1)
    eleinfo%w_chord(:,3) = -eleinfo%w_chord(:,3)
  endif

  ! The spline end slopes are tan(theta) in the direction of the centroid motion, except for large angles, so that the splines
  ! match the centroid direction at the element ends and the centroid curve has no kinks at element boundaries.
  ! See csr_spline_slope. %large_angle is used to issue a warning if the element is used in the calculation. See s_source_calc.

  v0 = matmul(eleinfo%dir0, eleinfo%w_chord)   ! Centroid directions in chord frame
  v1 = matmul(eleinfo%dir1, eleinfo%w_chord)
  theta0 = atan2(norm2(v0(1:2)), v0(3))
  theta1 = atan2(norm2(v1(1:2)), v1(3))
  eleinfo%theta_end = max(theta0, theta1)
  eleinfo%large_angle = (eleinfo%theta_end > csr_spline_theta_max)
  if (theta0 /= 0) v0(1:2) = v0(1:2) * csr_spline_slope(theta0) / norm2(v0(1:2))
  if (theta1 /= 0) v1(1:2) = v1(1:2) * csr_spline_slope(theta1) / norm2(v1(1:2))
  eleinfo%spline_x = create_a_spline ([0.0_rp, 0.0_rp], [eleinfo%L_chord, 0.0_rp], v0(1), v1(1))
  eleinfo%spline_y = create_a_spline ([0.0_rp, 0.0_rp], [eleinfo%L_chord, 0.0_rp], v0(2), v1(2))
  eleinfo%dL_s = dspline_len(0.0_rp, eleinfo%L_chord, eleinfo)
enddo

end subroutine csr_ele_geometry_calc

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine csr_kick_ele_setup (ele, csr)
!
! Routine to set the element where the kicks are applied and to calculate the actual tracking step length.
! The geometry of the element and of all elements before it must have been calculated. See csr_ele_geometry_calc.
!
! Input:
!   ele           -- ele_struct: The element being tracked through.
!   csr           -- csr_struct: 
!     %ds_track_step   -- Step length along the reference orbit.
!     %eleinfo(:)      -- Centroid geometry.
!
! Output:
!   csr           -- csr_struct: 
!     %ix_ele_kick        -- Index of ele.
!     %actual_track_step  -- Step length along the centroid orbit.
!     %eleinfo(:)%dL_sum, %L_cos_sum, %L_sin_sum, %dtheta_max  -- Sums over the elements up to ele. See below.
!     %eleinfo(:)%dr_shift  -- Shift to remove orbit discontinuities.
!-

subroutine csr_kick_ele_setup (ele, csr)

implicit none

type (ele_struct) ele
type (csr_struct), target :: csr
type (csr_ele_info_struct), pointer :: eleinfo, e_now, e_next

real(rp) c(3)
integer i

!

csr%ix_ele_kick = ele%ix_ele

! With the source point in element i, ddz_calc_csr needs the sum over the elements between element i and this
! element of the orbit length minus the projection of the chord onto the line L from source point to kick point:
!   Sum: dL_s + L_chord * (1 - u.c)
! where c is the unit vector along the chord and u is the unit vector along L. With the components (x, y, s) of c and u
! taken in the chord frame of this element, this is
!   Sum: dL_s + L_chord * (1 - c_s)  +  (1 - u_s) * Sum: L_chord * c_s  -  u_x * Sum: L_chord * c_x  -  u_y * Sum: L_chord * c_y
! The sums do not depend on the source point. So they are calculated here, once for all source points,
! and ddz_calc_csr does not need to loop over the elements in between each time it is called.
! (1 - c_s) is evaluated without roundoff problems as (c_x^2 + c_y^2) / (1 + c_s).
! As in ddz_calc_csr, the sign of c does not matter (a chord that points backwards is the same line).

eleinfo => csr%eleinfo(ele%ix_ele)
eleinfo%dL_sum = 0;      eleinfo%L_cos_sum = 0
eleinfo%L_sin_sum = 0;   eleinfo%dtheta_max = 0
eleinfo%dr_shift = 0

do i = ele%ix_ele - 1, 0, -1
  e_now => csr%eleinfo(i)
  e_next => csr%eleinfo(i+1)
  e_now%dL_sum = e_next%dL_sum;        e_now%L_cos_sum = e_next%L_cos_sum
  e_now%L_sin_sum = e_next%L_sin_sum;  e_now%dtheta_max = e_next%dtheta_max

  ! Shift the orbit to remove the orbit discontinuities between element i and the kicked element.
  ! The discontinuity of element i itself is included since positions are calculated from the entrance end.
  e_now%dr_shift = e_next%dr_shift + e_now%dr_jump

  if (i == ele%ix_ele - 1) cycle       ! e_next is the kicked element
  c = matmul(e_next%w_chord(:,3), eleinfo%w_chord)
  if (c(3) < 0) c = -c
  e_now%dL_sum    = e_now%dL_sum + e_next%dL_s + e_next%L_chord * (c(1)**2 + c(2)**2) / (1 + c(3))
  e_now%L_cos_sum = e_now%L_cos_sum + e_next%L_chord * c(3)
  e_now%L_sin_sum = e_now%L_sin_sum + e_next%L_chord * c(1:2)
  if (e_next%L_chord /= 0) e_now%dtheta_max = max(e_now%dtheta_max, atan2(norm2(c(1:2)), c(3)))
enddo

! Same for the elements downstream of the kicked element. These are used with image charges.

do i = ele%ix_ele + 1, ubound(csr%eleinfo, 1)
  csr%eleinfo(i)%dr_shift = csr%eleinfo(i-1)%dr_shift
  if (i > ele%ix_ele + 1) csr%eleinfo(i)%dr_shift = csr%eleinfo(i)%dr_shift - csr%eleinfo(i-1)%dr_jump
enddo

! The kicks are per unit length along the centroid orbit. So the step length is scaled by the ratio of the
! centroid orbit length to the element length.

csr%actual_track_step = csr%ds_track_step * (eleinfo%L_chord + eleinfo%dL_s) / ele%value(l$)

end subroutine csr_kick_ele_setup

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine csr_kick_point_calc (ele, s0_step, csr)
!
! Routine to calculate the energy at the kick point and the position of the kick point on the centroid orbit.
!
! Input:
!   ele           -- ele_struct: The element being tracked through.
!   s0_step       -- real(rp): S-position of the kick point relative to the upstream end of the element.
!   csr           -- csr_struct: 
!     %eleinfo(:)      -- Centroid geometry.
!
! Output:
!   csr           -- csr_struct: 
!     %gamma, %gamma2, %beta          -- Energy at the kick point.
!     %s_kick, %s_chord_kick          -- Position of the kick point.
!     %dL_s_kick, %floor_k            -- Position of the kick point.
!     %dir_k                          -- Direction of centroid motion at the kick point.
!-

subroutine csr_kick_point_calc (ele, s0_step, csr)

implicit none

type (ele_struct), target :: ele
type (csr_struct), target :: csr
type (branch_struct), pointer :: branch

real(rp) s0_step, f1, e_tot

!

branch => pointer_to_branch(ele)

! Assume a linear energy gain in a cavity

f1 = s0_step / ele%value(l$)
e_tot = (1 - f1) * branch%ele(ele%ix_ele-1)%value(e_tot$) + f1 * ele%value(e_tot$)
call convert_total_energy_to (e_tot, branch%param%particle, csr%gamma, beta = csr%beta)
csr%gamma2 = csr%gamma**2

csr%s_kick = s0_step
csr%s_chord_kick = s_ref_to_s_chord (s0_step, csr%eleinfo(ele%ix_ele))
csr%dL_s_kick = dspline_len(0.0_rp, csr%s_chord_kick, csr%eleinfo(ele%ix_ele))
csr%floor_k%r = csr_centroid_r (csr%s_chord_kick, csr%eleinfo(ele%ix_ele))
csr%dir_k = matmul(csr%eleinfo(ele%ix_ele)%w_chord, csr_centroid_dir(csr%s_chord_kick, csr%eleinfo(ele%ix_ele)))

end subroutine csr_kick_point_calc

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine csr_plate_calc (csr)
!
! Routine to calculate the orientation of the shielding plates at the present kick point.
!
! The plates are taken to be parallel to the plane that is the best fit to the centroid orbit between the kick point and the
! source point farthest upstream that can affect the bunch (the source point for a particle separation of the length of
! the bunch). Thus, for an orbit that is in a plane, which includes orbits with only horizontal or only vertical bends, the plates
! are parallel to the plane of the orbit. With bends in different planes, the strongest bend in the source region dominates.
! The fit uses integrals over the orbit so the orientation does not depend upon how a bend is split into elements.
!
! The best fit plane contains the line from the source point to the kick point and is rotated about this line to minimize 
! the integral along the orbit of the square of the slope perpendicular to the plane. 
! For a straight orbit the rotation angle does not matter and the normal is along the y-axis of the element.
!
! Input:
!   csr           -- csr_struct: 
!     %kick1(:)        -- Source points for CSR without image charges.
!     %eleinfo(:)      -- Centroid geometry.
!
! Output:
!   csr           -- csr_struct: 
!     %n_plate                  -- Unit vector normal to the plates.
!     %dL_perp_kick             -- csr_perp_len from the kick element entrance to the kick point.
!     %ix_perp0, %ix_perp1      -- Reset since %eleinfo(:)%dL_perp_sum depends upon %n_plate.
!-

subroutine csr_plate_calc (csr)

implicit none

type (csr_struct), target :: csr
type (csr_ele_info_struct), pointer :: e_k, e_s

real(rp) s_source, ds, L_hat(3), e1(3), e2(3), c11, c12, c22, angle
integer i, ix, ik

!

ik = csr%ix_ele_kick
e_k => csr%eleinfo(ik)

! If the source point search stopped ahead of the kick point (possible with a backstep) there is no source point.

i = ubound(csr%kick1, 1)
ix = csr%kick1(i)%ix_ele_source
s_source = csr%kick1(i)%s_chord_source
if (ix > ik) then
  ix = ik
  s_source = 0
endif
e_s => csr%eleinfo(ix)

! In element 0 the source point is on an infinite drift before the beginning of the lattice. See s_source_calc.

if (ix == 0) then
  ds = s_source - e_s%ele%s
  L_hat = csr%floor_k%r - (e_s%floor1%r + e_s%dr_shift + ds * e_s%dir1)
else
  L_hat = csr%floor_k%r - (csr_centroid_r(s_source, e_s) + e_s%dr_shift)
endif

if (norm2(L_hat) < 1d-8) L_hat = csr%dir_k
L_hat = L_hat / norm2(L_hat)

! e1 and e2 are the axes perpendicular to L_hat.

e2 = e_k%w_chord(:,2) - L_hat * dot_product(e_k%w_chord(:,2), L_hat)
if (norm2(e2) < 0.1_rp) e2 = e_k%w_chord(:,1) - L_hat * dot_product(e_k%w_chord(:,1), L_hat)
e2 = e2 / norm2(e2)
e1 = cross_product(e2, L_hat)

! c11, c12, and c22 are integrals of the products of the orbit slopes along e1 and e2.

c11 = 0;  c12 = 0;  c22 = 0

if (ix == ik) then
  call add_to_integrals (s_source, csr%s_chord_kick, e_k)
else
  if (ix == 0) then
    c11 = abs(ds) * dot_product(e_s%dir1, e1)**2
    c12 = abs(ds) * dot_product(e_s%dir1, e1) * dot_product(e_s%dir1, e2)
    c22 = abs(ds) * dot_product(e_s%dir1, e2)**2
  else
    call add_to_integrals (s_source, e_s%L_chord, e_s)
  endif
  do i = ix+1, ik-1
    call add_to_integrals (0.0_rp, csr%eleinfo(i)%L_chord, csr%eleinfo(i))
  enddo
  call add_to_integrals (0.0_rp, csr%s_chord_kick, e_k)
endif

! angle is the angle from e1 to the direction of the largest slopes.

angle = 0
if (c12 /= 0 .or. c11 /= c22) angle = atan2(2*c12, c11 - c22) / 2
csr%n_plate = cos(angle) * e2 - sin(angle) * e1

csr%dL_perp_kick = csr_perp_len(0.0_rp, csr%s_chord_kick, e_k, csr%n_plate)
csr%ix_perp0 = ik
csr%ix_perp1 = ik

!---------------------------
contains

subroutine add_to_integrals (s0, s1, eleinfo)

type (csr_ele_info_struct) eleinfo
real(rp) s0, s1, s, v(3), v1, v2, wgt
real(rp), parameter :: gl_x(4) = [-0.8611363115940526_rp, -0.3399810435848563_rp, 0.3399810435848563_rp, 0.8611363115940526_rp]
real(rp), parameter :: gl_w(4) = [ 0.3478548451374538_rp,  0.6521451548625461_rp, 0.6521451548625461_rp, 0.3478548451374538_rp]
integer j

if (s0 == s1) return

do j = 1, 4
  s = (s0 + s1 + gl_x(j) * (s1 - s0)) / 2
  v = matmul(eleinfo%w_chord, [spline1(eleinfo%spline_x, s, 1), spline1(eleinfo%spline_y, s, 1), 1.0_rp])
  v1 = dot_product(v, e1)
  v2 = dot_product(v, e2)
  wgt = gl_w(j) * abs(s1 - s0) / (2 * norm2(v))
  c11 = c11 + wgt * v1**2
  c12 = c12 + wgt * v1 * v2
  c22 = c22 + wgt * v2**2
enddo

end subroutine add_to_integrals

end subroutine csr_plate_calc

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine csr_perp_sum_calc (csr, ix_ele)
!
! Routine to make sure that csr%eleinfo(ix_ele)%dL_perp_sum has been calculated.
! The sum is only needed for elements where image charge source points are searched for. So, to save time,
! the sums are calculated when needed.
!
! Input:
!   csr           -- csr_struct: 
!     %n_plate              -- Normal to the shielding plates.
!     %ix_perp0, %ix_perp1  -- Range of elements where the sum has been calculated.
!   ix_ele        -- integer: Index of the element.
!
! Output:
!   csr           -- csr_struct: 
!     %eleinfo(:)%dL_perp_sum  -- Sum of csr_perp_len over the elements between element (:) and the kicked element.
!     %ix_perp0, %ix_perp1     -- Updated range.
!-

subroutine csr_perp_sum_calc (csr, ix_ele)

implicit none

type (csr_struct), target :: csr
type (csr_ele_info_struct), pointer :: e_last
integer ix_ele

!

do while (csr%ix_perp0 > ix_ele)
  e_last => csr%eleinfo(csr%ix_perp0)
  csr%ix_perp0 = csr%ix_perp0 - 1
  csr%eleinfo(csr%ix_perp0)%dL_perp_sum = 0
  if (csr%ix_perp0 == csr%ix_ele_kick - 1) cycle
  csr%eleinfo(csr%ix_perp0)%dL_perp_sum = e_last%dL_perp_sum + csr_perp_len(0.0_rp, e_last%L_chord, e_last, csr%n_plate)
enddo

do while (csr%ix_perp1 < ix_ele)
  e_last => csr%eleinfo(csr%ix_perp1)
  csr%ix_perp1 = csr%ix_perp1 + 1
  csr%eleinfo(csr%ix_perp1)%dL_perp_sum = 0
  if (csr%ix_perp1 == csr%ix_ele_kick + 1) cycle
  csr%eleinfo(csr%ix_perp1)%dL_perp_sum = e_last%dL_perp_sum + csr_perp_len(0.0_rp, e_last%L_chord, e_last, csr%n_plate)
enddo

end subroutine csr_perp_sum_calc

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Function csr_perp_len (s_chord0, s_chord1, eleinfo, n_plate) result (dlen)
!
! Routine to calculate the difference between the length of the centroid orbit and the length of the orbit projected onto 
! the plane with normal n_plate. The integral is evaluated using 4-point Gauss-Legendre quadrature.
!
! Input:
!   s_chord0    -- real(rp): Start position along centroid chord.
!   s_chord1    -- real(rp): Stop position along centroid chord.
!   eleinfo     -- csr_ele_info_struct: Element info with the orbit splines.
!   n_plate(3)  -- real(rp): Unit vector (floor coords) normal to the plane.
!
! Output:
!   dlen        -- real(rp): L_orbit - L_projected. Negative if s_chord1 < s_chord0.
!-

function csr_perp_len (s_chord0, s_chord1, eleinfo, n_plate) result (dlen)

implicit none

type (csr_ele_info_struct) eleinfo

real(rp) s_chord0, s_chord1, n_plate(3), dlen
real(rp) ds, s, n(3), v(3), v2, vn2
real(rp), parameter :: gl_x(4) = [-0.8611363115940526_rp, -0.3399810435848563_rp, 0.3399810435848563_rp, 0.8611363115940526_rp]
real(rp), parameter :: gl_w(4) = [ 0.3478548451374538_rp,  0.6521451548625461_rp, 0.6521451548625461_rp, 0.3478548451374538_rp]
integer i

!

dlen = 0
ds = s_chord1 - s_chord0
if (ds == 0) return

n = matmul(n_plate, eleinfo%w_chord)   ! In chord frame

do i = 1, 4
  s = (s_chord0 + s_chord1 + gl_x(i) * ds) / 2
  v = [spline1(eleinfo%spline_x, s, 1), spline1(eleinfo%spline_y, s, 1), 1.0_rp]
  v2 = dot_product(v, v)
  vn2 = dot_product(v, n)**2
  dlen = dlen + gl_w(i) * vn2 / (sqrt(v2) + sqrt(v2 - vn2))
enddo

dlen = dlen * ds / 2

end function csr_perp_len

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine csr_bin_particles (ele, particle, csr)
!
! Routine to bin the particles longitudinally in s. 
!
! To avoid noise in the calculation, every particle is considered to have a 
! triangular distribution with a base length  given by
!   space_charge_com%particle_bin_span * csr%dz_slice.
! That is, particles will, in general, overlap multiple bins. 
!
! Input:
!   ele                  -- ele_struct: Element being tracked through.
!   particle(:)          -- coord_struct: Array of particles
!
! Other:
!   space_charge_com     -- space_charge_common_struct: Space charge/CSR common block
!     %n_bin                 -- Number of bins.
!     %particle_bin_span     -- Particle length / dz_slice. 
!
! Output:
!   csr                  -- csr_struct: The bin structure.
!     %dz_slice             -- Bin longitudinal length
!     %slice(1:)            -- Array of bins.
!-

subroutine csr_bin_particles (ele, particle, csr, err_flag)

implicit none

type (ele_struct) ele
type (coord_struct), target :: particle(:)
type (coord_struct), pointer :: p
type (csr_struct), target :: csr
type (csr_bunch_slice_struct), pointer :: slice

real(rp) z_min, dz_particle, z_maxval, z_minval, c_tot, n_tot
real(rp) zp_center, zp0, zp1, zb0, zb1, charge, overlap_fraction, charge_tot, sig_x_ave, sig_y_ave, f
integer i, j, n, ix0, ib, ib2, ib_center, n_bin_eff, n_bin, pbs

! Thread-private accumulation arrays for OpenMP binning
real(rp), allocatable :: bin_n_particle(:), bin_charge(:), bin_x0(:), bin_y0(:)
real(rp), allocatable :: bin_sig_x(:), bin_sig_y(:)
real(rp) :: z1_over, z2_over, overlap, p_charge, p_x, p_y, inv_dz2

logical err_flag

character(*), parameter :: r_name = 'csr_bin_particles'

! Init bins. See csr_slice_grid_calc.

err_flag = .false.

if (ele%space_charge_method /= slice$ .and. ele%csr_method /= one_dim$) return

n_bin_eff = space_charge_com%n_bin - 2 - (space_charge_com%particle_bin_span + 1)
if (n_bin_eff < 1) then
  call out_io (s_abort$, r_name, 'NUMBER OF CSR BINS TOO SMALL: \i0\ ', &
              'MUST BE GREATER THAN 3 + PARTICLE_BIN_SPAN.', i_array = [space_charge_com%n_bin])
  if (global_com%exit_on_error) call err_exit
  particle%state = lost$
  err_flag = .true.
  return
endif

z_maxval = maxval(particle(:)%vec(5), mask = (particle(:)%state == alive$))
z_minval = minval(particle(:)%vec(5), mask = (particle(:)%state == alive$))
call csr_slice_grid_calc (z_minval, z_maxval, csr, err_flag)
if (err_flag) return

z_min = csr%slice(1)%z0_edge
dz_particle = space_charge_com%particle_bin_span * csr%dz_slice

! Compute the particle distribution center in each bin

! The contribution to the charge in a bin from a particle is computed from the overlap
! between the particle and the bin.

n_bin = space_charge_com%n_bin
pbs = space_charge_com%particle_bin_span
inv_dz2 = 1.0_rp / dz_particle**2

!$OMP parallel private(bin_n_particle, bin_charge, bin_x0, bin_y0, zp_center, zp0, zp1, ix0, j, ib, zb0, zb1, z1_over, z2_over, overlap, charge, p_charge, p_x, p_y)
allocate(bin_n_particle(n_bin), bin_charge(n_bin), bin_x0(n_bin), bin_y0(n_bin))
bin_n_particle = 0; bin_charge = 0; bin_x0 = 0; bin_y0 = 0

!$OMP do
do i = 1, size(particle)
  if (particle(i)%state /= alive$) cycle
  zp_center = particle(i)%vec(5)
  zp0 = zp_center - dz_particle / 2
  zp1 = zp_center + dz_particle / 2
  p_charge = particle(i)%charge
  p_x = particle(i)%vec(1)
  p_y = particle(i)%vec(3)
  ix0 = nint((zp0 - z_min) / csr%dz_slice)
  do j = 0, pbs+1
    ib = j + ix0
    zb0 = csr%slice(ib)%z0_edge
    zb1 = csr%slice(ib)%z1_edge
    ! Inline particle_overlap_in_bin for thread safety (avoids host-scope variable sharing)
    overlap = 0
    z1_over = max(zp0, zb0)
    z2_over = min(zp_center, zb1)
    if (z2_over > z1_over) overlap = 2 * real(((z2_over - zp0)**2 - (z1_over - zp0)**2), rp) * inv_dz2
    z1_over = max(zp_center, zb0)
    z2_over = min(zp1, zb1)
    if (z2_over > z1_over) overlap = overlap + 2 * real(((z1_over - zp1)**2 - (z2_over - zp1)**2), rp) * inv_dz2
    bin_n_particle(ib) = bin_n_particle(ib) + overlap
    charge = overlap * p_charge
    bin_charge(ib) = bin_charge(ib) + charge
    bin_x0(ib) = bin_x0(ib) + p_x * charge
    bin_y0(ib) = bin_y0(ib) + p_y * charge
  enddo
enddo
!$OMP end do

!$OMP critical
do ib = 1, n_bin
  csr%slice(ib)%n_particle = csr%slice(ib)%n_particle + bin_n_particle(ib)
  csr%slice(ib)%charge = csr%slice(ib)%charge + bin_charge(ib)
  csr%slice(ib)%x0 = csr%slice(ib)%x0 + bin_x0(ib)
  csr%slice(ib)%y0 = csr%slice(ib)%y0 + bin_y0(ib)
enddo
!$OMP end critical
deallocate(bin_n_particle, bin_charge, bin_x0, bin_y0)
!$OMP end parallel

call csr_slice_density_calc (csr)

do ib = 1, space_charge_com%n_bin
  if (csr%slice(ib)%charge == 0) cycle
  csr%slice(ib)%x0 = csr%slice(ib)%x0 / csr%slice(ib)%charge
  csr%slice(ib)%y0 = csr%slice(ib)%y0 / csr%slice(ib)%charge
enddo

csr%x0_bunch = sum(csr%slice%x0 * csr%slice%charge) / sum(csr%slice%charge)
csr%y0_bunch = sum(csr%slice%y0 * csr%slice%charge) / sum(csr%slice%charge)

! Compute the particle distribution sigmas in each bin.
! Abs(x-x0) is used instead of the usual formula involving (x-x0)^2 to lessen the effect
! of non-Gaussian tails.
! The sigmas are only used with slice space charge.

if (ele%space_charge_method /= slice$) return


!$OMP parallel private(bin_sig_x, bin_sig_y, zp_center, zp0, zp1, ix0, j, ib, zb0, zb1, z1_over, z2_over, overlap, charge, p_charge, p_x, p_y)
allocate(bin_sig_x(n_bin), bin_sig_y(n_bin))
bin_sig_x = 0; bin_sig_y = 0

!$OMP do
do i = 1, size(particle)
  if (particle(i)%state /= alive$) cycle
  zp_center = particle(i)%vec(5)
  zp0 = zp_center - dz_particle / 2
  zp1 = zp_center + dz_particle / 2
  p_charge = particle(i)%charge
  p_x = particle(i)%vec(1)
  p_y = particle(i)%vec(3)
  ix0 = nint((zp0 - z_min) / csr%dz_slice)
  do j = 0, pbs+1
    ib = j + ix0
    zb0 = csr%slice(ib)%z0_edge
    zb1 = csr%slice(ib)%z1_edge
    ! Inline particle_overlap_in_bin
    overlap = 0
    z1_over = max(zp0, zb0)
    z2_over = min(zp_center, zb1)
    if (z2_over > z1_over) overlap = 2 * real(((z2_over - zp0)**2 - (z1_over - zp0)**2), rp) * inv_dz2
    z1_over = max(zp_center, zb0)
    z2_over = min(zp1, zb1)
    if (z2_over > z1_over) overlap = overlap + 2 * real(((z1_over - zp1)**2 - (z2_over - zp1)**2), rp) * inv_dz2
    charge = overlap * p_charge
    bin_sig_x(ib) = bin_sig_x(ib) + abs(p_x - csr%slice(ib)%x0) * charge
    bin_sig_y(ib) = bin_sig_y(ib) + abs(p_y - csr%slice(ib)%y0) * charge
  enddo
enddo
!$OMP end do

!$OMP critical
do ib = 1, n_bin
  csr%slice(ib)%sig_x = csr%slice(ib)%sig_x + bin_sig_x(ib)
  csr%slice(ib)%sig_y = csr%slice(ib)%sig_y + bin_sig_y(ib)
enddo
!$OMP end critical
deallocate(bin_sig_x, bin_sig_y)
!$OMP end parallel

charge_tot = 0;  sig_x_ave = 0;  sig_y_ave = 0
f = sqrt(pi/2)  ! This corrects for the fact that |x - x0| is used instead of (x - x0)^2 to compute the sigma.
do ib = 1, space_charge_com%n_bin
  slice => csr%slice(ib)
  if (slice%n_particle < space_charge_com%sc_min_in_bin) cycle
  slice%sig_x = f * slice%sig_x / slice%charge
  slice%sig_y = f * slice%sig_y / slice%charge
  charge_tot = charge_tot + slice%charge
  sig_x_ave = slice%sig_x * slice%charge
  sig_y_ave = slice%sig_y * slice%charge
enddo

if (charge_tot == 0) then   ! Not enough particles for calc
  csr%slice%sig_x = 1  ! Something large
  csr%slice%sig_y = 1  ! Something large
  return
endif

sig_x_ave = sig_x_ave / charge_tot
sig_y_ave = sig_y_ave / charge_tot

! At the ends, for bins where there are not enough particles to calculate sigma, use
! the sigmas of nearest bin that has a valid sigmas

do ib = space_charge_com%n_bin/2, space_charge_com%n_bin
  slice => csr%slice(ib)
  if (slice%n_particle < space_charge_com%sc_min_in_bin) then
    slice%sig_x = csr%slice(ib-1)%sig_x
    slice%sig_y = csr%slice(ib-1)%sig_y
  else
    if (slice%sig_x < sig_x_ave * space_charge_com%lsc_sigma_cutoff) slice%sig_x = sig_x_ave * space_charge_com%lsc_sigma_cutoff
    if (slice%sig_y < sig_y_ave * space_charge_com%lsc_sigma_cutoff) slice%sig_y = sig_y_ave * space_charge_com%lsc_sigma_cutoff
  endif
enddo

do ib = space_charge_com%n_bin/2, 1, -1
  slice => csr%slice(ib)
  if (slice%n_particle < space_charge_com%sc_min_in_bin) then
    slice%sig_x = csr%slice(ib+1)%sig_x
    slice%sig_y = csr%slice(ib+1)%sig_y
  else
    if (slice%sig_x < sig_x_ave * space_charge_com%lsc_sigma_cutoff) slice%sig_x = sig_x_ave * space_charge_com%lsc_sigma_cutoff
    if (slice%sig_y < sig_y_ave * space_charge_com%lsc_sigma_cutoff) slice%sig_y = sig_y_ave * space_charge_com%lsc_sigma_cutoff
  endif
enddo


end subroutine csr_bin_particles

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine csr_slice_grid_calc (z_minval, z_maxval, csr, err_flag)
!
! Routine to set up the longitudinal bins. 
! The left edge of csr%slice(1) is at the center of the bunch minus n_bin * csr%dz_slice / 2.
! The first and last bins are empty.
!
! Input:
!   z_minval    -- real(rp): Minimum z of the live particles.
!   z_maxval    -- real(rp): Maximum z of the live particles.
!
! Other:
!   space_charge_com     -- space_charge_common_struct: Space charge/CSR common block
!     %n_bin                 -- Number of bins. Must be greater than 3 + %particle_bin_span.
!     %particle_bin_span     -- Particle length / dz_slice. 
!
! Output:
!   csr         -- csr_struct: The bin structure.
!     %dz_slice     -- Bin longitudinal length
!     %slice(1:)    -- Array of bins. Everything is zeroed except the positions %z0_edge, %z_center and %z1_edge.
!   err_flag    -- logical: Set True if there is an error. False otherwise.
!-

subroutine csr_slice_grid_calc (z_minval, z_maxval, csr, err_flag)

implicit none

type (csr_struct), target :: csr

real(rp) z_minval, z_maxval, z_center, z_min, dz
integer i, n_bin_eff
logical err_flag

character(*), parameter :: r_name = 'csr_slice_grid_calc'

!

err_flag = .false.

n_bin_eff = space_charge_com%n_bin - 2 - (space_charge_com%particle_bin_span + 1)

dz = z_maxval - z_minval
csr%dz_slice = dz / n_bin_eff
csr%dz_slice = 1.0000001 * csr%dz_slice     ! to prevent round off problems
z_center = (z_maxval + z_minval) / 2
z_min = z_center - space_charge_com%n_bin * csr%dz_slice / 2

if (dz == 0) then
  call out_io (s_fatal$, r_name, 'LONGITUDINAL WIDTH OF BEAM IS ZERO!')
  if (global_com%exit_on_error) call err_exit
  err_flag = .true.
  return
endif

! allocate memeory for the bins

if (allocated(csr%slice)) then
  if (size(csr%slice, 1) < space_charge_com%n_bin) deallocate (csr%slice, csr%kick1)
endif

if (.not. allocated(csr%slice)) &
    allocate (csr%slice(space_charge_com%n_bin), csr%kick1(-space_charge_com%n_bin:space_charge_com%n_bin))

csr%slice(:) = csr_bunch_slice_struct()  ! Zero everything

! Fill in some z information

do i = 1, space_charge_com%n_bin
  csr%slice(i)%z0_edge  = z_min + (i - 1) * csr%dz_slice
  csr%slice(i)%z_center = csr%slice(i)%z0_edge + csr%dz_slice / 2
  csr%slice(i)%z1_edge  = csr%slice(i)%z0_edge + csr%dz_slice
enddo

end subroutine csr_slice_grid_calc

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine csr_slice_density_calc (csr)
!
! Routine to calculate the derivatives of the charge density of the bins.
!
! Input:
!   csr         -- csr_struct: The bin structure.
!     %slice(:)%charge   -- Charge in the bins.
!
! Output:
!   csr         -- csr_struct: The bin structure.
!     %slice(:)%dcharge_density_dz       -- Derivative at the bin centers.
!     %slice(:)%edge_dcharge_density_dz  -- Derivative at the upstream bin edges.
!-

subroutine csr_slice_density_calc (csr)

implicit none

type (csr_struct), target :: csr
integer ib

!

do ib = 1, space_charge_com%n_bin
  if (ib /= 1) csr%slice(ib)%edge_dcharge_density_dz = (csr%slice(ib)%charge - csr%slice(ib-1)%charge) / csr%dz_slice**2

  if (ib == 1) then
    csr%slice(ib)%dcharge_density_dz = (csr%slice(ib+1)%charge - csr%slice(ib)%charge) / csr%dz_slice**2
  elseif (ib == space_charge_com%n_bin) then
    csr%slice(ib)%dcharge_density_dz = (csr%slice(ib)%charge - csr%slice(ib-1)%charge) / csr%dz_slice**2
  else
    csr%slice(ib)%dcharge_density_dz = (csr%slice(ib+1)%charge - csr%slice(ib-1)%charge) / (2 * csr%dz_slice**2)
  endif
enddo

end subroutine csr_slice_density_calc

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine csr_bin_kicks (ele, ds_kick_pt, csr, err_flag)
!
! Routine to cache intermediate values needed for the csr calculations.
!
! Input:
!   ele          -- ele_struct: Element being tracked through.
!   ds_kick_pt   -- real(rp): Distance between the beginning of the element we are
!                    tracking through and the kick point (which is within this element).
!   csr          -- csr_struct: 
!
! Output:
!   csr          -- csr_struct: 
!     %kick1(:)          -- CSR kick calculation bin array. 
!     %slice(:)%kick_csr -- Integrated kick
!   err_flag     -- logical: Set True if there is an error. False otherwise
!-

subroutine csr_bin_kicks (ele, ds_kick_pt, csr, err_flag)

implicit none

type (ele_struct) ele
type (csr_struct), target :: csr
type (branch_struct), pointer :: branch
type (csr_kick1_struct), pointer :: kick1

real(rp) ds_kick_pt, coef

integer i, n_bin, m_fft, ix_first
logical err_flag, source_ahead

! Contiguous arrays for vectorized convolution
real(rp), allocatable :: I_int_arr(:), edge_dcharge_arr(:)

! FFT workspace for O(n_bin * log(n_bin)) convolution
complex(rp), allocatable :: fft_a(:), fft_b(:)

character(16) :: r_name = 'csr_bin_kicks'

! The kick point P is fixed.
! Loop over all kick1 bins and compute the kick.
! When y_source == 0 (no image charges), only positive bins contribute to CSR kick
! (source behind kicked particle). Negative bins have dz <= 0 and I_csr returns 0.

err_flag = .false.

if (csr%y_source == 0) then
  ! CSR only: skip negative bins since I_csr = 0 for dz_particles <= 0
  do i = 1, ubound(csr%kick1, 1)
    kick1 => csr%kick1(i)
    kick1%dz_particles = i * csr%dz_slice

    if (i == 1) then
      kick1%ix_ele_source = csr%ix_ele_kick
    else
      kick1%ix_ele_source = csr%kick1(i-1)%ix_ele_source
    endif

    kick1%s_chord_source = s_source_calc(kick1, csr, err_flag, source_ahead)
    if (err_flag) return
    if (source_ahead) then
      kick1%I_csr = 0
      kick1%I_int_csr = 0
    else
      call I_csr (kick1, i, csr, err_flag)
      if (err_flag) return
    endif
  enddo

else
  ! Image charges: need full range for both positive and negative separations.
  ! First find the source points. Then integrate along the orbit from one source point to the next.
  ! ix_first is the index of the first source point that is not to be ignored.
  ix_first = lbound(csr%kick1, 1)
  do i = lbound(csr%kick1, 1), ubound(csr%kick1, 1)
    kick1 => csr%kick1(i)
    kick1%dz_particles = i * csr%dz_slice

    if (i == lbound(csr%kick1, 1)) then
      kick1%ix_ele_source = csr%ix_ele_kick
    else
      kick1%ix_ele_source = csr%kick1(i-1)%ix_ele_source
    endif

    kick1%s_chord_source = s_source_calc(kick1, csr, err_flag, source_ahead)
    if (err_flag) return
    if (source_ahead) ix_first = i + 1
  enddo

  call image_charge_int_calc (csr, ix_first)
endif

! Note: classical_radius(species) already contains the factor of 1/mass. There is no separate mass factor.

coef = csr%actual_track_step * classical_radius(csr%species) / &
                              (e_charge * abs(charge_of(csr%species)) * csr%gamma)
n_bin = space_charge_com%n_bin

! CSR & Image charge kick
! Use contiguous arrays for vectorized convolution instead of strided struct access.

if (csr%y_source == 0) then
  if (ele%csr_method == one_dim$) then
    allocate(I_int_arr(n_bin), edge_dcharge_arr(n_bin))
    do i = 1, n_bin
      I_int_arr(i) = csr%kick1(i)%I_int_csr
      edge_dcharge_arr(i) = csr%slice(i)%edge_dcharge_density_dz
    enddo

    ! FFT-based linear convolution: O(n_bin * log(n_bin)) instead of O(n_bin^2).
    ! kick_csr(i) = coef * sum_{k=1}^{i} I_int_arr(k) * edge_dcharge_arr(i+1-k)
    ! This equals the first n_bin elements of the linear convolution of I_int_arr with edge_dcharge_arr.
    ! Zero-pad to avoid circular convolution artifacts.
    m_fft = 1
    do while (m_fft < 2 * n_bin)
      m_fft = m_fft * 2
    enddo

    allocate(fft_a(m_fft), fft_b(m_fft))
    fft_a = (0.0_rp, 0.0_rp)
    fft_b = (0.0_rp, 0.0_rp)
    do i = 1, n_bin
      fft_a(i) = cmplx(I_int_arr(i), 0.0_rp, rp)
      fft_b(i) = cmplx(edge_dcharge_arr(i), 0.0_rp, rp)
    enddo

    call fft_1d(fft_a, -1)
    call fft_1d(fft_b, -1)
    fft_a = fft_a * fft_b
    call fft_1d(fft_a, 1)

    do i = 1, n_bin
      csr%slice(i)%kick_csr = coef * real(fft_a(i), rp) / m_fft
    enddo

    deallocate(fft_a, fft_b, I_int_arr, edge_dcharge_arr)
  endif

else  ! Image charge
  ! As with the CSR kick, the charge density is taken to vary linearly between the bin centers.
  ! Since image charge sources can be on both sides of the kicked particle, the density gradients at the outer
  ! edges of the first and last bins are also needed. The density is zero outside of the bins.

  allocate(I_int_arr(-n_bin:n_bin-1), edge_dcharge_arr(n_bin+1))
  do i = -n_bin, n_bin-1
    I_int_arr(i) = csr%kick1(i)%I_int_image
  enddo

  edge_dcharge_arr(1) = csr%slice(1)%charge / csr%dz_slice**2
  do i = 2, n_bin
    edge_dcharge_arr(i) = csr%slice(i)%edge_dcharge_density_dz
  enddo
  edge_dcharge_arr(n_bin+1) = -csr%slice(n_bin)%charge / csr%dz_slice**2

  do i = 1, n_bin
    csr%slice(i)%kick_csr = csr%slice(i)%kick_csr + coef * &
                  dot_product(I_int_arr(i-1:i-n_bin-1:-1), edge_dcharge_arr(1:n_bin+1))
  enddo
  deallocate(I_int_arr, edge_dcharge_arr)
endif

! Longitudinal space charge kick
! Note: image charges do not contribute to LSC.

if (ele%space_charge_method == slice$ .and. csr%y_source == 0) then
  call lsc_kick_params_calc (ele, csr)
endif

end subroutine csr_bin_kicks
  
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Function s_source_calc (kick1, csr, err_flag, source_ahead) result (s_source)
!
! Routine to calculate the distance between source and kick points.
!
! Input:
!   kick1         -- csr_kick1_struct:
!   csr           -- csr_struct:
!
! Output:
!   s_source      -- real(rp): source s-position.
!   kick1         -- csr_kick1_struct:
!   err_flag      -- logical: Set True if there is an error. Untouched otherwise.
!   source_ahead  -- logical, optional: Set True if the source point is to be ignored. This is the case if the source
!                      point is ahead of the kick point and outside of the kick element for CSR (csr%y_source = 0). For image
!                      charges this is the case if the source point is beyond the downstream elements where csr%eleinfo
!                      has been computed, beyond a floor_shift element, or beyond where the centroid is lost.
!                      In this case the source point is not computed. For image charges, s_source and kick1 are for the
!                      point where the search stopped which is the exit end of the last element searched.
!-

function s_source_calc (kick1, csr, err_flag, source_ahead) result (s_source)

implicit none

type (csr_kick1_struct), target :: kick1
type (csr_struct), target :: csr
type (csr_ele_info_struct), pointer :: einfo_s
type (floor_position_struct), pointer :: fk, f0, fs
type (ele_struct), pointer :: ele

real(rp) a, b, c, dz, s_source, beta2, L0, Lz, ds_source
real(rp) Lsz0, ddz0, ddz1, dy, r0(3), dr(3), dir_s(3)

integer i, ix, last_step, status
logical err_flag, ignore
logical, optional :: source_ahead

character(*), parameter :: r_name = 's_source_calc'

! Each interation of the loop looks for a possible source point in the lattice element with 
! index kick1%ix_ele_source. If found, return. If not, move on to another element

dz = kick1%dz_particles   ! Target distance.
beta2 = csr%beta**2
last_step = 0
s_source = 0        ! To prevent uninitalized complaints from the compiler.
if (present(source_ahead)) source_ahead = .false.

! Set state for the ddz_calc_csr callback (see module header). kick1 and csr have fixed
! addresses; einfo_s is a pointer that is reassigned below so csr_einfo_s_ptr is reset after each.
csr_kick1_ptr => kick1
csr_csr_ptr => csr

do

  einfo_s => csr%eleinfo(kick1%ix_ele_source)
  csr_einfo_s_ptr => einfo_s

  ! Every element that the source point search passes through is used in the calculation.
  ! Reset %large_angle so that the list of warned elements is only checked once per call to track1_bunch_csr.

  if (einfo_s%large_angle) then
    call csr_large_angle_warn (einfo_s)
    einfo_s%large_angle = .false.
  endif

  if (csr%y_source /= 0) call csr_perp_sum_calc (csr, kick1%ix_ele_source)

  ! If at beginning of lattice assume an infinite drift.
  ! s_source will be negative

  if (kick1%ix_ele_source == 0) then
    fk => csr%floor_k
    fs => kick1%floor_s
    f0 => einfo_s%floor1

    r0 = f0%r + einfo_s%dr_shift
    dr = fk%r - r0
    dir_s = einfo_s%dir1
    ! Lsz0 is Ls from the lat start to the kick point
    Lsz0 = csr%dL_s_kick + csr%s_chord_kick
    do i = 1, csr%ix_ele_kick - 1
      Lsz0 = Lsz0 + csr%eleinfo(i)%dL_s + csr%eleinfo(i)%L_chord
    enddo

    ! For image charges the orbit projected onto the plane of the plates is used. See the comments in ddz_calc_csr.
    ! dy = Displacement of the source along n_plate.
    dy = 0
    if (csr%y_source /= 0) then
      dy = csr%y_source + dot_product(dr, csr%n_plate)
      dr = dr - dy * csr%n_plate
      dir_s = dir_s - csr%n_plate * dot_product(dir_s, csr%n_plate)
      dir_s = dir_s / norm2(dir_s)
      Lsz0 = Lsz0 - (einfo_s%dL_perp_sum + csr%dL_perp_kick)
    endif

    L0 = norm2(dr)
    ! L_z is the z-component from lat start to the kick point.
    Lz = dot_product(dr, dir_s)

    a = 1/csr%gamma2
    b = 2 * (Lsz0 - dz - beta2 * Lz)
    c = (Lsz0 - dz)**2 - beta2 * L0**2
    ds_source = -(-b + sqrt(b**2 - 4 * a * c)) / (2 * a)
    s_source = einfo_s%ele%s + ds_source

    fs%r = r0 + ds_source * dir_s + dy * csr%n_plate
    kick1%dir_s = einfo_s%dir1
    kick1%L_vec = fk%r - fs%r
    kick1%L = norm2(kick1%L_vec)
    kick1%dL = lsz0 - ds_source - kick1%L  ! Remember s_source is negative
    call csr_angle_calc (kick1%L_vec / kick1%L, kick1%dir_s, csr%dir_k, kick1%ang_sl2, kick1%ang_sl_lk)
    return
  endif

  ele => einfo_s%ele

  if (ele%key == floor_shift$) then
    call out_io (s_fatal$, r_name, &
        'CSR CALC IS NOT ABLE TO HANDLE A FLOOR_SHIFT ELEMENT: ' // ele%name, &
        'WHILE TRACKING THROUGH ELEMENT: ' // csr%kick_ele%name)
    if (global_com%exit_on_error) call err_exit
    err_flag = .true.
    return
  endif

  ! Look at ends of the source element and check if the source point is within the element or not.
  ! Generally dz decreases with increasing s but this may not be true for patch elements.

  ddz0 = ddz_calc_csr(0.0_rp, status)
  ddz1 = ddz_calc_csr(einfo_s%L_chord, status)

  ! Note: ddz_calc_csr is called to make sure kick1 holds the geometry of the source point.

  if (last_step == -1 .and. ddz1 > 0) then  ! Roundoff error is causing ddz1 to be positive.
    s_source = einfo_s%L_chord
    ddz1 = ddz_calc_csr(s_source, status)
    return
  endif

  if (last_step == 1 .and. ddz0 < 0) then  ! Roundoff error is causing ddz0 to be negative.
    s_source = 0
    ddz0 = ddz_calc_csr(s_source, status)
    return
  endif

  if (ddz0 < 0 .and. ddz1 < 0) then
    if (last_step == 1) exit       ! Round off error can cause problems
    last_step = -1
    kick1%ix_ele_source = kick1%ix_ele_source - 1
    cycle
  endif

  ! The source point is downstream of this element.
  ! A CSR source point ahead of the kick point is ignored. For image charges, the downstream elements
  ! (where csr%eleinfo has been computed) are searched. The search stops at a floor_shift element and where
  ! the centroid is lost.

  if (ddz0 > 0 .and. ddz1 > 0) then
    ix = kick1%ix_ele_source + 1

    if (kick1%ix_ele_source >= csr%ix_ele_kick) then
      ignore = (csr%y_source == 0 .or. ix > ubound(csr%eleinfo, 1))
      if (.not. ignore) ignore = (csr%eleinfo(ix)%ele%key == floor_shift$ .or. csr%eleinfo(ix)%orbit1%state /= alive$)
      if (ignore) then
        if (present(source_ahead)) source_ahead = .true.
        if (csr%y_source /= 0) s_source = einfo_s%L_chord
        return
      endif
    endif

    if (last_step == -1) exit      ! Round off error can cause problems
    last_step = 1

    kick1%ix_ele_source = ix
    cycle
  endif

  ! Only possibility left is that root is bracketed.

  ! ddz_calc_csr stores the source geometry in kick1 as a side effect. The last evaluation in super_zbrent
  ! is not, in general, at the returned root so reevaluate at the root.

  s_source = super_zbrent (ddz_calc_csr, 0.0_rp, einfo_s%L_chord, 1e-12_rp, 1e-8_rp, status)
  if (status /= 0) exit   ! Root finding failed.
  ddz0 = ddz_calc_csr(s_source, status)
  return
    
enddo

call out_io (s_fatal$, r_name, &
    'CSR CALCULATION ERROR. PLEASE REPORT THIS...', &
    'WHILE TRACKING THROUGH ELEMENT: ', csr%kick_ele%name)
if (global_com%exit_on_error) call err_exit
err_flag = .true.

end function s_source_calc

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Function ddz_calc_csr (s_chord_source, status) result (ddz_this)
!
! Routine to calculate the distance between the source particle and the
! kicked particle at constant time minus the target distance.
! Made a module procedure (not nested) to avoid a stack trampoline. State is passed
! from s_source_calc via the csr_*_ptr module variables.
!
! Input:
!   s_chord_source  -- real(rp): Chord distance from start of element.
!
! Output:
!   ddz_this        -- real(rp): Distance between source and kick particles: Calculated - Wanted.
!-

function ddz_calc_csr (s_chord_source, status) result (ddz_this)

implicit none

type (csr_ele_info_struct), pointer :: ce, es
type (csr_kick1_struct), pointer :: k1
real(rp), intent(in) :: s_chord_source
real(rp) ddz_this, Lp_vec(3), L_hat(3), L_loc(3), Lp, n_plate(3), t_s(3), u(3)
real(rp) s0, s1, ds, dL, Ls, dL_perp

integer status
integer i

character(*), parameter :: r_name = 'ddz_calc_csr'

!

! Lp_vec is the vector from the point on the centroid orbit to the kick point.
! For image charges the actual source point is displaced from the centroid orbit by y_source.

es => csr_einfo_s_ptr
ce => csr_csr_ptr%eleinfo(csr_csr_ptr%ix_ele_kick)
k1 => csr_kick1_ptr
n_plate = csr_csr_ptr%n_plate

k1%floor_s%r = csr_centroid_r (s_chord_source, es) + es%dr_shift   ! Floor coordinates
Lp_vec = csr_csr_ptr%floor_k%r - k1%floor_s%r
Lp = norm2(Lp_vec)

! For image charges the orbit is projected onto the plane through the kick point that is parallel to the plates, and the source
! moves with the same speed along the projected orbit. Thus, the image charge fields are those of an orbit in a plane.
! The path length along the projected orbit must be used (see dL_perp below). Otherwise the source position is not consistent
! with z and, since the image charge kick integrated over z has large cancellations, the kick could be much too large.
! Since only the images on one side of the orbit are computed (and then multiplied by 2), the projection also avoids a
! spurious term linear in the orbit displacement.

if (csr_csr_ptr%y_source /= 0) &
      k1%floor_s%r = k1%floor_s%r + (csr_csr_ptr%y_source + dot_product(Lp_vec, n_plate)) * n_plate
k1%L_vec = csr_csr_ptr%floor_k%r - k1%floor_s%r
k1%L = norm2(k1%L_vec)

s0 = s_chord_source
s1 = csr_csr_ptr%s_chord_kick

! Direction of motion of the source particle.
! Note: The chord frame s-axis points along the direction of motion even if the centroid takes a backstep in the element.

t_s = csr_centroid_dir(s0, es)
k1%dir_s = matmul(es%w_chord, t_s)

if (k1%ix_ele_source == csr_csr_ptr%ix_ele_kick) then
  ds = s1 - s0
  ! L_loc = Direction of the L line in the centroid chord ref frame from the secant slopes.
  ! Unlike L_vec/L, this is well defined as ds -> 0.
  L_loc = [secant_slope(es%spline_x), secant_slope(es%spline_y), 1.0_rp]
  L_loc = L_loc / norm2(L_loc)
  dL = dspline_len(s0, s1, es, L_loc) ! = Ls - L
  ! Ls is negative if the source pt is ahead of the kick pt (ds < 0). But L is always positive.
  ! Correct for L always being positive. Here L is the length without the y_source displacement.
  ! The y_source correction is applied below.
  if (ds < 0) dL = dL - 2 * Lp
  call csr_angle_calc (L_loc, t_s, csr_centroid_dir(s1, es), k1%ang_sl2, k1%ang_sl_lk)

else
  if (Lp == 0) then
    L_hat = csr_csr_ptr%dir_k
  else
    L_hat = Lp_vec / Lp
  endif

  if (k1%ix_ele_source > csr_csr_ptr%ix_ele_kick) then
    ! Image charge source pt in an element downstream of the kick element. See s_source_calc.
    ! Ls is negative and is minus the length of the centroid orbit from the kick pt to the source pt.
    ! L is always positive. Here L is the length without the y_source displacement. The correction is applied below.
    ! The kick element orbit length from the kick pt to the element end is (L_chord + dL_s) - (s1 + dL_s_kick).
    Ls = (s1 + csr_csr_ptr%dL_s_kick) - (ce%L_chord + ce%dL_s)
    do i = csr_csr_ptr%ix_ele_kick+1, k1%ix_ele_source-1
      Ls = Ls - (csr_csr_ptr%eleinfo(i)%L_chord + csr_csr_ptr%eleinfo(i)%dL_s)
    enddo
    Ls = Ls - (s0 + dspline_len(0.0_rp, s0, es))
    dL = Ls - Lp

  else
    dL = dspline_len(s0, es%L_chord, es, matmul(L_hat, es%w_chord))
    ! For whole elements and for the kick element part, the quadrature in dspline_len has been done beforehand.
    ! The whole elements in between are added using the sums of csr_kick_ele_setup. This needs the angle between L and
    ! each chord to be less than pi/2 with the same signs of the chord directions as in the sums. If not, add one by one.
    u = matmul(L_hat, ce%w_chord)
    if (u(3) < 0) u = -u
    if (atan2(norm2(u(1:2)), u(3)) + es%dtheta_max < pi/2) then
      dL = dL + es%dL_sum + es%L_cos_sum * (u(1)**2 + u(2)**2) / (1 + u(3)) - dot_product(u(1:2), es%L_sin_sum)
    else
      do i = k1%ix_ele_source+1, csr_csr_ptr%ix_ele_kick-1
        dL = dL + dspline_len(0.0_rp, csr_csr_ptr%eleinfo(i)%L_chord, csr_csr_ptr%eleinfo(i), &
                                    matmul(L_hat, csr_csr_ptr%eleinfo(i)%w_chord), csr_csr_ptr%eleinfo(i)%dL_s)
      enddo
    endif
    dL = dL + dspline_len(0.0_rp, s1, ce, u, csr_csr_ptr%dL_s_kick)
  endif

  call csr_angle_calc (L_hat, k1%dir_s, csr_csr_ptr%dir_k, k1%ang_sl2, k1%ang_sl_lk)
endif

! The above calc for dL neglected csr%y_source. So must correct for this.
! dL_perp is the path length from source to kick point minus the path length of the orbit projected onto the plane of the plates.

if (csr_csr_ptr%y_source /= 0) then
  if (k1%ix_ele_source == csr_csr_ptr%ix_ele_kick) then
    dL_perp = csr_perp_len(s0, s1, ce, n_plate)
  elseif (k1%ix_ele_source > csr_csr_ptr%ix_ele_kick) then
    dL_perp = -(csr_perp_len(s1, ce%L_chord, ce, n_plate) + es%dL_perp_sum + csr_perp_len(0.0_rp, s0, es, n_plate))
  else
    dL_perp = csr_perp_len(s0, es%L_chord, es, n_plate) + es%dL_perp_sum + csr_csr_ptr%dL_perp_kick
  endif
  dL = dL - dL_perp - (k1%L - Lp)
endif

k1%dL = dL
! ddz = Ls - beta * L - dz_particles = L * (1 - beta) + dL - dz_particles
ddz_this = k1%L / (csr_csr_ptr%gamma2 * (1 + csr_csr_ptr%beta)) + dL
ddz_this = ddz_this - k1%dz_particles

!---------------------------
contains

! Slope of the line joining the points at s0 and s0 + ds on a spline.
! This is not a callback so there is no problem with a stack trampoline.

function secant_slope (spline) result (slope)

type (spline_struct) spline
real(rp) slope

slope = spline%coef(1) + spline%coef(2) * (2*s0 + ds) + spline%coef(3) * (3*s0**2 + 3*s0*ds + ds**2)

end function secant_slope

end function ddz_calc_csr

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine csr_angle_calc (L_hat, t_s, t_k, ang_sl2, ang_sl_lk)
!
! Routine to calculate the angle factors that appear in the CSR kick.
!
! theta_sl is the angle vector (perpendicular to L with magnitude equal to the angle) from L to the source velocity, and
! theta_lk is the angle vector from the kicked particle velocity to L.
! For an orbit in a plane, theta_sl and theta_lk are parallel to each other and the dot product is the ordinary
! product of (signed) angles.
!
! The sign of L_hat does not matter: The angles are with respect to the line parallel to L_hat.
!
! Input:
!   L_hat(3)    -- real(rp): Unit vector parallel to the L vector.
!   t_s(3)      -- real(rp): Direction of motion of the source particle.
!   t_k(3)      -- real(rp): Direction of motion of the kicked particle.
!
! Output:
!   ang_sl2     -- real(rp): theta_sl . theta_sl
!   ang_sl_lk   -- real(rp): theta_sl . theta_lk
!-

subroutine csr_angle_calc (L_hat, t_s, t_k, ang_sl2, ang_sl_lk)

implicit none

real(rp) L_hat(3), t_s(3), t_k(3), ang_sl2, ang_sl_lk, a_s(3), a_k(3)

!

a_s = angle_vec(t_s)
a_k = angle_vec(t_k)
ang_sl2 = dot_product(a_s, a_s)
ang_sl_lk = -dot_product(a_s, a_k)

!---------------------------
contains

! Written in terms of the difference d between unit vectors so there is no loss of precision at small angles.

function angle_vec (t) result (a)

real(rp) t(3), a(3), u(3), d(3), d2, a_len

u = L_hat
if (dot_product(u, t) < 0) u = -u
d = t - u
d2 = dot_product(d, d)
a = d + u * d2 / 2         ! Component of t perpendicular to L.
a_len = norm2(a)
if (a_len /= 0) a = a * (2 * asin(min(1.0_rp, sqrt(d2)/2)) / a_len)

end function angle_vec

end subroutine csr_angle_calc

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Function csr_centroid_r (s_chord, eleinfo) result (r_floor)
! Function csr_centroid_dir (s_chord, eleinfo) result (dir)
! Function csr_centroid_curvature (s_chord, eleinfo) result (kappa)
!
! Routines to calculate the position (floor coords), the unit tangent vector (chord frame coords) and the curvature
! vector d(tangent)/d(path length) (chord frame coords) of the centroid orbit.
!
! Input:
!   s_chord   -- real(rp): Distance along the centroid chord.
!   eleinfo   -- csr_ele_info_struct: Element info.
!-

function csr_centroid_r (s_chord, eleinfo) result (r_floor)

implicit none

type (csr_ele_info_struct) eleinfo
real(rp) s_chord, r_floor(3)

r_floor = eleinfo%floor0%r + &
      matmul(eleinfo%w_chord, [spline1(eleinfo%spline_x, s_chord), spline1(eleinfo%spline_y, s_chord), s_chord])

end function csr_centroid_r

!-----------------

function csr_centroid_dir (s_chord, eleinfo) result (dir)

implicit none

type (csr_ele_info_struct) eleinfo
real(rp) s_chord, dir(3)

dir = [spline1(eleinfo%spline_x, s_chord, 1), spline1(eleinfo%spline_y, s_chord, 1), 1.0_rp]
dir = dir / norm2(dir)

end function csr_centroid_dir

!-----------------

function csr_centroid_curvature (s_chord, eleinfo) result (kappa)

implicit none

type (csr_ele_info_struct) eleinfo
real(rp) s_chord, kappa(3), r1(3), r2(3), f

r1 = [spline1(eleinfo%spline_x, s_chord, 1), spline1(eleinfo%spline_y, s_chord, 1), 1.0_rp]
r2 = [spline1(eleinfo%spline_x, s_chord, 2), spline1(eleinfo%spline_y, s_chord, 2), 0.0_rp]
f = dot_product(r1, r1)
kappa = (r2 - r1 * dot_product(r1, r2) / f) / f

end function csr_centroid_curvature

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine lsc_kick_params_calc (ele, csr)
!
! Routine to cache intermediate values needed for the lsc calculation.
! This routine is not for image currents.
!
! Input:
!   ele       -- Element_struct: Element to set up cache for.
!   csr       -- csr_struct: 
!     %slice(:)   -- bin array of particle averages.
!
! Output:
!   csr     -- csr_struct: Binned particle averages.
!     %slice(:)   -- bin array of particle averages.
!-

subroutine lsc_kick_params_calc (ele, csr)

use da2_mod

implicit none

type (ele_struct) ele
type (csr_struct), target :: csr

real(rp), pointer :: f(:,:)
real(rp) factor, f00, c_val, dz_half, z_center_i
real(rp) sx2, sy2, g_z1_s, g_z2_s, h_z1_s, h_z2_s, alph, bet, ss, f1(0:2,0:2)

integer i, j, n_bin

! Shared read-only arrays (source slice properties, independent of kick index i)
real(rp), allocatable :: sx_v(:), sy_v(:), a_v(:), b_v(:)
real(rp), allocatable :: charge_v(:), dcdz_v(:), z_center_v(:)
real(rp), allocatable :: radix_v(:), sr_v(:)

! Thread-private work arrays (recomputed each iteration of the i loop)
real(rp), allocatable :: abs_z_v(:), z1_v(:), z2_v(:), rho0_v(:), drho_v(:)
real(rp), allocatable :: b2cz1_v(:), b2cz2_v(:), abcz1_v(:), abcz2_v(:)
real(rp), allocatable :: atz1_v(:), atz2_v(:), bcd_v(:), dk0_v(:)
integer, allocatable :: sign_v(:)

character(*), parameter :: r_name = 'lsc_kick_params_calc'

!

if (ele%space_charge_method /= slice$) return

n_bin = space_charge_com%n_bin

! Note: classical_radius(species) already contains the factor of 1/mass. There is no separate mass factor.
factor = csr%kick_factor * csr%actual_track_step * classical_radius(csr%species) / &
                              (e_charge * abs(charge_of(csr%species)) * csr%gamma)

c_val = csr%gamma**2
dz_half = csr%dz_slice / 2

! Precompute j-dependent arrays (source slice properties, independent of kick index i)
! These are shared read-only across threads.

allocate(sx_v(n_bin), sy_v(n_bin), a_v(n_bin), b_v(n_bin))
allocate(charge_v(n_bin), dcdz_v(n_bin), z_center_v(n_bin))
allocate(radix_v(n_bin), sr_v(n_bin))

do j = 1, n_bin
  sx_v(j) = csr%slice(j)%sig_x
  sy_v(j) = csr%slice(j)%sig_y
  charge_v(j) = csr%slice(j)%charge
  dcdz_v(j) = csr%slice(j)%dcharge_density_dz
  z_center_v(j) = csr%slice(j)%z_center
enddo

! Quantities that depend only on the source slice (j), not on kick slice (i)
a_v = sx_v * sy_v
b_v = csr%gamma * (sx_v**2 + sy_v**2) / (sx_v + sy_v)
radix_v = -b_v**2 + 4 * a_v * c_val
sr_v = sqrt(abs(radix_v))

! Compute the kick at the center of each bin (parallelized).
! i = index of slice where kick is computed.
! Each iteration writes only to csr%slice(i)%kick_lsc, so the outer loop is parallelizable.
! Thread-private work arrays are allocated once per thread (inside the parallel region, outside the do loop).

!$OMP parallel default(none) &
!$OMP   shared(n_bin, csr, z_center_v, charge_v, dcdz_v, a_v, b_v, radix_v, sr_v, c_val, dz_half, factor) &
!$OMP   private(i, j, z_center_i, abs_z_v, z1_v, z2_v, rho0_v, drho_v, bcd_v, abcz1_v, abcz2_v, &
!$OMP           b2cz1_v, b2cz2_v, atz1_v, atz2_v, dk0_v, sign_v)
allocate(abs_z_v(n_bin), z1_v(n_bin), z2_v(n_bin), rho0_v(n_bin), drho_v(n_bin))
allocate(b2cz1_v(n_bin), b2cz2_v(n_bin), abcz1_v(n_bin), abcz2_v(n_bin))
allocate(atz1_v(n_bin), atz2_v(n_bin), bcd_v(n_bin), dk0_v(n_bin))
allocate(sign_v(n_bin))

!$OMP do
do i = 1, n_bin
  z_center_i = csr%slice(i)%z_center
  abs_z_v = abs(z_center_i - z_center_v)
  do j = 1, n_bin
    if (z_center_i > z_center_v(j)) then
      sign_v(j) = 1
    elseif (z_center_i < z_center_v(j)) then
      sign_v(j) = -1
    else
      sign_v(j) = 0
    endif
  enddo
  z1_v = abs_z_v - dz_half
  z2_v = abs_z_v + dz_half
  drho_v = dcdz_v * sign_v
  rho0_v = charge_v / csr%dz_slice - drho_v * abs_z_v

  ! Self-slice override (diagonal: i == j)
  drho_v(i) = dcdz_v(i)
  rho0_v(i) = 0
  z1_v(i) = 0
  z2_v(i) = dz_half
  sign_v(i) = -2        ! Factor of 2 accounts for 1/2 we did not integrate over.

  bcd_v = 2 * c_val * rho0_v - b_v * drho_v
  abcz1_v = a_v + b_v * z1_v + c_val * z1_v**2
  abcz2_v = a_v + b_v * z2_v + c_val * z2_v**2
  b2cz1_v = b_v + 2 * c_val * z1_v
  b2cz2_v = b_v + 2 * c_val * z2_v
  atz1_v = atan(b2cz1_v / sr_v) / sr_v
  atz2_v = atan(b2cz2_v / sr_v) / sr_v
  do j = 1, n_bin
    if (radix_v(j) <= 0) then
      atz1_v(j) = log((b2cz1_v(j) - sr_v(j)) / (b2cz1_v(j) + sr_v(j))) / (2 * sr_v(j))
      atz2_v(j) = log((b2cz2_v(j) - sr_v(j)) / (b2cz2_v(j) + sr_v(j))) / (2 * sr_v(j))
    endif
  enddo
  dk0_v = factor * ((2 * atz2_v * bcd_v + drho_v * log(abcz2_v)) - &
                     (2 * atz1_v * bcd_v + drho_v * log(abcz1_v))) / (2 * c_val)
  csr%slice(i)%kick_lsc = csr%slice(i)%kick_lsc + sum(sign_v * dk0_v)
enddo
!$OMP end do
deallocate(abs_z_v, z1_v, z2_v, rho0_v, drho_v)
deallocate(b2cz1_v, b2cz2_v, abcz1_v, abcz2_v, atz1_v, atz2_v, bcd_v, dk0_v)
deallocate(sign_v)
!$OMP end parallel

! Transverse dependence DA2 coefficients.
! Each outer iteration i writes only to csr%slice(i)%coef_lsc_plus/minus, so i is parallelizable.
! The inner j loop has a serial dependency (harmonic-mean accumulation), but different i are independent.

if (space_charge_com%lsc_kick_transverse_dependence) then
  !$OMP parallel default(none) &
  !$OMP   shared(n_bin, csr, z_center_v, charge_v, dcdz_v, a_v, b_v, radix_v, sr_v, sx_v, sy_v, c_val, dz_half, factor) &
  !$OMP   private(i, j, z_center_i, abs_z_v, z1_v, z2_v, rho0_v, drho_v, bcd_v, abcz1_v, abcz2_v, &
  !$OMP           b2cz1_v, b2cz2_v, atz1_v, atz2_v, dk0_v, sign_v, &
  !$OMP           f, f1, f00, sx2, sy2, g_z1_s, g_z2_s, h_z1_s, h_z2_s, alph, bet, ss)
  allocate(abs_z_v(n_bin), z1_v(n_bin), z2_v(n_bin), rho0_v(n_bin), drho_v(n_bin))
  allocate(b2cz1_v(n_bin), b2cz2_v(n_bin), abcz1_v(n_bin), abcz2_v(n_bin))
  allocate(atz1_v(n_bin), atz2_v(n_bin), bcd_v(n_bin), dk0_v(n_bin))
  allocate(sign_v(n_bin))

  !$OMP do
  do i = 1, n_bin
    z_center_i = csr%slice(i)%z_center

    abs_z_v = abs(z_center_i - z_center_v)

    do j = 1, n_bin
      if (z_center_i > z_center_v(j)) then
        sign_v(j) = 1
      elseif (z_center_i < z_center_v(j)) then
        sign_v(j) = -1
      else
        sign_v(j) = 0
      endif
    enddo

    z1_v = abs_z_v - dz_half
    z2_v = abs_z_v + dz_half
    drho_v = dcdz_v * sign_v
    rho0_v = charge_v / csr%dz_slice - drho_v * abs_z_v

    drho_v(i) = dcdz_v(i)
    rho0_v(i) = 0
    z1_v(i) = 0
    z2_v(i) = dz_half
    sign_v(i) = -2

    bcd_v = 2 * c_val * rho0_v - b_v * drho_v
    abcz1_v = a_v + b_v * z1_v + c_val * z1_v**2
    abcz2_v = a_v + b_v * z2_v + c_val * z2_v**2
    b2cz1_v = b_v + 2 * c_val * z1_v
    b2cz2_v = b_v + 2 * c_val * z2_v

    atz1_v = atan(b2cz1_v / sr_v) / sr_v
    atz2_v = atan(b2cz2_v / sr_v) / sr_v

    do j = 1, n_bin
      if (radix_v(j) <= 0) then
        atz1_v(j) = log((b2cz1_v(j) - sr_v(j)) / (b2cz1_v(j) + sr_v(j))) / (2 * sr_v(j))
        atz2_v(j) = log((b2cz2_v(j) - sr_v(j)) / (b2cz2_v(j) + sr_v(j))) / (2 * sr_v(j))
      endif
    enddo

    dk0_v = factor * ((2 * atz2_v * bcd_v + drho_v * log(abcz2_v)) - &
                       (2 * atz1_v * bcd_v + drho_v * log(abcz1_v))) / (2 * c_val)

    do j = 1, n_bin
      if (dk0_v(j) == 0) cycle

      f00 = 1 / dk0_v(j)
      sx2 = sx_v(j)**2
      sy2 = sy_v(j)**2

      g_z1_s = a_v(j) * (b2cz1_v(j)*bcd_v(j) + 4*abcz1_v(j)*atz1_v(j)*bcd_v(j)*c_val - drho_v(j)*radix_v(j)) / &
               (2*abcz1_v(j)*c_val*radix_v(j))
      g_z2_s = a_v(j) * (b2cz2_v(j)*bcd_v(j) + 4*abcz2_v(j)*atz2_v(j)*bcd_v(j)*c_val - drho_v(j)*radix_v(j)) / &
               (2*abcz2_v(j)*c_val*radix_v(j))
      h_z1_s = (b_v(j)*b_v(j)*b2cz1_v(j)*bcd_v(j) - 6*a_v(j)*b2cz1_v(j)*bcd_v(j)*c_val - &
                4*abcz1_v(j)*b2cz1_v(j)*bcd_v(j)*c_val - 24*abcz1_v(j)**2*atz1_v(j)*bcd_v(j)*c_val**2 + &
                drho_v(j)*radix_v(j)**2 - 2*b_v(j)*b2cz1_v(j)*bcd_v(j)*c_val*z1_v(j) - &
                2*b2cz1_v(j)*bcd_v(j)*(c_val*z1_v(j))**2)
      h_z2_s = (b_v(j)*b_v(j)*b2cz2_v(j)*bcd_v(j) - 6*a_v(j)*b2cz2_v(j)*bcd_v(j)*c_val - &
                4*abcz2_v(j)*b2cz2_v(j)*bcd_v(j)*c_val - 24*abcz2_v(j)**2*atz2_v(j)*bcd_v(j)*c_val**2 + &
                drho_v(j)*radix_v(j)**2 - 2*b_v(j)*b2cz2_v(j)*bcd_v(j)*c_val*z2_v(j) - &
                2*b2cz2_v(j)*bcd_v(j)*(c_val*z2_v(j))**2)

      alph = f00**2 * (g_z2_s - g_z1_s)
      bet = f00**3 * (g_z2_s - g_z1_s)**2 + (f00 * a_v(j))**2 * &
            (h_z2_s/abcz2_v(j)**2 - h_z1_s/abcz1_v(j)**2) / (4 * c_val * radix_v(j)**2)

      ss = 1.0_rp / sign_v(j)
      f1(0,0) = ss * f00
      f1(0,1) = ss * alph / (2 * sy2)
      f1(0,2) = ss * (alph + 2*bet) / (8 * sy2**2)
      f1(1,0) = ss * alph / (2 * sx2)
      f1(1,1) = ss * (alph + 2*bet) / (4 * sx2 * sy2)
      f1(2,0) = ss * (alph + 2*bet) / (8 * sx2**2)

      if (f1(0,0) > 0) then
        f => csr%slice(i)%coef_lsc_plus
      else
        f => csr%slice(i)%coef_lsc_minus
      endif

      if (f(0,0) == 0) then  ! If first time
        f = f1
      else
        f = da2_div(da2_mult(f1, f), f + f1)
      endif
    enddo

  enddo
  !$OMP end do
  deallocate(abs_z_v, z1_v, z2_v, rho0_v, drho_v)
  deallocate(b2cz1_v, b2cz2_v, abcz1_v, abcz2_v, atz1_v, atz2_v, bcd_v, dk0_v)
  deallocate(sign_v)
  !$OMP end parallel
endif

deallocate(sx_v, sy_v, a_v, b_v, charge_v, dcdz_v, z_center_v)
deallocate(radix_v, sr_v)

end subroutine lsc_kick_params_calc

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine I_csr (kick1, i_bin, csr, err_flag) 
!
! Routine to calculate the CSR kick integral (at y = 0)
!
! Input:
!   kick1      -- csr_kick1_struct: 
!   i_bin      -- integer: Bin index.
!   csr        -- csr_struct:
!
! Output:
!   kick1     -- csr_kick1_struct: 
!     %I_csr     -- real(rp): CSR kick integral.
!     %I_int_csr -- real(rp): Integral of I_csr. Only calculated for i_bin = 1 since it is not needed otherwise.
!   err_flag  -- logical: Set True if there is an error. Untouched otherwise.
!-

subroutine I_csr (kick1, i_bin, csr, err_flag)

implicit none

type (csr_kick1_struct), target :: kick1
type (csr_struct), target :: csr
type (csr_kick1_struct), pointer :: k
type (csr_kick1_struct), target :: k2
type (csr_ele_info_struct), pointer :: eleinfo

real(rp) g2_bend, z, zz, Ls, L, dL, r1(3), kappa(3), s_chord_kick, u0, u1, u, du, s_source
real(rp), parameter :: gl_x(4) = [-0.8611363115940526_rp, -0.3399810435848563_rp, 0.3399810435848563_rp, 0.8611363115940526_rp]
real(rp), parameter :: gl_w(4) = [ 0.3478548451374538_rp,  0.6521451548625461_rp, 0.6521451548625461_rp, 0.3478548451374538_rp]
integer i_bin, ix_ele_kick, i, j
logical err_flag, source_ahead

!

kick1%I_int_csr = 0
kick1%I_csr = 0

! No kick when source particle is ahead of the kicked particle

z = kick1%dz_particles
if (z <= 0) return

!

k => kick1
k%I_csr = I_csr_point(k, csr)

! I_csr Integral 

if (i_bin == 1) then
  ix_ele_kick = csr%ix_ele_kick
  s_chord_kick = csr%s_chord_kick
  do
    if (s_chord_kick /= 0) exit  ! Not at edge of element and element has finite length
    ix_ele_kick = ix_ele_kick - 1
    if (ix_ele_kick == 0) return  ! No kick from before beginning of lattice
    s_chord_kick = csr%eleinfo(ix_ele_kick)%L_chord
  enddo

  eleinfo => csr%eleinfo(ix_ele_kick)
  kappa = csr_centroid_curvature(s_chord_kick, eleinfo)
  g2_bend = dot_product(kappa, kappa)

  ! zz is the particle separation for a source point at the entrance end of the element containing the kick point.
  ! This is computed in the same way as in ddz_calc_csr so the source point search and the integral split are consistent.
  ! Note: The splines are zero at the element entrance.

  r1 = [spline1(eleinfo%spline_x, s_chord_kick), spline1(eleinfo%spline_y, s_chord_kick), s_chord_kick]
  L = norm2(r1)
  dL = dspline_len(0.0_rp, s_chord_kick, eleinfo, r1/L) ! = Ls - L
  zz = L / (csr%gamma2 * (1 + csr%beta)) + dL

  ! Note: (1 + beta) * gamma^2 = 1 / (1 - beta). In a straight line z = (1 - beta) * Ls and the log term is zero as it must be.
  ! Using the high energy approximation 2 * gamma^2 here gives a kick without any bending.

  if (k%ix_ele_source == ix_ele_kick .or. z <= zz) then
    Ls = k%L + k%dL
    k%I_int_csr = -csr%kick_factor * (g2_bend * (Ls/2)**2 - log((1 + csr%beta) * csr%gamma2 * z / Ls) / csr%gamma2)

  else
    ! Since source pt is in another element, split integral into pieces.
    ! First integrate over element containing the kick point.
    ! zz is not positive if the centroid takes a backstep in that element (only possible here if the kick pt is
    ! at the entrance of its element). In this case, the quadrature below covers the whole range from zero to z.
    if (zz > 0) then
      Ls = L + dL
      k%I_int_csr = -csr%kick_factor * (g2_bend * (Ls/2)**2 - log((1 + csr%beta) * csr%gamma2 * zz / Ls) / csr%gamma2)
    else
      zz = 0
    endif

    ! Now add on rest of integral from zz to z. I_csr varies strongly over this range so use quadrature.
    ! The integration variable is u = dz^(1/3) which makes the integrand smooth in the steady state where I_csr ~ dz^(-1/3).
    ! Gauss-Legendre is used so that I_csr is not evaluated at the element boundary.

    u0 = zz**(1.0_rp/3)
    u1 = z**(1.0_rp/3)
    du = (u1 - u0) / 2
    k2 = kick1

    do i = 1, 2
      do j = 1, 4
        u = u0 + (i - 0.5_rp + gl_x(j) / 2) * du
        k2%dz_particles = u**3
        k2%ix_ele_source = csr%ix_ele_kick
        s_source = s_source_calc(k2, csr, err_flag, source_ahead)
        if (err_flag) return
        if (source_ahead) cycle
        k%I_int_csr = k%I_int_csr + gl_w(j) * (du / 2) * 3 * u**2 * I_csr_point(k2, csr)
      enddo
    enddo
  endif

else
  kick1%I_int_csr = (kick1%I_csr + csr%kick1(i_bin-1)%I_csr) * csr%dz_slice / 2
endif

end subroutine I_csr

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Function I_csr_point (kick1, csr) result (I_point)
!
! Routine to calculate the CSR kick integrand for a given source point (at y = 0).
! Called by I_csr.
!
! Input:
!   kick1     -- csr_kick1_struct: Source and kick point info.
!   csr       -- csr_struct:
!
! Output:
!   I_point   -- real(rp): CSR kick integrand.
!-

function I_csr_point (kick1, csr) result (I_point)

implicit none

type (csr_kick1_struct) kick1
type (csr_struct) csr
real(rp) I_point

!

I_point = -csr%kick_factor * 2 * (kick1%dL / kick1%dz_particles + &
           csr%gamma2 * kick1%ang_sl_lk / (1 + csr%gamma2 * kick1%ang_sl2)) / kick1%L

end function I_csr_point

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine image_charge_int_calc (csr, ix_first)
!
! Routine to calculate, for each bin, the integral over particle separation of the image charge kick integral.
!
! The kick K(z) due to an image charge, with z being the separation between the kicked and source particles, is the component of
! the Lienard-Wiechert electric field along the direction of motion of the kicked particle. K can vary by orders of magnitude over
! a distance that is much smaller than the bin width. This happens when the direction of motion at the source point is within an angle
! of order 1/gamma of the line from the source point to the kick point which is common with wigglers and with small chamber heights.
! Thus K cannot be evaluated just once per bin. To get around this, define the kick integral W by K = dW/dz. This is
!   W(z) = -[1 - beta * N.t_s + beta * t_k.N - beta^2 * t_k.t_s] / (L * D) - H
! where
!   L   = Distance from source point to kick point.
!   N   = Unit vector from source point to kick point.
!   t_s = Unit vector along the direction of motion at the source point.
!   t_k = Unit vector along the direction of motion at the kick point.
!   D   = 1 - beta * N.t_s
!   H   = Integral of (t_k - t_s).N / L^2 along the orbit up to the source point.
! This is the same as the CSR kick integral (see I_csr_point) except that the space charge part is not removed and
! that there is the H term which is only important for source points close to the kick point.
!
! What is needed for the kick is the integral of W over a bin (see csr_bin_kicks). W also varies rapidly. However, with
! p being the path length along the orbit, dz = -D dp. So the integral of W over z is the integral over p of
!   [1 - beta * N.t_s + beta * t_k.N - beta^2 * t_k.t_s] / L + D * H
! which varies slowly since there is no division by D.
!
! For the accuracy of the above with high energy particles, quantities are evaluated using
! the vectors a = t_s - N and b = t_k - N with N.t_s = 1 - a.a/2, etc.
!
! As explained in ddz_calc_csr, the orbit used here is the centroid orbit projected onto the plane parallel to the plates.
!
! Input:
!   csr       -- csr_struct:
!     %kick1(:)     -- Source points.
!   ix_first  -- integer: Index of the first source point to use. Points with a smaller index are ahead of the last
!                  downstream element that can be used. See s_source_calc. For these points the kick is taken to be zero.
!
! Output:
!   csr       -- csr_struct:
!     %kick1(:)%I_int_image -- Integral from %kick1(i)%dz_particles to %kick1(i+1)%dz_particles.
!-

subroutine image_charge_int_calc (csr, ix_first)

implicit none

type (csr_struct), target :: csr
type (csr_kick1_struct), pointer :: k

! Three point Gauss-Legendre quadrature. gl_x are the points and gl_w are the weights.
! gl_a(i,j) are the weights for integrating from 0 to gl_x(i).
real(rp), parameter :: r15 = 3.872983346207417_rp   ! Sqrt(15)
real(rp), parameter :: gl_x(3) = [0.5_rp - r15/10, 0.5_rp, 0.5_rp + r15/10]
real(rp), parameter :: gl_w(3) = [5.0_rp/18, 4.0_rp/9, 5.0_rp/18]
real(rp), parameter :: gl_a(3,3) = reshape([ &
      5.0_rp/36,          5.0_rp/36 + r15/24, 5.0_rp/36 + r15/30, &
      2.0_rp/9 - r15/15,  2.0_rp/9,           2.0_rp/9 + r15/15, &
      5.0_rp/36 - r15/30, 5.0_rp/36 - r15/24, 5.0_rp/36], [3,3])

real(rp), parameter :: step_max = 0.5_rp   ! Max integration step relative to the source point to kick point distance.

real(rp) n_plate(3), t_k(3), W_int, H_int, L_now, s_now, W_end, f_W, f_D, f_H
integer ix_first, i, i0, i1, ie, ie_end

character(*), parameter :: r_name = 'image_charge_int_calc'

!

i0 = lbound(csr%kick1, 1)
i1 = ubound(csr%kick1, 1)
csr%kick1%I_int_image = 0
if (ix_first > i1) return

n_plate = csr%n_plate
t_k = in_plane(csr%dir_k)

! The image charge method is only valid if the orbit is parallel to the plates.

do i = ix_first, i1
  if (csr%plate_warn) exit
  if (max(abs(dot_product(csr%kick1(i)%dir_s, n_plate)), abs(dot_product(csr%dir_k, n_plate))) <= 0.01_rp) cycle
  call out_io (s_warn$, r_name, 'THE CENTROID ORBIT IS NOT IN A PLANE PARALLEL TO THE SHIELDING PLATES.', &
        'THE CSR SHIELDING (IMAGE CHARGE) CALCULATION WILL NOT BE ACCURATE IN ELEMENT: ' // ele_full_name(csr%kick_ele))
  csr%plate_warn = .true.
enddo

! Starting point. W_int is the integral of W for the present bin. H_int is the H term.
! W is only defined up to a constant since the integral over the bunch of the charge density gradient is zero.
! If there are points to be ignored, start at the point where the source point search stopped.
! Since K = 0 is used ahead of this point, W is constant there.

i0 = max(i0, ix_first - 1)
k => csr%kick1(i0)
ie = k%ix_ele_source
s_now = k%s_chord_source
L_now = k%L
H_int = 0
W_int = 0

if (i0 < ix_first) then
  call integrand_calc (ie, s_now, f_W, f_D, f_H, L_now)
  W_end = -f_W / f_D
  csr%kick1(:i0-1)%I_int_image = csr%kick_factor * W_end * csr%dz_slice
  ! z at the starting point is L * (1 - beta) + dL. See ddz_calc_csr.
  W_int = W_end * (k%L / (csr%gamma2 * (1 + csr%beta)) + k%dL - k%dz_particles)
endif

! Integrate from source point to source point.

do i = i0, i1-1
  k => csr%kick1(i+1)
  ie_end = k%ix_ele_source

  do while (ie > ie_end)    ! Go upstream
    call integrate_to (0.0_rp)
    ie = ie - 1
    s_now = s_exit(ie)
  enddo

  do while (ie < ie_end)    ! Go downstream. Possible if the centroid takes a backstep in an element.
    call integrate_to (s_exit(ie))
    ie = ie + 1
    s_now = 0
  enddo

  call integrate_to (k%s_chord_source)

  csr%kick1(i)%I_int_image = csr%kick_factor * W_int
  W_int = 0
enddo

!---------------------------
contains

! Unit vector along the component of v parallel to the plates.

function in_plane (v) result (v_plane)

real(rp) v(3), v_plane(3)

v_plane = v - n_plate * dot_product(v, n_plate)
v_plane = v_plane / norm2(v_plane)

end function in_plane

!---------------------------
! contains

! Longitudinal coordinate, as used for %s_chord_source, of the exit end of an element.
! In element 0 the source point is on an infinite drift before the beginning of the lattice. See s_source_calc.

function s_exit (ie) result (s_end)

integer ie
real(rp) s_end

if (ie == 0) then
  s_end = csr%eleinfo(0)%ele%s
else
  s_end = csr%eleinfo(ie)%L_chord
endif

end function s_exit

!---------------------------
! contains

! Integrate within element ie from s_now to s_end.
! The integrand varies on a length scale of L so the step size is limited to a fraction of L.

subroutine integrate_to (s_end)

real(rp) s_end, ds, f_W(3), f_D(3), f_H(3)
integer j

do
  ds = s_end - s_now
  if (ds == 0) return
  if (abs(ds) > step_max * L_now) ds = sign(step_max * L_now, ds)

  do j = 1, 3
    call integrand_calc (ie, s_now + gl_x(j) * ds, f_W(j), f_D(j), f_H(j), L_now)
  enddo

  W_int = W_int + ds * dot_product(gl_w, f_W + f_D * (H_int + ds * matmul(gl_a, f_H)))
  H_int = H_int + ds * dot_product(gl_w, f_H)

  if (abs(s_end - s_now) <= abs(ds)) then
    s_now = s_end
    return
  endif

  s_now = s_now + ds
enddo

end subroutine integrate_to

!---------------------------
! contains

! Calculate the factors needed for the integration:
!   f_W = dp/ds * [1 - beta * N.t_s + beta * t_k.N - beta^2 * t_k.t_s] / L
!   f_D = dp/ds * D
!   f_H = dp/ds * (t_k - t_s).N / L^2
! where p is the path length along the projected orbit.

subroutine integrand_calc (ie, s, f_W, f_D, f_H, L)

type (csr_ele_info_struct), pointer :: einfo
real(rp) s, f_W, f_D, f_H, L, r(3), t_s(3), N_vec(3), a(3), b(3), dp_ds, a2, b2, one_minus_beta
integer ie

!

einfo => csr%eleinfo(ie)

if (ie == 0) then
  t_s = in_plane(einfo%dir1)
  dp_ds = 1
  r = einfo%floor1%r + (s - s_exit(0)) * t_s
else
  t_s = matmul(einfo%w_chord, [spline1(einfo%spline_x, s, 1), spline1(einfo%spline_y, s, 1), 1.0_rp])
  t_s = t_s - n_plate * dot_product(t_s, n_plate)
  dp_ds = norm2(t_s)
  t_s = t_s / dp_ds
  r = csr_centroid_r(s, einfo)
endif

N_vec = csr%floor_k%r - (r + einfo%dr_shift)
N_vec = N_vec - (csr%y_source + dot_product(N_vec, n_plate)) * n_plate
L = norm2(N_vec)
N_vec = N_vec / L

a = t_s - N_vec
b = t_k - N_vec
a2 = dot_product(a, a)
b2 = dot_product(b, b)
one_minus_beta = 1 / (csr%gamma2 * (1 + csr%beta))

f_W = dp_ds * (1 / csr%gamma2 + csr%beta * ((1 + csr%beta) * a2 / 2 - csr%beta * dot_product(a, b) - one_minus_beta * b2 / 2)) / L
f_D = dp_ds * (one_minus_beta + csr%beta * a2 / 2)
f_H = dp_ds * (a2 - b2) / (2 * L**2)

end subroutine integrand_calc

end subroutine image_charge_int_calc

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine csr_and_sc_apply_kicks (ele, csr, particle)
!
! Routine to calculate the longitudinal coherent synchrotron radiation kick.
!
! Input:
!   ele         -- ele_struct: Element being tracked through.
!   csr         -- csr_struct: 
!   particle(:) -- coord_struct: Particles to kick.
!
! Output:
!   particle(:) -- Coord_struct: Particles with kick applied.
!-

subroutine csr_and_sc_apply_kicks (ele, csr, particle)

use da2_mod

implicit none

type (ele_struct) ele
type (csr_struct), target :: csr
type (coord_struct), target :: particle(:)
type (coord_struct), pointer :: p
type (csr_bunch_slice_struct), pointer :: slice

real(rp) zp, r1, r0, dz, dpz, nk(2), dnk(2,2), f0, f, pz_old, dpx, dpy, x, y, f_tot
real(rp) Evec(3), factor, pz0, dct_ave, ef
integer i, n, i0, i_del, ip

! CSR kick and Slice space charge kick
! We use a weighted average so that the integral varies smoothly as a function of particle%vec(5).

if (ele%csr_method == one_dim$ .or. ele%space_charge_method == slice$) then

  ! CSR-only kick (no space charge): each particle reads shared slice data and updates only its own vec(6).
  if (ele%csr_method == one_dim$ .and. ele%space_charge_method /= slice$) then
    !$OMP parallel do default(none) shared(particle, csr, space_charge_com, global_com) private(ip, zp, i0, r1, r0, pz_old)
    do ip = 1, size(particle)
      if (particle(ip)%state /= alive$) cycle
      zp = particle(ip)%vec(5)
      i0 = int((zp - csr%slice(1)%z_center) / csr%dz_slice) + 1
      r1 = (zp - csr%slice(i0)%z_center) / csr%dz_slice
      r0 = 1 - r1
      if (r1 < -0.01_rp .or. r1 > 1.01_rp .or. i0 < 1 .or. i0 >= space_charge_com%n_bin) then
        call out_io (s_error$, 'csr_and_sc_apply_kicks', 'CSR INTERNAL ERROR!')
        if (global_com%exit_on_error) call err_exit
      endif
      pz_old = particle(ip)%vec(6)
      particle(ip)%vec(6) = particle(ip)%vec(6) + r0 * csr%slice(i0)%kick_csr + r1 * csr%slice(i0+1)%kick_csr
      ! Must update beta and z due to the energy change
      call update_beta_after_pz_kick (particle(ip), pz_old)
    enddo
    !$OMP end parallel do

  else
  ! General case with possible space charge
  !$OMP parallel do default(none) &
  !$OMP   shared(particle, csr, ele, space_charge_com, global_com) &
  !$OMP   private(ip, p, slice, zp, i0, r1, r0, dpz, x, y, pz_old, f0, f, dpx, dpy, nk, dnk)
  do ip = 1, size(particle)
    p => particle(ip)
    if (p%state /= alive$) cycle
    zp = p%vec(5)
    i0 = int((zp - csr%slice(1)%z_center) / csr%dz_slice) + 1
    r1 = (zp - csr%slice(i0)%z_center) / csr%dz_slice
    r0 = 1 - r1

    ! r1 should be in [0,1] but allow for some round-off error
    if (r1 < -0.01_rp .or. r1 > 1.01_rp .or. i0 < 1 .or. i0 >= space_charge_com%n_bin) then
      call out_io (s_error$, 'csr_and_sc_apply_kicks', 'CSR INTERNAL ERROR!')
      if (global_com%exit_on_error) call err_exit
    endif

    pz_old = p%vec(6)   ! For the beta and z update after the kicks.

    ! CSR kick
    ! We use a weighted average so that the integral varies smoothly as a function of particle%vec(5).

    if (ele%csr_method == one_dim$) then
      p%vec(6) = p%vec(6) + r0 * csr%slice(i0)%kick_csr + r1 * csr%slice(i0+1)%kick_csr
    endif

  ! Slice space charge kick

  if (ele%space_charge_method == slice$) then
    if (space_charge_com%lsc_kick_transverse_dependence) then
      x = p%vec(1)
      y = p%vec(3)
      dpz = 0

      slice => csr%slice(i0)
      if (slice%coef_lsc_plus(0,0) /= 0)  dpz = dpz + r0 / da2_evaluate(slice%coef_lsc_plus, (x-csr%x0_bunch)**2, (y-csr%y0_bunch)**2)
      if (slice%coef_lsc_minus(0,0) /= 0) dpz = dpz + r0 / da2_evaluate(slice%coef_lsc_minus, (x-csr%x0_bunch)**2, (y-csr%y0_bunch)**2)

      slice => csr%slice(i0+1)
      if (slice%coef_lsc_plus(0,0) /= 0)  dpz = dpz + r1 / da2_evaluate(slice%coef_lsc_plus, (x-csr%x0_bunch)**2, (y-csr%y0_bunch)**2)
      if (slice%coef_lsc_minus(0,0) /= 0) dpz = dpz + r1 / da2_evaluate(slice%coef_lsc_minus, (x-csr%x0_bunch)**2, (y-csr%y0_bunch)**2)

      p%vec(6) = p%vec(6) + dpz

    else
      p%vec(6) = p%vec(6) + r0 * csr%slice(i0)%kick_lsc + r1 * csr%slice(i0+1)%kick_lsc
    endif

    ! Transverse space charge. Like the beam-beam interaction but in this case the particles are going
    ! in the same direction longitudinally. In this case, the kicks due to the electric and magnetic fields
    ! tend to cancel instead of add as in the bbi case.

    ! Note: classical_radius(species) already contains the factor of 1/mass. There is no separate mass factor.
    ! Note: Use step_factor and not kick_factor which, after csr_bin_kicks, includes the image charge factor of the last image.
    f0 = csr%step_factor * csr%actual_track_step * classical_radius(csr%species) / (twopi * &
             csr%dz_slice * e_charge * abs(charge_of(p%species)) * (1 + p%vec(6)) * csr%gamma**3)

    dpx = 0;  dpy = 0

    ! Interpolate between slices. If one of the slices does not have 

    slice => csr%slice(i0)
    call bbi_kick (p%vec(1)-slice%x0, p%vec(3)-slice%y0, [slice%sig_x, slice%sig_y], nk, dnk)
    f = f0 * r0 * slice%charge / (slice%sig_x + slice%sig_y)
    ! The kick is negative of the bbi kick. That is, the kick is outward.
    dpx = -nk(1) * f
    dpy = -nk(2) * f

    slice => csr%slice(i0+1)
    call bbi_kick (p%vec(1)-slice%x0, p%vec(3)-slice%y0, [slice%sig_x, slice%sig_y], nk, dnk)
    f = f0 * r1 * slice%charge / (slice%sig_x + slice%sig_y)
    ! The kick is negative of the bbi kick. That is, the kick is outward.
    dpx = dpx - nk(1) * f   
    dpy = dpy - nk(2) * f

    if (slice%sig_x == 0 .or. slice%sig_y == 0) call err_exit

    ! 1/2 of the kick is electric and this leads to an energy change.
    ! The formula for p%vec(6) assumes that dpx and dpy are small so only the linear terms are kept.

    p%vec(2) = p%vec(2) + dpx
    p%vec(4) = p%vec(4) + dpy
    p%vec(6) = p%vec(6) + 0.5_rp * (dpx*p%vec(2) + dpy*p%vec(4))

    ! Must update beta and z due to the energy change (CSR, longitudinal and transverse space charge kicks).

    call update_beta_after_pz_kick (p, pz_old)
  endif


  enddo
  !$OMP end parallel do
  endif  ! end of general case (else branch)
endif

! Mesh Space charge kick

if (ele%space_charge_method == fft_3d$) then
  call apply_fft_3d_kicks(csr, particle)
endif

end subroutine csr_and_sc_apply_kicks

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine apply_fft_3d_kicks (csr, particle)
!
! Routine to apply FFT-based 3D space charge kicks to particles.
! Deposits charge on a mesh, solves for the field, interpolates back, and applies kicks.
!
! Input:
!   csr         -- csr_struct: Contains mesh, position arrays, and tracking parameters.
!   particle(:) -- coord_struct: Particles to kick.
!
! Output:
!   particle(:) -- coord_struct: Particles with kicks applied.
!-

subroutine apply_fft_3d_kicks (csr, particle)

implicit none

type (csr_struct), target :: csr
type (coord_struct), target :: particle(:)
type (coord_struct), pointer :: p

real(rp) :: dct_ave, factor, pz0, ef, dpz, pz_old
integer :: i, n, n_interp
real(rp), allocatable :: x_interp(:), y_interp(:), z_interp(:), q_interp(:), E_batch(:,:)
integer, allocatable :: interp_idx(:)

!

! Do the calculation with respect to the average of (time - time_ref) so that adding a constant time offset
! will not affect the calculation.

dct_ave = sum(particle%vec(5)/particle%beta, particle%state == alive$) / count(particle%state == alive$)

! Gather coordinates for alive particles. These are used for both the deposition and the field interpolation.

allocate(x_interp(size(particle)), y_interp(size(particle)), z_interp(size(particle)), q_interp(size(particle)))
allocate(interp_idx(size(particle)), E_batch(3, size(particle)))
n_interp = 0
do i = 1, size(particle)
  if (particle(i)%state /= alive$) cycle
  n_interp = n_interp + 1
  x_interp(n_interp) = particle(i)%vec(1)
  y_interp(n_interp) = particle(i)%vec(3)
  z_interp(n_interp) = particle(i)%vec(5) - dct_ave * particle(i)%beta
  q_interp(n_interp) = particle(i)%charge
  interp_idx(n_interp) = i
enddo

call deposit_particles (x_interp(1:n_interp), y_interp(1:n_interp), z_interp(1:n_interp), csr%mesh3d, qa=q_interp(1:n_interp), &
  mesh_growth_factor=space_charge_com%mesh_growth_factor, mesh_shrink_factor=space_charge_com%mesh_shrink_factor)
call space_charge_3d(csr%mesh3d)

! Batch interpolation and kick application
if (n_interp > 0) then
  call interpolate_field_batch(x_interp, y_interp, z_interp, csr%mesh3d, n_interp, E=E_batch)

  !$OMP PARALLEL DO PRIVATE(n, i, p, factor, pz0, ef, dpz, pz_old)
  do n = 1, n_interp
    i = interp_idx(n)
    p => particle(i)
    factor = csr%step_factor * csr%actual_track_step / (p%p0c * p%beta)
    pz0 = sqrt((1.0_rp + p%vec(6))**2 - p%vec(2)**2 - p%vec(4)**2)
    ! Considering magnetic field also, effectively reduces this force by 1/gamma^2
    p%vec(2) = p%vec(2) + E_batch(1,n) * factor / csr%mesh3d%gamma**2
    p%vec(4) = p%vec(4) + E_batch(2,n) * factor / csr%mesh3d%gamma**2
    ef = E_batch(3,n) * factor
    dpz = sqrt_alpha(1 + p%vec(6), ef*ef + 2 * ef * pz0)
    pz_old = p%vec(6)
    p%vec(6) = p%vec(6) + dpz
    call update_beta_after_pz_kick (p, pz_old)
  enddo
  !$OMP END PARALLEL DO
endif

deallocate(x_interp, y_interp, z_interp, q_interp, interp_idx, E_batch)

end subroutine apply_fft_3d_kicks

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Function dspline_len (s_chord0, s_chord1, eleinfo, ref_dir, dlen0) result (dlen)
!
! Routine to calculate the difference in length between the centroid orbit curve length and the projection of
! the curve onto a reference line.
!
! With u = ref_dir, x' and y' the orbit slopes, ds = s_chord1 - s_chord0, and dx and dy the change in x and y, the difference is
! exactly:
!   dlen = Integral: (x'^2 + y'^2) / (1 + sqrt(1 + x'^2 + y'^2)) ds + (1 - u_s) * ds - u_x * dx - u_y * dy
! where (1 - u_s) is evaluated without roundoff problems as (u_x^2 + u_y^2) / (1 + u_s).
! The integral is evaluated using 4-point Gauss-Legendre quadrature.
!
! Input:
!   s_chord0    -- real(rp): Start position along centroid chord.
!   s_chord1    -- real(rp): Stop position along central_chord.
!   eleinfo     -- csr_ele_info_struct: Element info with the orbit splines.
!   ref_dir(3)  -- real(rp), optional: Unit vector, in the chord frame, along the reference line. The sign does not matter.
!                    Default is along the chord.
!   dlen0       -- real(rp), optional: The value of dspline_len(s_chord0, s_chord1, eleinfo), that is, with
!                    the reference line along the chord, if already known. EG: %dL_s of an element. If present, the quadrature is skipped.
!
! Output:
!   dlen -- real(rp): L_curve - L_projection
!-

function dspline_len (s_chord0, s_chord1, eleinfo, ref_dir, dlen0) result (dlen)

implicit none

type (csr_ele_info_struct) eleinfo

real(rp) s_chord0, s_chord1, dlen
real(rp), optional :: ref_dir(3), dlen0
real(rp) s_mid, ds, s, xp2, u(3)
real(rp), parameter :: gl_x(4) = [-0.8611363115940526_rp, -0.3399810435848563_rp, 0.3399810435848563_rp, 0.8611363115940526_rp]
real(rp), parameter :: gl_w(4) = [ 0.3478548451374538_rp,  0.6521451548625461_rp, 0.6521451548625461_rp, 0.3478548451374538_rp]
integer i

!

ds = s_chord1 - s_chord0

if (present(dlen0)) then
  dlen = dlen0
else
  s_mid = (s_chord0 + s_chord1) / 2
  dlen = 0
  do i = 1, 4
    s = s_mid + gl_x(i) * ds / 2
    xp2 = spline1(eleinfo%spline_x, s, 1)**2 + spline1(eleinfo%spline_y, s, 1)**2
    dlen = dlen + gl_w(i) * xp2 / (1 + sqrt(1 + xp2))
  enddo
  dlen = dlen * ds / 2
endif

if (present(ref_dir)) then
  u = ref_dir
  if (u(3) < 0) u = -u
  dlen = dlen + ds * (u(1)**2 + u(2)**2) / (1 + u(3)) - &
                  u(1) * (spline1(eleinfo%spline_x, s_chord1) - spline1(eleinfo%spline_x, s_chord0)) - &
                  u(2) * (spline1(eleinfo%spline_y, s_chord1) - spline1(eleinfo%spline_y, s_chord0))
endif

end function dspline_len

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Function csr_spline_slope (theta) result (slope)
!
! Routine to calculate the slope at an end of the centroid spline of an element given the angle theta
! between the centroid direction and the centroid chord at that end.
!
! For |theta| <= csr_spline_theta_max, slope = tan(theta) so that the spline matches the centroid direction.
! For larger |theta|, a single cubic is a poor fit to the centroid orbit whatever the end slopes are and, compared
! to a heavily split element, tan(theta) gives worse results than a slope that grows linearly with theta.
! Also tan(theta) diverges as |theta| -> pi/2. So beyond csr_spline_theta_max, the slope grows linearly with theta,
! continuous with tan(theta) at csr_spline_theta_max.
!
! Input:
!   theta   -- real(rp): Angle between the centroid direction and the chord. In the range [-pi/2, pi/2].
!
! Output:
!   slope   -- real(rp): Spline slope dx/ds.
!-

function csr_spline_slope (theta) result (slope)

implicit none

real(rp) theta, slope

!

if (abs(theta) <= csr_spline_theta_max) then
  slope = tan(theta)
else
  slope = sign(tan(csr_spline_theta_max) + (abs(theta) - csr_spline_theta_max), theta)
endif

end function csr_spline_slope

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine csr_large_angle_warn (eleinfo)
!
! Routine to issue a warning that the centroid spline for an element is inaccurate since the centroid direction
! at an end of the element is more than csr_spline_theta_max from the centroid chord.
!
! The warning is only issued once for each element. An element is identified by its lattice file, name,
! lattice location and the angle (rounded to a degree). So the warning is issued again if the angle changes or
! for an element of a different lattice.
!
! Input:
!   eleinfo   -- csr_ele_info_struct: Info for the element to warn about.
!-

subroutine csr_large_angle_warn (eleinfo)

implicit none

type (csr_ele_info_struct) eleinfo
type (ele_struct), pointer :: ele
character(500) id
logical warn
character(*), parameter :: r_name = 'csr_large_angle_warn'

!

ele => eleinfo%ele
id = trim(ele%name) // ' ' // trim(ele_loc_name(ele)) // ' ' // int_str(nint(eleinfo%theta_end * 180 / pi))
if (associated(ele%branch)) then
  if (associated(ele%branch%lat)) id = trim(id) // ' ' // ele%branch%lat%input_file_name
endif

warn = .false.

!$OMP CRITICAL (csr_large_angle_warn_list)
if (.not. allocated(csr_large_angle_warned)) allocate (csr_large_angle_warned(0))
if (.not. any(csr_large_angle_warned == id)) then
  csr_large_angle_warned = [csr_large_angle_warned, id]
  warn = .true.
endif
!$OMP END CRITICAL (csr_large_angle_warn_list)

if (.not. warn) return

call out_io (s_warn$, r_name, 'THE BEAM CENTROID DIRECTION AT AN END OF ELEMENT: ' // ele_full_name(ele), &
      'IS \f0.1\ DEGREES FROM THE CHORD JOINING THE CENTROID END POINTS. THIS IS MORE THAN THE 30 DEGREES', &
      '(EG: A BEND OF MORE THAN ABOUT 60 DEGREES) UP TO WHICH THE CUBIC SPLINE FIT TO THE CENTROID ORBIT IS ACCURATE.', &
      'THE 1D CSR AND SPACE CHARGE CALCULATIONS WILL BE INACCURATE HERE. CONSIDER SPLITTING THIS ELEMENT.', &
      '(THIS WARNING IS ONLY GIVEN ONCE FOR EACH ELEMENT.)', r_array = [eleinfo%theta_end * 180 / pi])

end subroutine csr_large_angle_warn

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Function s_ref_to_s_chord (s_ref, eleinfo) result (s_chord)
!
! Routine to calculate s_chord given s_ref.
!
! For a bend, s_chord is the chord coordinate where the centroid spline crosses the plane that is 
! normal to the reference orbit at s_ref. This is solved for using Newton's method.
! If Newton's method fails, a warning is issued and the linear estimate s_ref * L_chord / L_element is used.
!
! Input:
!   s_ref     -- real(rp): s-position along element ref coords.
!   eleinfo   -- csr_ele_info_struct: Element info
!
! Output:
!   s_chord   -- real(rp): s-position along centroid chord.
!-

function s_ref_to_s_chord (s_ref, eleinfo) result (s_chord)

implicit none

type (csr_ele_info_struct), target :: eleinfo
type (ele_struct), pointer :: ele
type (floor_position_struct) local, ref

real(rp) s_ref, s_chord, s_linear, g, t_vec(3), dr0(3), dr(3), dt(3), f, df, ds
integer i

character(*), parameter :: r_name = 's_ref_to_s_chord'

!

ele => eleinfo%ele
g = ele%value(g$)
s_linear = s_ref * eleinfo%L_chord /ele%value(l$)
s_chord = s_linear

! The ends are handled exactly since I_csr checks for s_chord == 0.

if (s_ref == 0) then
  s_chord = 0
elseif (s_ref == ele%value(l$)) then
  s_chord = eleinfo%L_chord
elseif ((ele%key == sbend$ .or. ele%key == rf_bend$) .and. abs(g) > 1d-5) then
  local%r = [0.0_rp, 0.0_rp, s_ref]
  ref = coords_local_curvilinear_to_floor (local, ele)
  ! Work in the chord frame.
  ! Subtract the floor coordinates, which can be large, once outside the loop so that roundoff does not
  ! limit how small the Newton steps can get.
  t_vec = matmul(ref%w(:,3), eleinfo%w_chord)               ! Reference orbit direction.
  dr0 = matmul(eleinfo%floor0%r - ref%r, eleinfo%w_chord)
  ds = 0

  do i = 1, 20
    dr = [spline1(eleinfo%spline_x, s_chord), spline1(eleinfo%spline_y, s_chord), s_chord] + dr0
    dt = [spline1(eleinfo%spline_x, s_chord, 1), spline1(eleinfo%spline_y, s_chord, 1), 1.0_rp]
    f = dot_product(dr, t_vec)
    ! df = |dt| * cos(angle between centroid and reference orbit). This is near 1 unless something is very wrong.
    df = dot_product(dt, t_vec)
    if (abs(df) < 1d-3) exit
    ds = -f / df
    s_chord = s_chord + ds
    if (abs(ds) < 1d-14 * abs(eleinfo%L_chord) + 1d-15) exit
  enddo

  ! Use a looser tolerance here in case roundoff kept the last step above the tolerance used in the loop.
  ! Also check that the solution is within the element.

  if (abs(df) < 1d-3 .or. abs(ds) > 1d-10 * abs(eleinfo%L_chord) + 1d-12 .or. &
                      s_chord / eleinfo%L_chord < -1d-6 .or. s_chord / eleinfo%L_chord > 1 + 1d-6) then
    call out_io (s_warn$, r_name, 'CANNOT FIND WHERE THE BEAM CENTROID CROSSES THE PLANE NORMAL TO THE REFERENCE ORBIT', &
                                  'AT S = \es12.4\ (FROM THE ENTRANCE END) IN ELEMENT: ' // ele_full_name(ele), &
                                  'A LINEAR ESTIMATE FOR THE KICK POINT WILL BE USED INSTEAD.', r_array = [s_ref])
    s_chord = s_linear
  endif
endif

end function s_ref_to_s_chord







!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!+
! Subroutine track1_bunch_csr3d (bunch, ele, centroid, err, bunch_track)
!
! EXPERIMENTAL. NOT CURRENTLY OPERATIONAL!
!
! Routine to track a bunch of particles through an element using
! steady-state 3D CSR.
!
!
! Input:
!   bunch         -- Bunch_struct: Starting bunch position.
!   ele           -- Ele_struct: The element to track through. Must be part of a lattice.
!   centroid(0:)  -- coord_struct, Approximate beam centroid orbit for the lattice branch.
!                      Calculate this before beam tracking by tracking a single particle.
!   s_start       -- real(rp), optional: Starting position relative to ele. Default = 0
!   s_end         -- real(rp), optional: Ending position. Default is ele length.
!   bunch_track   -- bunch_track_struct, optional: Existing tracks. If bunch_track%n_pt = -1 then
!                        Overwrite any existing track.
!
! Output:
!   bunch       -- Bunch_struct: Ending bunch position.
!   err         -- Logical: Set true if there is an error. EG: Too many particles lost.
!   bunch_track -- bunch_track_struct, optional: track information if the tracking method does
!                        tracking step-by-step. When tracking through multiple elements, the 
!                        trajectory in an element is appended to the existing trajectory. 
!
!
! Notes:
!   The core routines are from the OpenCSR package developed at:
!   https://github.com/ChristopherMayes/OpenCSR
!
!-

subroutine track1_bunch_csr3d (bunch, ele, centroid, err, s_start, s_end, bunch_track)

implicit none

type (bunch_struct), target :: bunch
type (coord_struct), pointer :: c0, p
type (ele_struct), target :: ele
type (bunch_track_struct), optional :: bunch_track
type (branch_struct), pointer :: branch
type (ele_struct) :: runt
type (csr_struct), target :: csr
type (coord_struct), target :: centroid(0:)
type (coord_struct), pointer :: particle(:)

real(rp), optional :: s_start, s_end
real(rp) s0_step
real(rp) e_tot, ds_step
real(rp) Evec(3), factor, pz0
integer i, j, n, ie, ns, nb, n_step, n_live, i_step

character(*), parameter :: r_name = 'track1_bunch_csr3d'
logical err, err_flag, parallel0, parallel1

! EXPERIMENTAL. NOT CURRENTLY OPERATIONAL!

! Init

err = .true.
branch => pointer_to_branch(ele)

! This calc is only valid in SBEND elements, nonzero length
! No CSR for a zero length element.
! And taylor elements get ignored.
if (ele%value(l$) == 0 .or. ele%key /= sbend$) then
  call track1_bunch_hom (bunch, ele)
  err = .false.
  return
endif

! Set gamma, mesh size
c0 => centroid(ele%ix_ele)
call convert_pc_to((1+c0%vec(6)) * c0%p0c, c0%species, gamma = csr%mesh3d%gamma)
csr%mesh3d%nhi = space_charge_com%csr3d_mesh_size

! n_step is the number of steps to take when tracking through the element.
! csr%ds_step is the true step length.

particle => bunch%particle
! make sure that ele_len / track_step is an integer.

call csr_track_step_calc (ele, n_step, csr%ds_track_step, err_flag)
if (err_flag) return
csr%species = bunch%particle(1)%species

if (.not. allocated(csr%position)) allocate(csr%position(size(particle)))
if (size(csr%position) < size(particle)) then
  deallocate(csr%position)
  allocate(csr%position(size(particle)))
endif

!----------------------------------------------------------------------------------------
! Loop over the tracking steps
! runt is the element that is tracked through at each step.

call save_a_bunch_step (ele, bunch, bunch_track, s_start)

do i_step = 0, n_step

  ! track through the runt

  if (i_step /= 0) then
    call element_slice_iterator (ele, branch%param, i_step, n_step, runt, s_start, s_end)
    call track1_bunch_hom (bunch, runt)
  endif
  particle => bunch%particle
  
  s0_step = i_step * csr%ds_track_step
  if (present(s_start)) s0_step = s0_step + s_start

  e_tot = ele%value(e_tot$)
  call convert_total_energy_to (e_tot, branch%param%particle, csr%gamma, beta = csr%beta)
  csr%gamma2 = csr%gamma**2

  ! Bin particles
  ! TODO: simplify this into a function, and use the function above for fft_3d
  n = 0
  do i = 1, size(particle)
    p => particle(i)
    if (p%state /= alive$) cycle
    n = n + 1
    csr%position(n)%r = p%vec(1:5:2)
    csr%position(n)%charge = p%charge
  enddo
  call deposit_particles (csr%position(1:n)%r(1), csr%position(1:n)%r(2), csr%position(1:n)%r(3), csr%mesh3d, qa=csr%position(1:n)%charge, &
    mesh_growth_factor=space_charge_com%mesh_growth_factor, mesh_shrink_factor=space_charge_com%mesh_shrink_factor)  

  ! Give particles a kick
  ! TODO: simplify with fft_3d
  print *, '---------- CSR Steady_State_3D ----------'
  
  call csr3d_steady_state_solver(csr%mesh3d%rho/product(csr%mesh3d%delta), &
              csr%mesh3d%gamma, ele%value(rho$), csr%mesh3d%delta, csr%mesh3d%efield, normalize=.false.)
  
  ! Handle first and last steps for half-kicks
  csr%kick_factor = csr%ds_track_step
  if (i_step == 0 .or. i_step == n_step) csr%kick_factor = csr%kick_factor / 2
  print *, 'kick by ds', csr%kick_factor, i_step
  
  
  print *, 'Interpolating field and kicking particles'
  do i = 1, size(particle)
    p => particle(i)
    if (p%state /= alive$) cycle
    call interpolate_field(p%vec(1), p%vec(3), p%vec(5), csr%mesh3d, E=Evec)

    factor = csr%kick_factor / (p%p0c  * p%beta) 

    pz0 = sqrt( (1.0_rp + p%vec(6))**2 - p%vec(2)**2 - p%vec(4)**2 ) ! * p0 
    p%vec(2) = p%vec(2) + Evec(1)*factor
    p%vec(4) = p%vec(4) + Evec(2)*factor
    p%vec(6) = sqrt(p%vec(2)**2 + p%vec(4)**2 + (Evec(3)*factor + pz0)**2) -1.0_rp
    ! Set beta
    call convert_pc_to (p%p0c * (1 + p%vec(6)), p%species, beta = p%beta)
  enddo

  call save_a_bunch_step (ele, bunch, bunch_track, s0_step)

enddo

err = .false.

end subroutine track1_bunch_csr3d

end module
