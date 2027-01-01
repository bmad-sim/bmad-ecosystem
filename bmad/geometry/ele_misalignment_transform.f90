!+
! Subroutine ele_misalignment_transform (ele, set, x, y, ds_center, to_edge, s_dir, position, is_misaligned)
!
! Routine to transform a transverse position between laboratory and element body coordinates.
! The misalignments are the offsets and the pitches and, for a bend, the roll and the ref_tilt. 
! The tilt of a non-bend element is not part of this transformation.
!
! This is the position part of offset_particle and is independent of the state of any particle.
! If the element is not misaligned (is_misaligned = False), the position argument is not set.
!
! Input:
!   ele             -- ele_struct: Element.
!   set             -- logical: 
!                       T (= set$)   -> Transform from lab coords to element body coords.
!                       F (= unset$) -> Transform from element body coords to lab coords.
!   x, y            -- real(rp): Transverse position before the transformation.
!   ds_center       -- real(rp): Distance to the center of the element from the longitudinal position of the point.
!                       If set = set$:   In lab coords:  Nominal center - s_pos.
!                       If set = unset$: In body coords: Body center - s_pos.
!   to_edge         -- logical: Used with bends.
!                       T -> The output position is in the frame of reference of the edge of the element.
!                              With set = set$ this is the body edge. With set = unset$ this is the nominal edge.
!                              Which edge is determined by s_dir. This is used when a particle will be drifted to the edge.
!                       F -> The output position is in the frame of reference at the longitudinal position of the point.
!   s_dir           -- integer: Direction of travel (ele%orientation * orbit%direction * orbit%time_dir). 
!                       If set = set$:   +1 -> Use the entrance edge (in body coords), -1 -> Use the exit edge.
!                       If set = unset$: +1 -> Use the exit edge (in body coords), -1 -> Use the entrance edge.
!
! Output:
!   position        -- floor_position_struct: Transformed position. Only set if is_misaligned = True.
!     %r(3)             [x, y, s] position. 
!                         If set = set$:   s is relative to the entrance end (in body coords). 
!                         If set = unset$: s is relative to the upstream end (in lab coords).
!     %w(3,3)           Rotation matrix to transform vectors (momentum, spin) to the new coords.
!   is_misaligned   -- logical: True if the element has misalignments. False if not.
!-

subroutine ele_misalignment_transform (ele, set, x, y, ds_center, to_edge, s_dir, position, is_misaligned)

use bmad_interface, dummy => ele_misalignment_transform

implicit none

type (ele_struct) ele
type (floor_position_struct) position

real(rp) x, y, ds_center
real(rp) xp, yp, x_off, y_off, z_off, ref_tilt, ws(3,3), L_mis(3), L_half, ds

integer s_dir
integer key

logical set, to_edge, is_misaligned

!

is_misaligned = .false.
if (.not. has_orientation_attributes(ele)) return
if (ele%value(dispatch$) == no_misalignment$) return

key = ele%key
if (key == rf_bend$) key = sbend$

x_off = ele%value(x_offset_tot$)
y_off = ele%value(y_offset_tot$)
z_off = ele%value(z_offset_tot$)
xp    = ele%value(x_pitch_tot$)
yp    = ele%value(y_pitch_tot$)
ref_tilt = ele%value(ref_tilt_tot$)

if (key == sad_mult$) then
  x_off = x_off + ele%value(x_offset_mult$)
  y_off = y_off + ele%value(y_offset_mult$)
endif

is_misaligned = (x_off /= 0 .or. y_off /= 0 .or. z_off /= 0 .or. xp /= 0 .or. yp /= 0 .or. &
                                                        (key == sbend$ .and. ele%value(roll$) /= 0))
if (.not. is_misaligned) return

L_half = 0.5_rp * ele%value(l$)
position%r = [x, y, 0.0_rp]
call mat_make_unit (position%w)

!----------------------------------------------------------------
! Set: Lab to body.

if (set) then

  if (key == sbend$ .and. (ele%value(g$) /= 0 .or. ref_tilt /= 0 .or. ele%value(roll$) /= 0)) then
    position = bend_shift(position, ele%value(g$), ele%orientation*ds_center, ref_tilt = ref_tilt)

    call ele_misalignment_L_S_calc(ele, L_mis, ws)
    ws = transpose(ws)
    position%r = matmul(ws, position%r - L_mis)
    position%w = matmul(ws, position%w)

    if (ref_tilt /= 0) then
      position = bend_shift(position, ele%value(g$), -L_half, ref_tilt = ref_tilt)
      ws = w_mat_for_tilt(-ref_tilt)
      position%r = matmul(ws, position%r)
      position%w = matmul(ws, position%w)
      position = bend_shift(position, ele%value(g$), L_half)
    endif        

    if (to_edge) then
      position = bend_shift(position, ele%value(g$), -s_dir*L_half)
      position%r(3) = position%r(3) + (1 - s_dir) * L_half
    else
      if (ele%value(g$) == 0) then
        ds = -ele%orientation*ds_center
      else
        ds = ele%value(rho$) * atan2(position%r(3)*ele%value(g$), 1.0_rp + position%r(1)*ele%value(g$))
      endif
      position = bend_shift(position, ele%value(g$), ds)
      position%r(3) = position%r(3) + L_half + ds
    endif

  ! Else not a bend or a bend with zero bending angle

  else
    position%r  = position%r - [x_off, y_off, z_off+ele%orientation*ds_center]
    call floor_angles_to_w_mat (xp, yp, 0.0_rp, w_mat_inv = ws)
    position%r = matmul(ws, position%r)
    position%w = matmul(ws, position%w)
    position%r(3) = position%r(3) + L_half
  endif

!----------------------------------------------------------------
! Unset: Body to lab.

else

  if (key == sbend$ .and. (ele%value(g$) /= 0 .or. ref_tilt /= 0 .or. ele%value(roll$) /= 0)) then
    position = bend_shift(position, ele%value(g$), ds_center)

    if (ref_tilt /= 0) then
      position = bend_shift(position, ele%value(g$), -L_half)
      ws = w_mat_for_tilt(ref_tilt)
      position%r = matmul(ws, position%r)
      position%w = matmul(ws, position%w)
      position = bend_shift(position, ele%value(g$), L_half, ref_tilt = ref_tilt)
    endif

    call ele_misalignment_L_S_calc(ele, L_mis, ws)
    position%r = matmul(ws, position%r) + L_mis
    position%w = matmul(ws, position%w)

    ! Coordinates when drifting to the bend ends are the coordinates at the end. 
    ! Coordinates when not drifting are the coordinates at the longitudinal position of the point.
    if (to_edge) then
      position = bend_shift(position, ele%value(g$), s_dir*L_half, ref_tilt = ref_tilt)
      position%r(3) = position%r(3) + (1 + s_dir) * L_half
    else
      if (ele%value(g$) == 0) then
        ds = -ds_center
      else
        ds = ele%value(rho$) * atan2(position%r(3)*ele%value(g$), 1.0_rp + position%r(1)*ele%value(g$))
      endif
      position = bend_shift(position, ele%value(g$), ds, ref_tilt = ref_tilt)
      position%r(3) = position%r(3) + L_half + ds
    endif

  ! Else not a bend or a bend with zero bending angle

  else
    position%r(3) = position%r(3) - ds_center
    call floor_angles_to_w_mat (xp, yp, 0.0_rp, w_mat = ws)
    position%r = matmul(ws, position%r)
    position%w = matmul(ws, position%w)
    position%r  = position%r + [x_off, y_off, z_off+L_half]
  endif

  if (ele%orientation == -1) position%r(3) = ele%value(l$) - position%r(3)

endif

end subroutine ele_misalignment_transform
