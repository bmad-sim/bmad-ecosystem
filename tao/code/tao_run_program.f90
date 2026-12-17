!+
! Subroutine tao_run_python_script (script, lines, err)
!
! Routine to run a python3 script with lines(:) fed to the script's standard input.
! This is used by the "-python" switch of the "show" and "pipe" commands.
! See tao_run_program for more details.
!
! Input:
!   script    -- character(*): Script name. May be followed by arguments for the script.
!   lines(:)  -- character(*): Lines to feed to the script.
!
! Output:
!   err       -- logical, optional: Set True if there is an error.
!-

subroutine tao_run_python_script (script, lines, err)

use tao_interface, dummy => tao_run_python_script

implicit none

character(*) script, lines(:)
character(400) script_name, full_name
character(*), parameter :: r_name = 'tao_run_python_script'

integer n_name
logical, optional :: err
logical exists, valid

!

if (present(err)) err = .true.

call string_trim(script, script_name, n_name)
if (n_name == 0) then
  call out_io (s_error$, r_name, 'NO PYTHON SCRIPT NAME GIVEN.')
  return
endif

call fullfilename(script_name(1:n_name), full_name, valid)
inquire (file = full_name, exist = exists)
if (.not. valid .or. .not. exists) then
  call out_io (s_error$, r_name, 'PYTHON SCRIPT NOT FOUND: ' // script_name(1:n_name))
  return
endif

call tao_run_program ('python3 ' // trim(full_name) // ' ' // trim(script_name(n_name+1:)), lines, err)

end subroutine tao_run_python_script

!----------------------------------------------------------------------
!----------------------------------------------------------------------
!----------------------------------------------------------------------
!+
! Subroutine tao_run_program (command, lines, err)
!
! Routine to run a shell command with lines(:) fed to the command's standard input.
! This is used by the "-program" and "-python" switches of the "show" and "pipe" commands.
!
! The lines are written to a temporary file and the command is run via:
!   ( <command> ) < <temp_file>
! The parentheses mean that a pipeline like "sort | head" gets the lines as a whole.
! The command's output goes directly to the terminal. The temporary file is deleted afterwards.
!
! Input:
!   command   -- character(*): Shell command to run.
!   lines(:)  -- character(*): Lines to feed to the command.
!
! Output:
!   err       -- logical, optional: Set True if there is an error.
!-

subroutine tao_run_program (command, lines, err)

use tao_interface, dummy => tao_run_program
use iso_fortran_env, only: output_unit

implicit none

character(*) command, lines(:)
character(400) tmp_dir, tmp_file
character(*), parameter :: r_name = 'tao_run_program'

integer, save :: n_call = 0
integer iu, i, ios, ix, dt(8)
logical, optional :: err
logical err_flag

!

if (present(err)) err = .true.

if (command == '') then
  call out_io (s_error$, r_name, 'NO COMMAND GIVEN.')
  return
endif

! Write lines to a temporary file.

call get_environment_variable('TMPDIR', tmp_dir)
if (tmp_dir == '') call get_environment_variable('TEMP', tmp_dir)
if (tmp_dir == '') tmp_dir = '/tmp'
ix = len_trim(tmp_dir)
if (tmp_dir(ix:ix) /= '/' .and. tmp_dir(ix:ix) /= char(92)) tmp_dir(ix+1:) = '/'

n_call = n_call + 1
call date_and_time(values = dt)
write (tmp_file, '(2a, i2.2, i2.2, i2.2, i3.3, a, i0, a)') trim(tmp_dir), 'tao_program_input_', &
                                                    dt(5), dt(6), dt(7), dt(8), '_', n_call, '.txt'

iu = lunget()
open (iu, file = tmp_file, status = 'REPLACE', iostat = ios)
if (ios /= 0) then
  call out_io (s_error$, r_name, 'CANNOT OPEN TEMPORARY FILE: ' // tmp_file)
  return
endif

do i = 1, size(lines)
  write (iu, '(a)') trim(lines(i))
enddo
close (iu)

! Run the command. Flush stdout first so Tao and command output appear in order.

flush(output_unit)
call system_command ('( ' // trim(command) // ' ) < "' // trim(tmp_file) // '"', err_flag)
if (err_flag) call out_io (s_error$, r_name, 'COMMAND RETURNED AN ERROR: ' // command)

open (iu, file = tmp_file)
close (iu, status = 'DELETE')

if (present(err)) err = err_flag

end subroutine tao_run_program

!----------------------------------------------------------------------
!----------------------------------------------------------------------
!----------------------------------------------------------------------
!+
! Subroutine tao_show_this_capture (what, result_id, lines, nl)
!
! Wrapper for tao_show_this that makes sure that all the output ends up in the lines(:) array.
!
! Some "show" subcommands (EG: "show variables -bmad", "show constraints", "show optimizer") print some
! or all of their output directly using out_io instead of returning it in lines(:). Here the s_blank$ level
! out_io output is diverted to a scratch file and then put in lines(:) ahead of what tao_show_this returned.
! Warning and error messages are not diverted.
!
! Input:
!   what      -- character(*): What to show.
!
! Output:
!   result_id -- character(*): See tao_show_this.
!   lines(:)  -- character(*), allocatable: Output lines.
!   nl        -- integer: Number of lines.
!-

subroutine tao_show_this_capture (what, result_id, lines, nl)

use tao_interface, dummy => tao_show_this_capture

implicit none

type (out_io_output_direct_struct) out_dir_state

integer nl, n_cap, i, iu, ios

character(*) what, result_id
character(*), allocatable :: lines(:)
character(*), parameter :: r_name = 'tao_show_this_capture'
character(n_char_show) line

!

iu = lunget()
open (iu, status = 'SCRATCH', recl = n_char_show, iostat = ios)
if (ios /= 0) then
  call out_io (s_error$, r_name, 'CANNOT OPEN SCRATCH FILE.')
  call tao_show_this (what, result_id, lines, nl)
  return
endif

call output_direct (get = out_dir_state)
call output_direct (iu, print_and_capture = .false., min_level = s_blank$, max_level = s_blank$)
call tao_show_this (what, result_id, lines, nl)
call output_direct (set = out_dir_state)

! Count the diverted lines and then put them in front of the returned lines.

rewind (iu)
n_cap = 0
do
  read (iu, '(a)', iostat = ios) line
  if (ios /= 0) exit
  n_cap = n_cap + 1
enddo

if (n_cap > 0) then
  if (nl + n_cap > size(lines)) call re_allocate (lines, nl+n_cap, .false.)
  do i = nl, 1, -1
    lines(i+n_cap) = lines(i)
  enddo

  rewind (iu)
  do i = 1, n_cap
    read (iu, '(a)') lines(i)
  enddo
  nl = nl + n_cap
endif

close (iu)

end subroutine tao_show_this_capture
