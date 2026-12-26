# Changelog

Log started 2024-01-01.

Types of entries:
- `Added` for new features.
- `Changed` for changes in existing functionality.
- `Deprecated` for soon-to-be removed features.
- `Removed` for now removed features.
- `Fixed` for any bug fixes.
- `Security` in case of vulnerabilities.

- 2026-12-24 Fixed: In translating to MAD-8, MAD-X or Elegant, an element with a finite `hkick` or `vkick` (EG: a
  `quadrupole`) was replaced by two kickers and a unit matrix, so the element's own fields and length were lost.
  The element is now kept between the two kickers. Also the length of collimators is now written for Elegant.
  When translating to MAD without a reference orbit, the fringe maps of a `quadrupole` or `sbend` are now calculated
  using a properly initialized zero orbit. Before, the maps were garbage or the program stopped.
- 2026-12-24 Fixed: Translation to Elegant `ematrix` elements (`taylor`, `match`, and elements replaced by a
  matrix model such as `sol_quad`). Second order `taylor` terms were written as `Rij` instead of `Tijk`, so they
  replaced the first order terms. Bmad phase space coordinates are now converted to Elegant coordinates:
  slopes instead of momenta, and path length, which has the opposite sign to z and includes the element length.
  The length of a `match` element is now also written.
- 2026-12-21 Fixed: After `expand_lattice`, setting a parameter of a directly named `super_slave` or
  `multipass_slave` in a lattice file (`b#1[k1] = 0.1`) was silently ignored if `attribute_free` says
  the parameter is controlled by the lord. This is now an error. Issue #2328. Regression test
  `parse_test` covers this.
- 2026-12-21 Fixed: Tao commands like `set ele b* k1 = ele::b*[k1]|design` and `change ele b* k1 @ele::b*[k1]`
  failed with an array size mismatch if the list matched both lords and their slaves. This came from
  #2319, which dropped slaves whose lord is also matched from all `ele::` lists. Slaves are now only
  dropped in the argument of `sum`, `average`, and `rms`, where double counting matters. Otherwise
  there is again one value per matched element. `min` and `max` also use all matched elements, so
  `max(ele::b*[beta_a])` includes values at the slaves.
- 2026-12-21 Fixed: The magnetic and electric multipoles of a multipass element were ignored in tracking,
  except with runge_kutta, and a multipass `multipole` element gave a segmentation fault when the lattice
  was parsed. `makeup_multipass_slave` removed the multipoles of the slave and did not transfer the ones
  of the lord. `multipole_ele_to_ab` and `multipole_ele_to_kt` now get the multipoles from the lord. The
  field is the same for all passes, so normalized multipoles scale as 1/p0c. `show ele` and the Tao
  `pipe ele:multipoles` and `pipe ele:elec_multipoles` commands now show the multipoles for the slaves.
  Lattices with multipoles in multipass elements will give different results. (#2335)
- 2026-12-21 Fixed: PTC tracking ignored the electric multipoles of superimposed elements.
- 2026-12-21 Fixed: The Taylor map of an element that is superimposed upon was not remade when a multipole
  was changed by a power of 2. EG: Changing `b2` from 1 to 2.
- 2026-12-21 Changed: The CSR, slice space charge and FFT 3D space charge kicks now update `%beta` and
  `%vec(5)` with the new routine `update_beta_after_pz_kick`, the roundoff-free update used for wake kicks
  (2026-12-20 entry), instead of scaling `%vec(5)` by the ratio of two independently rounded betas. z
  changes by a few ulps, and a particle whose momentum becomes zero or negative is marked as `lost_pz$`.
- 2026-12-20 Fixed: `long_term_tracking_mpi` hung with more than one process when `ltt%simulation_mode`
  was not upper case (issue #2196). The slaves compared the mode with `"BEAM"` before it was upcased,
  exited, and left the master waiting in `MPI_Barrier`. `ltt_read_params` now upcases the mode. Simulation
  modes other than `"BEAM"` also hung with more than one process, and crashed after the run with one
  process. They are now run by the master alone, the same way as with `long_term_tracking`. The
  `"INDIVIDUAL"` mode MPI code, which never worked, is removed. With one process, `"BEAM"` mode now calls
  `mpi_finalize` before stopping. The `Number_of_wake_elements` header line no longer prints garbage
  when the lattice has no wakes.
- 2026-12-20 Fixed: The `%beta` and `%vec(5)` update after wake kicks (2026-12-18 entry) recomputed beta
  from `%vec(6)` and scaled `%vec(5)` by the ratio of two independently rounded betas. That shifted z by up
  to ~3 ulps, differently on different platforms, and moved even particles that were not kicked. The
  update now scales by `1 + d` with `d = beta_new/beta_old - 1` computed from the momentum change without
  cancellation: z is correctly rounded and unkicked particles are untouched. `wake_test` LR-P20/LR-P40
  are back to `ABS 1E-19`.
- 2026-12-18 Fixed: Short-range and long-range wake kicks changed a particle's `%vec(6)` but left
  `%beta` and `%vec(5)` unchanged. bmad_standard lcavity tracking uses `%beta` to convert to energy
  coordinates, so after a wake kick at the cavity center it shifted the particle's arrival time in
  proportion to its energy kick, with the wrong sign. At low energy this changes the bunch length and,
  after a bunch compressor, the compression. `track1_sr_wake` and `track1_lr_wake` now update `%beta`
  and `%vec(5)`, keeping `%t`, as for the CSR kick. A particle left with zero or negative momentum by a
  wake kick is now marked as `lost_pz$`. Regression test `wake_test` checks the arrival time
  shift in a 7 MeV lcavity against runge_kutta tracking.
- 2026-11-21 Fixed: Bunch tracking in OpenMP threads lost speed as threads were added. `check_aperture_limit`
  wrote zero to `param%unstable_factor` at every entry and surviving exit while `track1_bunch_hom` and
  `track_bunch_time` passed the shared `branch%param` to all threads, bouncing its cache line across cores.
  `check_aperture_limit` now writes `param%unstable_factor` only when it changes, and the parallel bunch
  loops give each thread a private copy of `branch%param`. Results are unchanged.
- 2026-11-12 Changed: Beam tracking through an element whose only short-range wake is a `z_long` table
  is faster. The particles were sorted in z at every such element but only the pseudo-mode and
  long-range wakes need the ordering. With 100k particles the `z_long` wake is now about three times
  faster. Results are unchanged.
- 2026-11-03 Fixed: `hkick` and `vkick` were applied twice by bmad_standard tracking through wiggler
  (planar and helical models), rfcavity, lcavity and crab_cavity elements, and not at all by
  runge_kutta tracking through planar and helical model wigglers. Also fixed: runge_kutta applied only
  the fraction l_active/l of the kick in rfcavity and lcavity elements, bmad_standard applied half
  the kick in a zero length quadrupole, and pipe elements ignored their kicks and multipoles.
- 2026-11-04 Fixed: A crab_cavity with a magnetic multipole gave NaN with runge_kutta tracking and hung
  time_runge_kutta tracking, since the field was divided by `l_active`, which a crab_cavity does not
  have. With the default `scale_multipoles = T` the multipoles also triggered a fatal "CONFUSION!" error.
- 2026-11-04 Added: Regression test `pytao/kicks/test_small_kicks.py` which checks the first order kick
  from every kick and multipole attribute of every element type against the formulas in the manual, for
  every tracking method. Known discrepancies are recorded in the test as expected failures.
- 2026-10-20 Added: The long_term_tracking program now accepts `ltt%ele_write_at` without extraction
  tracking. In `BEAM` mode with `BMAD` tracking, beam files are written at matching ring elements on
  the same turns that end-of-turn beam files are written. This works with and without MPI.
- 2026-10-20 Fixed: With MPI, long_term_tracking skipped end-of-turn beam files on turns that were not
  also averages or particle output turns.
- 2026-08-11 Fixed: Reference energy calculation for an lcavity whose field overlaps other elements.
  In the overlap regions the super_slave is an em_field element and such a slave was given the full
  energy gain of the lcavity lord instead of its share. This resulted in a wrong reference energy
  and in "Stale bookkeeping status flags detected" errors.
- 2026-08-19 Added: The Tao `pipe ele:wake` command accepts two new `{who}` values, `sr_z_long` and
  `sr_z_long_table`, which return the parameters and the tabulated (z, W(z)) points of the
  short-range longitudinal z-dependent wake. Previously only the pseudo-mode representation of the
  short-range wake was accessible through the pipe interface.

- 2026-08-13 Fixed: With Runge-Kutta tracking, the wall intersection point of a particle that hit an
  aperture during the first integration step was not computed and the particle was left at the end
  point of the step. With CSR/space charge tracking, where an element is tracked as a set of slices
  and each slice restarts the integration, this produced nonphysical spikes in the distribution of
  wall hits spaced by `ds_track_step`.

- 2026-08-10 Fixed: Radiation integrals no longer depend upon how a magnet is sliced. Two bugs in
  the integration were fixed: The non-cached calculation evaluated the integrands 1 mm inside the
  element at the downstream end, and the cached calculation used a set of cache points that did not
  line up with the points where the integrands are evaluated so that the interpolation between cache
  points introduced an error that varied with the slicing.

- 2024-05-06 Fixed Tao `cut` command orbit setting.

- 2024-04-24 Removed: srdt_lsq_soln program since it is not supported and Tao has this functionality.

- 2024-04-24 Fixed: Foil tracking when there is an offset.

- 2024-04-23 Changed: HomeBrew and MacPorts now automatically detected.

- 2024-04-19 Removed: Gprof references in compile scripts.

- 2024-04-19 Changed: Tweak to speed up offset_particle when there are no offsets.

- 2024-04-16 Fixed: `set_ele_attribute` routine will now set err_flag True on error with unknown variable in expression.

- 2024-04-16 Added: New Tao global: `global%beam_dead_cutoff`

- 2024-04-16 Fixed: Bug traced to OMP and multipole caching. Problem is that if auto_bookkeeper is
turned off initially, the cache is not use. Track1_bunch_csr turns it on for speed but
then tracking with OMP gives a race condition when the cache gets initialized during tracking.

- 2024-04-16 Fixed: Ramper bookkeeping when rampers control overlays and groups. 
The new bookkeeping is more efficient in terms of computation time.

- 2024-04-15 Added: New Tao command: `show rampers`.

- 2024-04-06 Changed: Foil element attribute drel_thickness_dx changed to dthickness_dx.

- 2024-03-29 Fixed: Corrected sbend changed attribute bookkeeping for k1 and k2. 

- 2024-03-28 Fixed: m56 calc for standing_wave lcavity.

- 2024-03-28 Fixed: Fix setting of lat_sigma_calc_needed logical in Tao.

- 2024-03-28 Fixed: Tao now checks for call file infinite loop.

- 2024-03-28 Fixed: Fix expression eval when there is an evaluation range in Tao.

- 2024-03-27 Added: Added `ltt_com%ltt_tracking_happening_now` in long_term_tracking for use in custom code.

- 2024-03-27 Added: "Bunch0" combined bunch for averages output in long_term_tracking.

- 2024-03-27 Fixed:  Reduced unnecessary output for tune_scan program.

- 2024-03-25 Fixed: Now MPI messages will go through out_io for long_term_tracking.

- 2024-03-25 Fixed: Added negative thickness error checking for foil element.

- 2024-03-23 Added: `SWAVE` parameter to translation between Bmad and MAD8.

- 2024-03-22 Fixed: Test of particle outside of RF bucket ignoring closed orbit z.

- 2024-03-21 Added: `ltt%print_info_messages` parameter for long_term_tracking.

- 2024-03-20 Fixed: Particle z-calc with beam init and multiple bunches. 

- 2024-03-18 Added: output_only_last_turns and output_combined_bunches parameters to long_term_tracking. 

- 2024-03-12 Fixed: long_term_tracking extraction tracking. 

- 2024-03-06 Fixed: Tao confusion with multiple universes with the same lattice and Rf is to be turned off.

- 2024-03-06 Fixed: Fix radiation calc for taylor element with finite length.

- 2024-03-06 Fixed: Tao now checks for call file infinite loop.

- 2024-02-26 Fixed: Correction to `track_a_lcavity` ref time calc.

- 2024-02-25 Fixed: Spin tracking will not respect element is_on = False setting.

- 2024-02-25 Fixed: Now chrom.w_a, etc. datums can be used with open lattice. 

- 2024-02-18 Fixed: Now long_term_tracking with energy ramping will properly init particles.

- 2024-02-16 Fixed: Eigen anal from sigma matrix.

- 2024-02-13 Fixed: Phase trombone tune set.

- 2024-02-12 Fixed: Reinstated phase_trombone in closed geometry lattice.

- 2024-02-13 Fixed: Add mode flip warning in Tao.

- 2024-02-13 Fixed: Phase trombone tune set. 

- 2024-02-12 Fixed: Updated tune_scan program to properly insert phase trombone element. 

- 2024-02-11 Added: `t_center` to `beam_init_struct`. 

- 2024-02-10 Added: Basic control_lord (for feedback elements) parsing is done. (#796)

- 2024-02-09 Added: New dispersion derivative. 

- 2024-02-09 Fixed: Fixed aperture_type set for super_slaves. (#792)

- 2024-02-05 Added: Added energy kick to beambeam tracking. (#766)

- 2024-01-18 Added: Code for pointing at cartesian_map(N)%term components.

- 2024-01-17 Fixed: Expression parsing of ...+d+....

- 2024-01-15 Fixed: Sliced crab_cavity phase calc.

- 2024-01-14 Added: *INDIVIDUAL* mode to the long_term_tracking program for resonant extraction simulations.

- 2024-01-11 Fixed: Linear beambeam spin tracking.

- 2024-01-11 Fixed: Corrected `ltt_init_tracking` logic for when beam init is needed.

- 2024-01-11 Fixed: SAD quad to bmad sad_mult translation.

- 2024-01-11 Added: *foil* lattice element for simulating things like charge stripping, emittance smoothing, etc.
