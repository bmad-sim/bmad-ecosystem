# Changelog

Log started 2024-01-01.

Types of entries:
- `Added` for new features.
- `Changed` for changes in existing functionality.
- `Deprecated` for soon-to-be removed features.
- `Removed` for now removed features.
- `Fixed` for any bug fixes.
- `Security` in case of vulnerabilities.

- 2027-01-01 Fixed: Radiation damping and excitation in `sad_mult`, `sol_quad`, and `solenoid` elements. Issue #2364. The
  canonical momentum was used for the direction of motion in place of the kinetic momentum. This affected `emit_6d`,
  tracking with radiation, and the integrals used for the spin polarization calculation in Tao.

- 2027-01-01 Fixed: Several errors in the radiation matrices used by `emit_6d` and by tracking with radiation. Damping
  partition numbers, emittances, and the closed orbit with damping will change.
  + The damping matrix did not include the transport inside the element. In a ring with strong combined function
    bends, the damping partition numbers were off by up to 6%.
  + The exit pole face of a bend was evaluated using the orbit at the entrance.
  + The integration tolerance was applied inversely, so the integration stopped too early. In a CESR lattice with
    wigglers, the energy loss was 17% too large. Calculations with wigglers will be slower.
  + The g integrals used for the spin polarization calculation in Tao applied element offsets twice, rotated the result
    incorrectly in a tilted element, and ignored the `ref_tilt` of a bend.

- 2027-01-01 Fixed: Round-off error in z with Runge-Kutta tracking. The change in z was calculated by subtracting two nearly
  equal times. The resulting error of order 1e-12 in the z row of a transfer matrix calculated by tracking is now about 1e-17.

- 2027-01-01 Fixed: The `1_dim` CSR calculation now ignores the orbit discontinuity of a zero length element like a `gkicker`.
  Before, this was treated as motion of the beam. Also fixed: The orbit discontinuities of several `match`
  elements are added together, a `match` element near the beginning of the lattice is handled correctly, and the orbit at
  a `patch` with `ref_coords = entrance_end` is correct.

- 2026-12-30 Changed: `hdf5_read_beam` now consistently handles a beam file whose reference momentum differs
  from the reference momentum of the lattice element. px, py, and pz are now all normalized using the same
  reference momentum, and the default is to keep the actual particle momentum. The manual was clarified.
  (#2344, #2368)

- 2026-12-30 Changed: The space charge solvers now use the constants in `physical_constants` instead of
  their own rounded values. Kicks change by a relative 3.2e-8. (#2343)

- 2026-12-30 Added: The `1_dim` CSR calculation now works with vertical bends and with any three dimensional centroid
  orbit. Before, the orbit was projected onto the horizontal plane, so a vertical bend had no CSR kick and the
  kick of a tilted bend was too small. No warning was given. Issue #783. For CSR shielding, the chamber plates are
  now parallel to the plane that best fits the orbit in the region where the radiation is emitted. Thus, in a vertical bend,
  `beam_chamber_height` is the horizontal gap. A warning is issued if the orbit is not parallel to the plates.

- 2026-12-30 Fixed: The `1_dim` CSR calculation gave a kick in a straight line. Issue #2365. An integral used
  the approximation 2 * gamma^2 for 1/(1 - beta). The error scales as 1/gamma^4. With a 50 um long bunch at 5 MeV
  in a 2 m radius bend, the error was as large as the CSR kick. In the same bend at 20 MeV, the error was below 1%.

- 2026-12-28 Fixed: `bmad_standard` tracking through a planar or helical model wiggler or undulator with multipoles
  or kicks applied up to twice the octupole kick (#2346). Such an element is tracked in steps of `ds_step`, and the
  kicks at the boundaries between steps were counted twice. Elements without multipoles and kicks are not affected.
  Regression test `pytao/kicks/test_wiggler_steps.py`.

- 2026-12-28 Fixed: `bmad_standard` tracking through a `multipole` element with `K0L` ignored `k0l_status` (#2349).
  With `straight_reference` the particle was tracked as with `bends_reference`, so the dipole kick was missing. Also,
  with `bends_reference` the change of `z` was not put into the time. Regression test `pytao/kicks/test_multipole_k0l.py`.

- 2026-12-28 Fixed: The `tilt` of a `multipole` element was ignored if any of its `KnSL` was nonzero (#2348). This
  affected `bmad_standard` tracking, the floor geometry with `K0L`, and the MAD and Elegant lattice writers.
  Regression test `pytao/kicks/test_multipole_tilt.py`.

- 2026-12-24 Fixed: In translating to MAD-8, MAD-X or Elegant, an element with a finite `hkick` or `vkick` (EG: a
  `quadrupole`) was replaced by two kickers and a unit matrix, so the element's own fields and length were lost.
  The element is now kept between the two kickers. Also the length of collimators is now written for Elegant.
  When translating to MAD without a reference orbit, the fringe maps of a `quadrupole` or `sbend` are now calculated
  using a properly initialized zero orbit. Before, the maps were garbage or the program stopped.

- 2026-12-24 Fixed: Translation of `patch` elements to Elegant (issue #1198). A patch was translated to a
  `malign`, which only adds constants to the particle coordinates and so is not a rotation, plus a `rotate`
  that was used in the beam line but never defined. A patch is now translated to an `ematrix` that is the
  linearization of the patch map about the reference orbit. Reference energy changes are included.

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

- 2026-12-20 Fixed: Three errors in the 1D CSR calculation: the slopes of the splines used to represent the
  bend geometry, the weights of the kicks, and the handling of image charge sources that are ahead of the
  kicked particle. (#2320)

- 2026-12-19 Fixed: Tao `ele::` lists in functions like `sum` no longer double count when both a lord and
  its slaves match (issue #1974). See the 2026-12-21 entry for a correction. (#2319)

- 2026-12-18 Fixed: Short-range and long-range wake kicks changed a particle's `%vec(6)` but left
  `%beta` and `%vec(5)` unchanged. bmad_standard lcavity tracking uses `%beta` to convert to energy
  coordinates, so after a wake kick at the cavity center it shifted the particle's arrival time in
  proportion to its energy kick, with the wrong sign. At low energy this changes the bunch length and,
  after a bunch compressor, the compression. `track1_sr_wake` and `track1_lr_wake` now update `%beta`
  and `%vec(5)`, keeping `%t`, as for the CSR kick. A particle left with zero or negative momentum by a
  wake kick is now marked as `lost_pz$`. Regression test `wake_test` checks the arrival time
  shift in a 7 MeV lcavity against runge_kutta tracking.

- 2026-12-17 Fixed: Several errors in the 1D CSR calculation (issue #2214). (#2215)

- 2026-12-17 Fixed: A particle's `%beta` is now updated after a CSR or space charge kick. Also corrected the
  reference energy used when a bunch is tracked through part of an `lcavity`. (#2314)

- 2026-12-17 Fixed: Elements described by a map (`taylor`, `match`, `custom`, and `hybrid` elements) are no
  longer sliced when saving bunch parameters at comb points. (#2316)

- 2026-12-17 Fixed: Build error with version 2.3 of HDF5 when it is compiled with MPI support. The C
  component is now explicitly requested in the CMake scripts. (#2317)

- 2026-12-10 Fixed: Changing `csr_ds_step` of a multipass_lord did not change the value in the slaves.
  (#2311)

- 2026-12-04 Fixed: Program crashes when translating certain lattices to PALS format. (#2312)

- 2026-12-02 Added: `-n_threads` command line option for Tao for setting the number of OpenMP threads.
  (#2307)

- 2026-12-02 Added: `-python` and `-program` options for the Tao `show` and `pipe` commands. (#2306)

- 2026-11-27 Added: The Bmad version is now printed on the cover page of the manuals. (#2304)

- 2026-11-21 Fixed: Bunch tracking in OpenMP threads lost speed as threads were added. `check_aperture_limit`
  wrote zero to `param%unstable_factor` at every entry and surviving exit while `track1_bunch_hom` and
  `track_bunch_time` passed the shared `branch%param` to all threads, bouncing its cache line across cores.
  `check_aperture_limit` now writes `param%unstable_factor` only when it changes, and the parallel bunch
  loops give each thread a private copy of `branch%param`. Results are unchanged.

- 2026-11-21 Changed: `bmad_standard` tracking through a `quadrupole` now includes the exact kinematic
  terms. Previously the paraxial approximation was used so terms cubic in px and py were missing, which
  matters with large transverse momenta (issue #39). (#2302)

- 2026-11-21 Fixed: Tao `floor_orbit` position at the ends of, and within, an element. (#2301)

- 2026-11-20 Fixed: Wake kicks in an `lcavity` were scaled using the reference momentum at the exit end
  instead of the reference momentum at the point where the kick is applied. (#2297)

- 2026-11-19 Fixed: `scale_multipoles` is no longer a parameter of cavity elements, where scaling by the
  element strength makes no sense. Multipoles of cavities are now never scaled. (#2293)

- 2026-11-19 Fixed: Field of elements with kicks and multipoles. When calculating the lab frame field of a
  tilted element, `em_field_calc` rotated the field of `hkick` and `vkick`, which should not be rotated, and
  did not rotate electric multipoles. The `b1` multipole was dropped by solenoids, zero length quadrupoles,
  and wigglers tracked with `symp_lie_bmad`. Electric multipoles of a cavity are now applied over the
  element length and not over `l_active`. Multipole fields are now included in the field of planar and
  helical model wigglers. (#2284, #2285, #2286, #2287)

- 2026-11-19 Fixed: Element kicks and multipoles are now correctly transferred to PTC (issue #2241). Also
  fixed PTC related crashes. (#2288, #2289)

- 2026-11-19 Fixed: Element ranges in Tao lattice layout and floor plan shapes did not match super_lords, or
  elements in the design and base lattices. (#2295)

- 2026-11-17 Changed: Translation to PALS updated to follow changes in the PALS schema. (#2290)

- 2026-11-13 Fixed: The hard edge multipole fringe kick of a `sextupole` was twice what it should be since
  K2 was used instead of K2/2. (#2270)

- 2026-11-13 Added: `&` and the prefixes `type::`, `alias::`, and `descrip::` can now be used to select
  elements when setting element attributes before `expand_lattice`. (#2281)

- 2026-11-13 Fixed: `linear` tracking through a tilted `lcavity`. (#2283)

- 2026-11-12 Changed: Beam tracking through an element whose only short-range wake is a `z_long` table
  is faster. The particles were sorted in z at every such element but only the pseudo-mode and
  long-range wakes need the ordering. With 100k particles the `z_long` wake is now about three times
  faster. Results are unchanged.

- 2026-11-12 Added: `deta_ds_x` and `deta_ds_y` parameters, the derivatives of the dispersion with respect
  to s. (#2274)

- 2026-11-12 Fixed: `distance_to_aperture` calculation for element slices. (#2273, #2275)

- 2026-11-10 Added: Cairo plotting backend that does not need PLplot. This is selected by setting the
  environment variable `ACC_PLOT_PACKAGE` to `cairo` when Bmad is built. Also, FFTW is now found using
  pkg-config. (#2266, #2269, #2277, #2280)

- 2026-11-09 Added: GTK plot window for use with PLplot. This is selected by setting `ACC_PLOT_DISPLAY_TYPE`
  to `GTK` when Bmad is built. The default is still an X11 window. (#2251, #2278, #2279, #2300)

- 2026-11-09 Changed: Faster calculations: Transfer matrix calculation (40% less time with the CESR
  lattice), multipole kicks (50% less time with the SuperKEKB lattice), and Tao startup and plotting.
  (#2258, #2262, #2263)

- 2026-11-09 Fixed: Spin rotation from the longitudinal electric field kicks in an `lcavity`. The field used
  was too large by a factor of two. (#2265)

- 2026-11-07 Fixed: Tao `change` command: switches can now come before the parameter being changed and
  percent changes are done in double precision. Also fixed a crash with the `show control` command and the
  `-universe` option of `show emittance`. The shape offset was added to the `pipe` commands `shape_list` and
  `shape_set`. (#2257, #2259, #2260)

- 2026-11-06 Fixed: Flags in the output of the Tao `pipe data` and `pipe var` commands that show which
  parameters can be set. Also, a `set data` command that fails no longer modifies the datum. (#2255)

- 2026-11-06 Fixed: Floor coordinate calculation with `rf_bend` elements, and writing of the length of a
  bend to a lattice file when `fiducial_pt` is `exit_end`. (#2254)

- 2026-11-05 Changed: Lattice bookkeeping is about two times faster. Also fixed an uninitialized PTC work
  array. (#2237)

- 2026-11-05 Added: Tao `show attribute` command which shows element attribute values, with the option of
  using Bmad lattice file format. (#2250)

- 2026-11-05 Added: Particle velocity, spin, photon field and phase, and time relative to the reference time
  can now be output with the Tao `pipe bunch1` command. (#2247)

- 2026-11-04 Fixed: A crab_cavity with a magnetic multipole gave NaN with runge_kutta tracking and hung
  time_runge_kutta tracking, since the field was divided by `l_active`, which a crab_cavity does not
  have. With the default `scale_multipoles = T` the multipoles also triggered a fatal "CONFUSION!" error.

- 2026-11-04 Added: Regression test `pytao/kicks/test_small_kicks.py` which checks the first order kick
  from every kick and multipole attribute of every element type against the formulas in the manual, for
  every tracking method. Known discrepancies are recorded in the test as expected failures.

- 2026-11-03 Fixed: `hkick` and `vkick` were applied twice by bmad_standard tracking through wiggler
  (planar and helical models), rfcavity, lcavity and crab_cavity elements, and not at all by
  runge_kutta tracking through planar and helical model wigglers. Also fixed: runge_kutta applied only
  the fraction l_active/l of the kick in rfcavity and lcavity elements, bmad_standard applied half
  the kick in a zero length quadrupole, and pipe elements ignored their kicks and multipoles.

- 2026-10-31 Fixed: Translation to PALS of the RF frequency, and of overlay controlled parameters. (#2233,
  #2236)

- 2026-10-25 Fixed: The classical radius used in the intra-beam scattering calculation is now scaled by the
  square of the charge for ions. (#2231)

- 2026-10-24 Fixed: Sign of the skew multipole component (`ksl`) in MAD-X translation. (#2229)

- 2026-10-23 Added: Tao datums `eta_nonloc` and `etap_nonloc`, the dispersion with respect to pz at the
  start of the lattice, and the derivative of the local pz with respect to the starting pz
  (`dpz_ele_dpz_start`). (#2204)

- 2026-10-22 Fixed: Smoothing kernel, and the halving of the kick of a particle's own bin, with the `z_long`
  short-range wake. (#2225, #2227)

- 2026-10-22 Fixed: Tracking through an `lcavity` that is turned off. (#2223)

- 2026-10-21 Fixed: Offset calculation in SAD to Bmad translation of patch elements. The formulas used are
  now again those from 2017. (#2221)

- 2026-10-20 Added: The long_term_tracking program now accepts `ltt%ele_write_at` without extraction
  tracking. In `BEAM` mode with `BMAD` tracking, beam files are written at matching ring elements on
  the same turns that end-of-turn beam files are written. This works with and without MPI.

- 2026-10-20 Fixed: With MPI, long_term_tracking skipped end-of-turn beam files on turns that were not
  also averages or particle output turns.

- 2026-10-20 Added: Command completion in Tao using the tab key, and the `pipe complete` command which gives
  the possible completions of a command. (#2188, #2218, #2220)

- 2026-10-17 Changed: HDF5 beam files now include the openPMD `particlePatches` group and particle `id`
  array. (#2205)

- 2026-10-16 Added: `fel_method` switch for `wiggler` and `undulator` elements with settings `off`,
  `averaged`, and `unaveraged`. This is for use by external free electron laser codes. Bmad itself does not
  use this parameter. (#2206, #2213)

- 2026-10-16 Fixed: Real numbers with three digit exponents were written without the "E", and string
  overflows when writing numbers. (#2208, #2209, #2210, #2212)

- 2026-10-08 Fixed: `lcavity` transfer matrix, tracking through a longitudinally reversed `lcavity`, and the
  transfer matrices of drifts and solenoids when tracking backwards. (#2203)

- 2026-10-08 Changed: The Hwang bend fringe map is now symplectic. Also corrected the second order terms.
  (#2198)

- 2026-10-08 Added: Tao `pipe ele:shape` command which returns the lattice layout or floor plan shapes of an
  element. (#2200)

- 2026-10-08 Fixed: SciBmad translation with duplicate element names, and with overlays and groups. (#2201,
  #2202)

- 2026-10-06 Fixed: CSR tracking through an element with a varying reference energy (`lcavity`). The weights
  for interpolating the reference energy were swapped. (#2199)

- 2026-09-30 Fixed: `fft_3d` space charge tracking with time as the independent variable in a lattice with a
  closed geometry. (#2195)

- 2026-09-28 Fixed: Search for the wall section of a `wall3d` at a given s-position. (#2191, #2192)

- 2026-09-28 Fixed: Dynamic aperture calculations with OpenMP could hang since the random number generator
  was initialized by several threads at once. The generator is now initialized at the end of `bmad_parser`.
  (#2193)

- 2026-09-17 Fixed: Tao `sigma.pz` datum with an open lattice now uses the beam sigma matrix. (#2189)

- 2026-09-13 Added: `bunched` option in the intra-beam scattering code and the `ibs_ring` program for
  calculating with an unbunched (coasting) beam. (#2136)

- 2026-09-04 Fixed: Memory leaks with radiation maps, expression trees, and generalized gradient field maps.
  (#2176)

- 2026-09-03 Fixed: Tao crash when a curve is an expression containing `ele::`. (#2179)

- 2026-08-26 Fixed: Multipole cache bookkeeping in `multipole_ele_to_ab` when the `original` argument is
  True. (#2172)

- 2026-08-24 Fixed: If the centroid particle needed for the CSR calculation is lost, an error message is now
  printed and the bunch is marked as lost. (#2168)

- 2026-08-24 Fixed: `save_a_bunch_step` counted the element starting position twice, which could crash the
  program. (#2171)

- 2026-08-23 Fixed: Message printing with `out_io` is now thread safe. (#2167)

- 2026-08-21 Fixed: The field was zero in a slice of an element that was itself a slice. (#2160)

- 2026-08-19 Added: The Tao `pipe ele:wake` command accepts two new `{who}` values, `sr_z_long` and
  `sr_z_long_table`, which return the parameters and the tabulated (z, W(z)) points of the
  short-range longitudinal z-dependent wake. Previously only the pseudo-mode representation of the
  short-range wake was accessible through the pipe interface.

- 2026-08-19 Fixed: Apertures with `aperture_at` set to `continuous` or `wall_transition` are now respected
  in regions where elements are superimposed (issue #2101). (#2157)

- 2026-08-19 Changed: If beam tracking fails in Tao, the beam at the element where the failure occurred is
  now saved. (#2156)

- 2026-08-19 Changed: The Tao `show var -bmad` command now prints all of the element parameters that a
  variable controls. (#2155, #2166)

- 2026-08-16 Added: Translation of `wiggler` and `undulator` elements to Elegant `CWIGGLER` elements.
  (#2150)

- 2026-08-16 Added: SciBmad translation of kicks, `group` elements, and wigglers (using a four-potential).
  Kick translation also added for PALS. (#2142, #2143, #2147, #2148, #2149)

- 2026-08-14 Fixed: Linking with version 2.0 of the Conda compilers. (#2145)

- 2026-08-13 Fixed: With Runge-Kutta tracking, the wall intersection point of a particle that hit an
  aperture during the first integration step was not computed and the particle was left at the end
  point of the step. With CSR/space charge tracking, where an element is tracked as a set of slices
  and each slice restarts the integration, this produced nonphysical spikes in the distribution of
  wall hits spaced by `ds_track_step`.

- 2026-08-13 Added: Lux script `det_pix.py` for interactively plotting detector pixel data, and a program
  for combining Lux output files. (#2144)

- 2026-08-11 Fixed: Reference energy calculation for an lcavity whose field overlaps other elements.
  In the overlap regions the super_slave is an em_field element and such a slave was given the full
  energy gain of the lcavity lord instead of its share. This resulted in a wrong reference energy
  and in "Stale bookkeeping status flags detected" errors.

- 2026-08-11 Changed: The exact bend fringe (hard edge) calculation is now done in Bmad coordinates. This is
  1.4 to 1.55 times faster. (#2106)

- 2026-08-11 Changed: The initialization string passed to Tao through the C interface can now be up to
  10,000 characters. (#2140)

- 2026-08-10 Fixed: Radiation integrals no longer depend upon how a magnet is sliced. Two bugs in
  the integration were fixed: The non-cached calculation evaluated the integrands 1 mm inside the
  element at the downstream end, and the cached calculation used a set of cache points that did not
  line up with the points where the integrands are evaluated so that the interpolation between cache
  points introduced an error that varied with the slicing.

- 2026-08-06 Fixed: `s_calc` bookkeeping. If the length of a lattice changes, the RF frequency of cavities
  whose frequency is set by `harmon` is now updated. (#2121, #2128, #2132)

- 2026-08-04 Fixed: Unary minus and other problems in the expression tree code. (#2127)

- 2026-08-03 Fixed: Tao `.init` files are now formatted so that they can be read when using version 16 of
  libgfortran. (#2117)

- 2026-08-01 Changed: PTC/FPP library updated. (#2120)

- 2026-07-30 Fixed: A long-range wake mode with Q = 0 is now only an error if the mode frequency is nonzero.
  (#2116)

- 2026-07-29 Added: Second order Twiss parameters in the PALS translation. (#2115)

- 2026-07-26 Added: Translation of a Bmad lattice to PALS (Particle Accelerator Lattice Standard) YAML
  format. First version 2026-03-03. Tao can write this format with `write pals`. The files with the lattice
  translation routines were renamed `write_lattice_<type>_format`. (#1951, #2053, #2114)

- 2026-07-24 Fixed: The Tao `pipe bunch_comb` command, which now also gives the `deta_ds` and chromatic
  Twiss parameters. (#2112)

- 2026-07-17 Fixed: Character string overflows when writing SciBmad and HDF5 files. Fixed through
  2026-07-25. (#2109, #2113)

- 2026-07-16 Fixed: Sign of terms in the transfer matrix of the hard edge fringe of an `sbend`. Only the
  matrix was affected and not the particle tracking. (#2105)

- 2026-07-13 Changed: Faster attribute bookkeeping. (#2093)

- 2026-07-11 Fixed: Aperture checking of elements that have super_lords. The end at which a particle is at
  is now determined with respect to the lord element. (#2103)

- 2026-07-11 Fixed: The `%loc` component of the elements returned by `lat_ele_locator` was not always set
  correctly. (#2104)

- 2026-07-10 Changed: `tao_version` replaced by `bmad_version` (in `bmad_version_mod`) since the version is
  not Tao specific. The version is now automatically set by the GitHub release workflow. (#2099, #2100)

- 2026-07-09 Fixed: Crash in PTC ("DA VECTOR" error with number -9) due to an unallocated map being
  deallocated in the radiation tracking code. (#2096)

- 2026-07-09 Changed: Sorting particles by z for the wake calculation scaled as the square of the number of
  particles. The new sort is about 12 times faster with one million particles. (#2089)

- 2026-07-08 Added: Curved coordinate generalized gradients field maps for bends. The `gen_grad_map` field
  map is replaced by `gen_gradients`, which has a reference curvature `g_ref` and also gives the vector
  potential. The script `gen_grad_map_to_gen_gradients.py` in `util_programs/gen_gradients` converts old
  files. PTC tracking through these maps was added on 2026-07-09. (#2087, #2094)

- 2026-07-07 Fixed: Beam tracking was slow when there was a short-range wake in the lattice even if
  `bmad_com%sr_wakes_on` was False. (#2088)

- 2026-07-07 Fixed: The Tao `pipe` command now checks whether the particle has been lost before returning
  orbit or Twiss values. (#2092)

- 2026-07-07 Fixed: Tao `set beam_init n@distribution_type(m)` command, which failed when there was a
  universe prefix. (#2091)

- 2026-07-03 Changed: If a large `dbeta_dpz` at the start of an open geometry branch would give a negative
  beta when calculating chromaticities, a warning is now printed and the calculation is not done. (#2083)

- 2026-07-03 Fixed: Uninitialized variable in PTC pancake tracking that caused intermittent errors, seen on
  macOS. (#2082)

- 2026-07-03 Fixed: Lattice parsing time printed by the parser. (#2080)

- 2026-07-02 Fixed: Binning in the `z_long` short-range wake calculation when the wake is proportional to
  the vertical offset of the leading particle (`y_leading`). (#2078)

- 2026-07-02 Fixed: The Ziggurat Gaussian random number generator attached the tail of the distribution to
  the wrong layer. There were about 13.7 times too many samples beyond 3.44 sigma, and the variance was 10%
  too large. Ziggurat had been the default since 2026-03-12, so radiation excitation and other results
  calculated with versions between these dates are affected. (#2075)

- 2026-07-02 Fixed: The reference orbit used to set up the radiation map of an element is now calculated
  with radiation damping and fluctuations turned off. Also, if the setup fails for an element, the tracked
  beam is no longer discarded. (#2063, #2076)

- 2026-06-25 Changed: Increased the PTC differential algebra parameter `c_lda_used` from 1500 to 3000.
  (#2072)

- 2026-06-24 Added: OpenMP parallelization of the CSR and slice space charge calculations. With 10 threads
  the speedup is 1.4 for CSR and 3.3 for space charge. (#1990)

- 2026-06-24 Fixed: Particle tracking through a `mask` element. Coherent photon tracking through a
  `diffraction_plate` is disabled for now. (#2067, #2071)

- 2026-06-24 Fixed: Writing of Taylor maps. The number to string conversion could overflow. (#2069)

- 2026-06-23 Fixed: Tao `set element` command for the `alias`, `type`, and `descrip` parameters. (#2066)

- 2026-06-17 Fixed: `ele_compute_ref_energy_and_time` could return without restoring the radiation damping
  and fluctuation settings. (#2059)

- 2026-06-16 Changed: A `custom` element is now treated as a drift in PTC. (#2058)

- 2026-06-10 Fixed: `pointer_to_next_ele` now handles girders and multipass lords. The new argument
  `ix_multipass` selects the pass. (#2052)

- 2026-06-06 Fixed: `z_long` wakes: The kick of a particle's own bin is now multiplied by one half since, on
  average, half the particles in the bin are ahead (issue #1618). (#2046)

- 2026-06-06 Fixed: `read_beam_ascii` left the beam file open if there was a read error. (#2045)

- 2026-06-06 Added: Any color can now be used in plots. Colors can be specified using the CSS4 color names,
  hex strings, or RGB values. The number of named colors is now 155. (#2043)

- 2026-05-13 Fixed: Array bounds error in the Tao `pipe inum ix_branch` command. (#2041)

- 2026-05-04 Fixed: Particle charge used for generalized gradient maps in PTC. (#2034)

- 2026-05-02 Added: `-version` command line option for Tao. (#2032)

- 2026-04-20 Changed: Restrictions on superimposing other elements on an `lcavity` were removed. (#2028)

- 2026-04-15 Changed: Tao's `startup_file` initialization parameter can now be a list of files, which are
  called in order. (#2022)

- 2026-04-15 Fixed: Reference energy bookkeeping for super_lord elements such as a solenoid that is
  overlapped by an `lcavity`. (#2021)

- 2026-04-12 Added: `delta_E_ref` attribute for the `e_gun` element which sets the change in reference
  energy through the element. (#2014, #2015)

- 2026-04-04 Added: `undefined_vars_evaluate_to_zero` lattice file statement. With this, variables that have
  not been defined evaluate to zero instead of generating an error. (#2012)

- 2026-04-01 Changed: Tao now sets `global%lattice_calc_on` to True when the optimizer is run. (#2006)

- 2026-03-31 Fixed: Parsing of `segmented` surface parameters. (#2004)

- 2026-03-29 Fixed: Field calculation when the fields of elements overlap (`field_overlaps`). The list of
  elements already included in the calculation was not updated correctly. (#2003)

- 2026-03-27 Changed: Elements that use the same HDF5 `grid_field` file now share the same memory. Also
  fixed reading of an HDF5 field file. (#1993, #2001)

- 2026-03-24 Fixed: The transverse offset is now applied in Tao plots of `b0_field`, `e0_field`, and field
  divergence and curl. (#1992)

- 2026-03-20 Changed: The FFT 3D space charge calculation now caches the Green function between steps. This
  is about 5 times faster with 10K particles and 2.7 times faster with 100K particles. For this, the mesh is
  only resized when needed as set by the new `space_charge_com` parameters `mesh_growth_factor` and
  `mesh_shrink_factor`. (#1977)

- 2026-03-20 Changed: The `em_taylor` structures and routines used with generalized gradient maps are
  renamed `gg_taylor`. (#1987)

- 2026-03-17 Fixed: Output format of the Tao `pipe ele:wake` command. An integer parameter was written as a
  real number. (#1984)

- 2026-03-16 Added: The parser now sets the environment variable `LATTICE_ROOT_DIR` to the directory that
  contains the top-level lattice file. This can be used in the names of called files. (#1982)

- 2026-03-14 Added: `setenv` lattice file statement for setting an environment variable from within a
  lattice file. (#1975)

- 2026-03-14 Changed: The longitudinal space charge calculation is faster since it is now vectorized.
  (#1973)

- 2026-03-12 Changed: Faster Gaussian random number generation. A Ziggurat converter was added and is now
  the default. See the 2026-07-02 entry for a problem with this. (#1964, #1970)

- 2026-03-11 Changed: The Bmad libraries no longer need an executable stack. This was needed for passing
  internal procedures as arguments, is not allowed on some systems, and was slow on some platforms (issue
  #1960). Finished 2026-07-04. (#1966, #2084)

- 2026-03-11 Fixed: The angle theta of a Tao `floor_orbit` calculation could be off by multiples of 2 pi.
  (#1965)

- 2026-03-10 Fixed: Tao execution of a string with multiple commands. (#1962)

- 2026-03-09 Changed: Failure to autoscale a cavity no longer stops Tao. (#1957)

- 2026-03-05 Fixed: Writing of a `wall3d` to a lattice file. (#1956)

- 2026-03-02 Fixed: `set_ele_attribute` setting of parameters whose value is a species name, such as
  `ref_species`. (#1950)

- 2026-02-28 Fixed: Space charge argument passed between processes in the MPI version of long_term_tracking.
  (#1949)

- 2026-02-26 Fixed: Tao no longer crashes if there is a malformed data initialization. (#1946)

- 2026-02-24 Fixed: Better error handling when an element's reference energy cannot be calculated. (#1939)

- 2026-02-24 Changed: HDF5 detection in the CMake scripts improved. (#1940, #1953, #2013)

- 2026-02-23 Fixed: Intermittent particle loss when tracking with radiation on due to a typo in setting up
  the half element used in the calculation. (#1935)

- 2026-02-13 Fixed: `tao_c_init_tao` now completely reinitializes all Tao parameters. (#1929)

- 2026-02-02 Changed: The default active length `l_active` of a cavity is now about equal to the element
  length. This corresponds to `n_cell = -1`, which is now the default. (#1915)

- 2026-01-31 Fixed: Tracking through a zero length `lcavity`. Finished 2026-02-12. (#1909, #1918, #1921,
  #1925)

- 2026-01-31 Fixed: Tao `set universe` command when setting one universe equal to another. All parameters
  are now transferred. (#1910)

- 2026-01-30 Added: `parameter[parser_make_xfer_mats]`. If set to False, the parser does not calculate
  transfer matrices, which speeds up the parsing of large lattices. (#1906)

- 2026-01-30 Fixed: `modulo`, `atan2`, and random number functions in expressions, and evaluation of the Tao
  expression tree with invalid values. (#1905, #1907)

- 2026-01-27 Fixed: Spin tracking in `lcavity` elements and in bend fringes, and the ponderomotive kick at
  the ends of `lcavity` steps. (#1894, #1896)

- 2026-01-27 Fixed: Tao `show taylor_map` command. (#1898)

- 2026-01-22 Changed: Runge-Kutta tracking is faster on macOS since it no longer passes an internal
  procedure as an argument. (#1891)

- 2026-01-20 Changed: `mark_patch_regions` is faster. (#1886)

- 2026-01-19 Fixed: Chromaticity calculated with PTC when the RF is on. (#1883, #1884)

- 2026-01-16 Added: `em_field_calc` can now calculate the field of finite length `multipole` and
  `ab_multipole` elements. (#1881)

- 2026-01-08 Added: `tao_hook_universe_calc_post_process` hook routine which is called after the
  calculations for a universe are done. (#1874, #1876)

- 2026-01-07 Fixed: A Tao datum with a very short `data_type` string could cause an out-of-bounds error.
  (#1873)

- 2026-01-07 Changed: Routine `set_emit_from_beam_init` replaced by `beam_init_setup`. (#1867)

- 2026-01-06 Changed: The high energy space charge calculation is now with respect to the closed orbit, and
  long_term_tracking calculates the needed beam parameters from `beam_init`. The new parameter
  `bmad_com%high_energy_space_charge_linear` selects a linear kick. Developed through 2026-02-28. (#1865,
  #1872, #1875, #1879, #1945, #1948)

- 2026-01-05 Fixed: Edge case in the `dpc_given_de` routine, which calculates the change in momentum given a
  change in energy, that could cause a divide by zero. (#1863)

- 2026-01-02 Fixed: Tao can now parse constructs such as `ele::q1-1[l]`, where the element name has an
  offset. (#1861)

- 2026-01-02 Fixed: Superimposing an element with `wrap_superimpose = F` after another element has been
  wrapped around the ends of the lattice now gives an error. (#1857)

- 2025-12-25 Fixed: Tao expression parsing of things like `a*b|design` and `3*[1,2]`, where `*` could be
  confused with a wild card. (#1854)

- 2025-12-23 Fixed: `lcavity` reference time calculation when another element is superimposed on the cavity.
  (#1851)

- 2025-12-17 Deprecated: `bmad_com%auto_bookkeeper` is no longer used. Intelligent bookkeeping is now always
  done so programs must call `set_flags_for_changed_attribute` after changing an element attribute. (#1848)

- 2025-12-15 Fixed: Tao `floor_plan` plot when there is an active `fixer` element. (#1845)

- 2025-12-14 Fixed: The high energy space charge kick is now calculated relative to the closed orbit z.
  Previously the bunch center was assumed to be at z = 0. (#1842)

- 2025-12-14 Fixed: The Tao `show value` command did not always report an error correctly. (#1843)

- 2025-12-10 Fixed: The Tao `show curve` command stopped the program if a curve had no symbol points.
  (#1833)

- 2025-12-09 Fixed: Superposition with `wrap_superimpose = F` when the beginning of the lattice branch is
  not at s = 0. Superimposing an element that is longer than the branch is now an error. (#1832)

- 2025-12-05 Changed: PTC/FPP library updated to the latest version from Etienne Forest. Earlier updates in
  2025 were on 03-11, 03-18 (spin fix), 06-11, 06-15 and 07-13. (#1429, #1430, #1575, #1582, #1612, #1815)

- 2025-11-29 Fixed: Tao did not always calculate the radiation integrals when a datum needed them. (#1811)

- 2025-11-22 Fixed: Bookkeeping when `n_cell` of an `lcavity` is changed. (#1807)

- 2025-11-13 Changed: The Tao `show track` command outputs with more precision. (#1800)

- 2025-11-07 Fixed: Tao evaluation of the `ran()` and `ran_gauss()` functions, which now give an independent
  random number for each element of an array expression. Also corrected the caching of Taylor maps. (#1795,
  #1799)

- 2025-11-04 Fixed: Redefining a nonexistent element parameter in a lattice file now gives a proper error
  message. (#1792)

- 2025-11-01 Fixed: Radiation integrals calculation for `sad_mult` elements. (#1790)

- 2025-10-31 Added: The bend fringe parameters `fb1` and `fb2` of a SAD `mult` element are now translated to
  Bmad. (#1787)

- 2025-10-31 Added: The short-range wake parameter `sr_wake%z_max` can now be varied like other element
  parameters. (#1788)

- 2025-10-31 Fixed: Scaling of Tao floor plan plots. Further corrected 2025-11-22. (#1789, #1808)

- 2025-10-29 Changed: Better autoscaling of the phase and amplitude of a cavity when the phase is near
  maximum acceleration or maximum deceleration. (#1764, #1783)

- 2025-10-28 Fixed: Reference energy calculation for `em_field` elements with a varying reference energy,
  which occur when something overlaps an `lcavity`. (#1781)

- 2025-10-26 Fixed: Superposition bookkeeping. (#1780)

- 2025-10-25 Fixed: Tao setting of string attributes of an element (for example, `alias`) no longer converts
  the string to upper case. (#1778, #1779)

- 2025-10-25 Fixed: Tao `pipe data_set_design_value` command, which sets the design and base values of newly
  created datums. (#1777)

- 2025-10-22 Fixed: Shift in particle z when part of a solenoid overlaps an `lcavity` and part is outside.
  The outside part used the wrong reference velocity. (#1771)

- 2025-10-16 Added: `t.sigma` output in the Tao `pipe bunch_comb` command. (#1766)

- 2025-10-13 Added: Second order dispersion to the output of the Tao `pipe` Twiss commands. (#1761)

- 2025-10-08 Fixed: Reading in the `reflectivity_table` of a `crystal`. Also, the Miller indices in
  `crystal_type` can now be separated by commas. (#1758, #1765)

- 2025-10-08 Fixed: A zero length bend with `exact_multipoles` turned on caused a divide by zero. (#1759)

- 2025-10-07 Added: The type, alias, and description of a super_lord are now shown with the information on
  its slaves. (#1756)

- 2025-10-07 Changed: Radiation effects are no longer calculated for elements where the reference momentum
  (times c) is less than twice the particle rest mass energy. (#1753)

- 2025-10-02 Fixed: Translation of a Bmad lattice to MAD8. (#1748)

- 2025-10-01 Fixed: Unwanted messages printed by Tao when evaluating expressions with datums. (#1747)

- 2025-09-29 Added: Translation of a Bmad lattice to SciBmad. This replaces the earlier Julia translation
  and the program `bmad_to_scibmad` replaces `bmad_to_julia`. In Tao, use the `write scibmad` command. The
  translation was extended through 2026 to handle multipass, superposition, overlays, groups, kicks, RF
  elements, and wigglers. (#1740, #1752, #1813, #1830, #1846, #1860, #1893, #1895, #1911, #1912, #1914,
  #1922, #1937, #1951, #2061)

- 2025-09-28 Fixed: `bmad_standard` tracking of a `standing_wave` `lcavity` now uses the active length
  `l_active` instead of the element length. (#1739)

- 2025-09-25 Fixed: Several problems with the new expression evaluator. (#1729, #1736)

- 2025-09-22 Fixed: Memory leak in `chrom_calc`. (#1730)

- 2025-09-21 Added: Tao `pipe slave_control` and `pipe lord_control` commands for getting information on
  what an element controls and what it is controlled by. (#1728)

- 2025-09-20 Fixed: Alignment bookkeeping of elements supported by a `girder`. A slave whose total
  misalignment was zero but whose own offsets were not was skipped. (#1727)

- 2025-09-08 Changed: Tao `global%init_lat_sigma_from_beam` replaced by
  `global%lat_sigma_calc_uses_emit_from`, which sets where the emittances used in calculating the beam sigma
  matrix come from. The default is `lat_or_beam_init`. (#1716, #1719)

- 2025-09-07 Fixed: CMake `exec_program` calls, which are not supported by newer versions of CMake, were
  replaced. (#1715)

- 2025-08-31 Changed: A warning is now printed if a cavity is not autoscaled because its voltage is below 10
  eV. (#1709)

- 2025-08-29 Changed: Tao now evaluates expressions using an expression tree instead of a stack. The old
  evaluator can be used by setting `global%expression_tree_on` to False. (#1621, #1671, #1680, #1708)

- 2025-08-23 Added: The Tao `pipe beam_init` command now outputs all of the `beam_init` parameters. (#1702)

- 2025-08-19 Fixed: Tao evaluation of chromatic datums when there is a reference element. (#1699)

- 2025-08-19 Fixed: Tao plotting of `floor_orbit`. (#1700)

- 2025-08-11 Changed: `transfer_map_calc` now computes the spin map along with the orbital map. The spin map
  is only computed if `bmad_com%spin_tracking_on` is True. (#1683)

- 2025-08-10 Fixed: `phi0_multipass` is now ignored with absolute time tracking. (#1681)

- 2025-08-04 Fixed: `slice_lattice` now sets the chromatic parameters of the sliced lattice. (#1669)

- 2025-08-02 Changed: In `symp_lie_bmad` tracking, the spin rotation is now symmetric within a step, and
  multipole kicks are applied at every step instead of only at the element ends. Also fixed 2025-08-11:
  `field_scale` of a `cartesian_map` was not handled correctly. (#1657, #1674)

- 2025-07-31 Added: `fixer` lattice element, which sets the orbit, spin, Twiss, dispersion, and coupling
  parameters at any point in a branch with an open geometry. The parameters are propagated both forward and
  backward from the active fixer. The parameters are set with the `*_stored` attributes and the fixer that
  is used is the one with `is_on` True. Added the Tao `fixer` command (`fixer activate`, `fixer save`, and
  `fixer write`) to go with this. Developed through 2026-04. (#1650, #1662, #1682, #1686, #1706, #1712,
  #1734, #1743, #1770, #1801, #1802, #1804, #1818, #1877, #1902, #1928, #1971, #2011, #2040)

- 2025-07-25 Fixed: `wake_plot` program corrections, and the logic of when `chrom_calc` is done. (#1638,
  #1639)

- 2025-07-22 Removed: Pause statements in the PTC library, which could hang a program. Also, Tao
  `global%lattice_calc_on` now also controls the calculations done for plotting. (#1635)

- 2025-07-22 Fixed: `em_field_calc` for super_slaves and for elements whose lords have independent
  misalignments. (#1615, #1632)

- 2025-07-15 Changed: When translating a lattice with `lcavity` elements to MAD-X, the magnet strengths
  after a cavity are now rescaled to the reference momentum that MAD-X uses. (#1617)

- 2025-06-25 Changed: New parameter `bmad_com%normalize_twiss` which sets if the transfer matrix is
  normalized when computing the Twiss parameters about an off-energy orbit. The default is False. (#1595)

- 2025-06-25 Fixed: Logic for deciding if the transfer matrix of a super_lord element needs to be
  recalculated. (#1597)

- 2025-06-19 Fixed: Tao plotting when the lattice has an `e_gun`. (#1590)

- 2025-06-15 Fixed: Tao `show value` command when the expression involves the normal form calculation.
  (#1583)

- 2025-06-14 Changed: The spin and orbit in `particle_start` are now always applied to a beam if
  `beam_init%use_particle_start` is True. (#1579)

- 2025-06-12 Added: `bmad_com%spin_n0_direction_user_set`. If True, the direction of the closed orbit spin
  axis n0 in a closed geometry branch is set by the User. (#1578)

- 2025-06-07 Fixed: `chrom_calc` with an open geometry when the starting pz is near -1, that is, when the
  starting momentum is near zero. (#1572)

- 2025-06-07 Fixed: Tao `pipe ele:multipoles` command for super_slaves. (#1570)

- 2025-06-05 Fixed: `write_bmad_lattice_file` could modify the slave elements of a lord while writing.
  (#1563)

- 2025-06-04 Added: Element information output now shows the multipoles of the lords of a slave element.
  (#1562)

- 2025-06-02 Fixed: Parsing of universe and branch in the Tao `show beam 1@0>>1` command. (#1554)

- 2025-05-31 Changed: The Tao `show matrix` command no longer needlessly calls PTC. (#1551)

- 2025-05-29 Changed: New `bmad_standard` `lcavity` tracking using a kick-drift-kick model. The number of
  kicks is set by the new `n_rf_steps` attribute (default 10, 0 gives the old model). The new model handles
  an overlapping solenoid field (new `ks` and `bs_field` attributes), RF fringe fields, multipoles, spin,
  backwards tracking, multipass, and slicing. Developed through 2025-09-30. (#1544, #1569, #1574, #1577,
  #1584, #1594, #1614, #1630, #1649, #1653, #1721, #1744)

- 2025-05-27 Changed: HDF5 build configuration. (#1538, #1566)

- 2025-05-23 Added: A `#` character in the `data_type` of a Tao datum is replaced by the name of the
  evaluation element. (#1534)

- 2025-05-23 Fixed: Setting `particle_start%t` in Tao. (#1536)

- 2025-05-21 Changed: Fundamental physical constants updated to the 2022 CODATA values. (#1516)

- 2025-05-21 Added: `-noclean` option to the Tao `show taylor` command, which prevents small terms from
  being removed from the displayed map. (#1515)

- 2025-05-20 Fixed: Bookkeeping of changed element attributes with multipoles. (#1514)

- 2025-05-18 Fixed: Ramper bookkeeping when a lattice array is resized. (#1510)

- 2025-05-18 Fixed: Transformation of field derivatives and potentials between the element and lab frames,
  which affected Tao field plotting. (#1508)

- 2025-05-17 Changed: The Tao `-no_rad_int` option is now respected at initialization. (#1506)

- 2025-05-16 Fixed: `crab_cavity` phase calculation, and tracking with absolute time tracking. (#1504,
  #1541)

- 2025-05-16 Fixed: String array overflow in the Tao `show field` command. (#1501)

- 2025-05-15 Changed: The particle time `%t` is now stored in quad precision. This avoids round-off error in
  the RF phase when tracking for many turns. Because of this, the RF clock is no longer needed and
  `ltt%use_rf_clock` is no longer used. (#1495, #1518)

- 2025-05-15 Added: Tao `write plot_commands` command which writes a file of the commands needed to recreate
  the current plots. (#1498)

- 2025-05-15 Fixed: The parser now checks for integer overflow. Also fixed an array bounds problem in
  `chrom_calc`. (#1499, #1500)

- 2025-05-04 Added: `pc_strong` and `E_tot_strong` parameters for setting the energy of the strong beam in a
  `beambeam` element, and a better calculation of the collision point and time (`crossing_time`). (#1488,
  #1493)

- 2025-05-01 Added: `tao_hook_data_sanity_check` hook routine for checking custom data. (#1482)

- 2025-04-30 Changed: A finite `K0L` component in a `multipole` element is no longer allowed, since what
  this means for the reference orbit is ambiguous. On 2026-01-21 the `K0L_status` switch was added with
  settings `not_allowed` (default), `bends_reference` (as in MAD), and `straight_reference`. The MAD to Bmad
  translation scripts were updated for this. (#1481, #1890, #1916)

- 2025-04-28 Added: `-scibmad` option to the Tao `show taylor` command, which outputs the map in the form
  used by SciBmad. (#1480)

- 2025-04-24 Added: Tao `pipe lat_header` command. (#1478)

- 2025-04-21 Added: `magnus` spin tracking method, which uses a Magnus expansion of the spin precession.
  Extended to second order. (#1472, #1473, #1511, #1519)

- 2025-04-21 Fixed: Tao's logic for deciding whether a chromaticity calculation is needed. (#1469)

- 2025-04-20 Changed: `touschek_background` now ignores comments in input files. (#1466)

- 2025-04-19 Fixed: Aperture checking for element slices. Slices now use the apertures of their lord.
  (#1465)

- 2025-04-18 Fixed: Parsing of the Tao `show track` command. (#1464)

- 2025-04-16 Fixed: Tao evaluation of `chrom.a` and `chrom.b` with an open lattice. (#1458)

- 2025-04-11 Changed: `num_steps` can now be set for a multipass_slave independent of the multipass_lord.
  (#1456)

- 2025-04-07 Fixed: Reading an HDF5 beam file that does not have the `unitSI` attribute now uses a default
  value. (#1452)

- 2025-04-07 Added: Documentation on building Bmad with Conda. (#1451)

- 2025-04-05 Fixed: Infinite loop in Tao when the chromaticity calculation failed. (#1450)

- 2025-04-03 Added: Derivatives of the Twiss parameters and dispersion with respect to pz: `dbeta_dpz_a`,
  `dbeta_dpz_b`, `dalpha_dpz_a`, `dalpha_dpz_b`, `deta_dpz_x`, `deta_dpz_y`, `detap_dpz_x`, and
  `detap_dpz_y`. The values at the start of a branch can be set with the `beginning` statement. (#1446,
  #1512, #1559)

- 2025-04-02 Changed: Better bookkeeping in Tao of when the radiation integrals need to be calculated. The
  6D radiation calculation now also computes the radiation integrals of a branch with an open geometry.
  (#1445)

- 2025-03-22 Fixed: Tao plotting of the betatron phase when there is a reference element, where the phase
  could be off by multiples of 2 pi. (#1437)

- 2025-03-21 Changed: Particles in an HDF5 beam file are now stored in a `particlesPath` subdirectory as per
  the openPMD standard. (#971)

- 2025-03-20 Changed: To simplify module dependencies, the `coord_mod` and `equal_mod` modules were
  eliminated and other modules were unpacked into separate files. (#1435, #1439, #1468)

- 2025-03-19 Fixed: The `antiparticle` function now works with atomic particles, including those with a
  given charge and number of nucleons (EG: `#3He++`). (#1434)

- 2025-03-11 Added: `delta_ref_time_user_set` parameter for `wiggler` and `undulator` elements. If True, the
  change in reference time `delta_ref_time` can be set in the lattice file. (#1428)

- 2025-03-09 Added: Conda build and test in the GitHub continuous integration. (#1427)

- 2025-03-05 Changed: Tao datums like `bpm_eta` now accept a reference element. (#1421)

- 2025-03-05 Fixed: Tao `orbit.x` and `orbit.y` type datums with `data_source = beam` are now calculated
  using the bunch centroid. (#1420)

- 2025-03-05 Fixed: The FFT space charge calculation is now done with respect to the average time of the
  particles in the bunch, so that a constant time offset does not affect the result. (#1419)

- 2025-03-04 Changed: With the Tao `-lattice_file` command line option, `|` is used to separate the lattices
  of different universes and `,` is used to separate a lattice file from a secondary lattice file. (#1418)

- 2025-02-27 Fixed: The reference orbit of a spin Taylor map is now set when the map is made by tracking.
  (#1413)

- 2025-02-26 Added: `transverse_kick` spin tracking method. With this, the spin rotation is calculated from
  the change in transverse momentum, assuming that the orbital transport is due solely to transverse
  magnetic fields. (#1411)

- 2025-02-26 Added: `tao_c_get_beam_track_element` routine in the Tao C interface. (#1412)

- 2025-02-21 Added: RF elements can now have static magnetic and electric multipoles. This also works with
  PTC tracking. (#1405, #1406, #1417)

- 2025-02-21 Fixed: Transfer matrix and Twiss calculation in a branch with an open geometry when the
  particle is lost. (#1404)

- 2025-02-17 Removed: Argument `converted_lat` of `write_lattice_in_foreign_format`. (#1401)

- 2025-02-16 Fixed: Bend edge angles `e1` and `e2`, and fringe settings, are now properly transferred to PTC
  in `update_fibre_from_ele`. (#1400)

- 2025-02-15 Removed: Component `max_ds_save` of `bunch_track_struct`. (#1398)

- 2025-02-14 Changed: Better parser error messages when a lattice file is called inline. (#1395)

- 2025-02-12 Added: `spin_tune` Tao datum. Also increased the maximum file name length to 400 characters.
  (#1388, #1391)

- 2025-02-11 Added: `call, no_abort_on_open_error, file = ...` syntax in a lattice file. With this, parsing
  continues if the called file does not exist. (#1387)

- 2025-02-10 Changed: The setting of the Tao `quiet` command now reverts at the end of the command file it
  was issued in. (#1382)

- 2025-02-10 Added: Tao `global%cmd_file_abort_on_error` parameter. If True (the default), open command
  files are closed if there is an error. (#1386)

- 2025-02-05 Added: Information on lords and slaves in the Tao `pipe ele:gen_attribs` command. (#1381)

- 2025-02-04 Added: Regression test suite using pytest. (#1377)

- 2025-01-27 Fixed: PTC calculations in Tao with multiple universes. (#1376)

- 2025-01-25 Fixed: A `match` element can now be supported by a girder. Also, a long-range wake Q factor of
  zero now gives an error message. (#1375)

- 2025-01-22 Added: Tao plot template `deta_ds` for plotting the derivative of the dispersion with respect
  to s. Also, a `dbeta_dpz` template was added, and the `deta` and `detap` templates are now named
  `deta_dpz` and `detap_dpz`. (#1373)

- 2025-01-19 Fixed: Tao plotting with `taylor` elements of finite length. (#1369)

- 2025-01-15 Fixed: `check_sum` calculation with multipoles, which is used for detecting changes in an
  element. (#1367)

- 2025-01-12 Changed: The `density` of a `foil` made up of several materials can now be a single total
  density. (#1361)

- 2025-01-11 Added: Tao `write field` command which writes a table of the magnetic and electric fields on a
  grid of points. (#1360, #1390, #1394, #1397)

- 2025-01-10 Added: `compute_twiss` argument to `twiss_and_track_from_s_to_s` and
  `twiss_and_track_intra_ele`. Tao uses this to better calculate the Twiss parameters between elements for
  plotting. (#1358, #1359)

- 2025-01-09 Added: Tao `global%n_threads` for setting the number of OpenMP threads. This replaces
  `s%com%omp_n_threads`. The setting is retained with `reinit tao -clear`. (#1357, #1565)

- 2025-01-08 Fixed: The calculation of the bunch size in the space charge code no longer fails with a
  degenerate bunch. (#1355)

- 2024-12-22 Changed: The `fullfilename` routine now expands environment variables anywhere in a file name
  and not just at the beginning. The `${NAME}` syntax is also accepted. (#1350)

- 2024-12-20 Added: The 6D radiation code now also calculates the I0, I1, I2, and I3 synchrotron radiation
  integrals. (#1349)

- 2024-12-16 Added: OpenMP parallelization of the differential evolution optimizer in the `opti_de` code.
  Removed on 2025-01-07 until problems with it are fixed. (#1347, #1354)

- 2024-12-13 Fixed: The PTC reference momentum is now updated in `update_fibre_from_ele`. (#1346)

- 2024-12-02 Fixed: Position of the lines and text in Tao curve legends. Also fixed spin bookkeeping in the
  Tao `show` and `pipe` commands. (#1337, #1339)

- 2024-12-01 Fixed: Calculation of dn/dpz (derivative of the invariant spin direction) when the direction of
  n0 is flipped. (#1335)

- 2024-11-27 Fixed: long_term_tracking with an extraction branch. (#1332)

- 2024-11-26 Changed: `space_charge_method` can now be set independently for individual multipass slaves.
  (#1326)

- 2024-11-25 Fixed: The transfer matrix calculation is no longer done for photons. (#1324)

- 2024-11-23 Added: Spin Taylor maps can now be calculated by finite differences. Also improved the
  bookkeeping of spin tracking methods. Setting `spin_tracking_method` now removes an existing spin Taylor
  map. (#1320, #1338)

- 2024-11-20 Fixed: The Tao `show lattice -pipe` option. The option name was missing its dash in the code.
  (#1316)

- 2024-11-20 Changed: An element now keeps track of whether it is misaligned
  (`ele%bookkeeping_state%has_misalign`) so that coordinate transformations can be skipped if there is no
  misalignment. (#1315)

- 2024-11-19 Fixed: Tao `pipe wall3d_radius` command, which returns the vacuum chamber wall radius. (#1309)

- 2024-11-18 Changed: Better output file headers and documentation for `aperture_by_tracking` and
  `touschek_background`. (#1304, #1306)

- 2024-11-18 Fixed: A Tao curve of `spin_dn_dpz` is no longer interpolated between elements. (#1303)

- 2024-11-17 Added: New syntax for specifying the bunch charge ramp in the BBU program and an update of the
  BBU manual. (#1301)

- 2024-11-17 Removed: Tao curve components `ix_ele_ref` and `ix_ele_ref_track`. Use the reference element
  name. (#1300)

- 2024-11-16 Changed: Tao now turns spin tracking on when evaluating a datum that needs it. Previously the
  datum was marked invalid if `bmad_com%spin_tracking_on` was False. (#1299)

- 2024-11-15 Added: Tao `plot_page%curve_legend` for setting the default look of curve legends. (#1293)

- 2024-11-15 Fixed: When elements are superimposed, instruments, monitors, and collimators are now treated
  like pipes in deciding which lord determines the type of the super_slave. (#1298)

- 2024-11-14 Fixed: Setting of plot axis `min` and `max` in Tao. (#1290)

- 2024-11-09 Fixed: Logic in `closed_orbit_calc` for deciding if there is RF voltage in the lattice. (#1283)

- 2024-11-07 Changed: A custom `init_custom` routine can again be used. Using the procedure pointer
  `init_custom_ptr` is preferred. (#1274)

- 2024-11-07 Fixed: Radiation bookkeeping in `track1` when a custom `track1_preprocess` routine reports that
  it has already included radiation effects. The setting was overwritten so radiation was applied a second
  time. (#1276)

- 2024-11-06 Fixed: Floor coordinates at the center of `mirror`, `multilayer_mirror`, and `crystal`
  elements. (#1273)

- 2024-11-06 Fixed: The Tao `set ele` command now does a better job of detecting and reporting errors.
  (#1271)

- 2024-10-28 Fixed: Tao `pipe ele:floor` command for photonic elements. (#1256)

- 2024-10-24 Changed: The multipole cache is now retained when an element is sliced, which speeds up
  tracking. (#1254)

- 2024-10-23 Added: `-inverse` option to the Tao `show taylor` command for displaying the inverse of the
  map. (#1250)

- 2024-10-23 Changed: Tracking through misaligned elements is faster. (#1248)

- 2024-10-22 Added: `DTIME` option to the `run_timer` routine which returns the time since the last call.
  (#1246)

- 2024-10-22 Added: The PyTao tests are now run as part of the GitHub continuous integration. (#1174)

- 2024-10-19 Fixed: Tao `pipe ele:wall3d` command. (#1245)

- 2024-10-18 Fixed: `update_fibre_from_ele` now correctly sets PTC multipoles and the voltage of RF
  elements. (#1243)

- 2024-10-16 Changed: long_term_tracking now recommends setting `bmad_com%absolute_time_tracking` to True.
  Also, wiggler parameter `osc_amplitude` is now marked as a dependent parameter. (#1240)

- 2024-10-15 Changed: The default for `beam_init%distribution_type` is now `RAN_GAUSS`. Also fixed the Tao
  `pipe` commands `ele:control_var` and `ele:lord_slave`, and the Tao `show spin` command. (#1233, #1238,
  #1239)

- 2024-10-11 Fixed: The check of whether an element attribute is free to vary now takes into account the
  misalignment of super_lords. (#1229)

- 2024-10-10 Changed: Particle spin is now always written to a beam file. Before, the spin was omitted if
  the spin of all particles was zero, which was confusing. (#1228)

- 2024-10-10 Fixed: Tao handling of the particle mass and charge functions (`mass_of`, `charge_of`, etc.) in
  expressions. (#1227)

- 2024-10-09 Fixed: The `dynamic_aperture` program when using long_term_tracking tracking with ramping.
  (#1223)

- 2024-10-08 Added: `lat_make_mat6_hook` routine for customizing the calculation of the transfer matrices of
  a lattice. (#1222)

- 2024-10-08 Fixed: Tao chromatic datums are now calculated using the change in pz at the element where the
  datum is evaluated instead of the change in pz at the start of the lattice. The two differ when there is
  RF. (#1220)

- 2024-10-02 Fixed: The lattice file `print` statement. (#1213)

- 2024-10-01 Added: Tao datum `spin_map_ptc.NNNNNN` which gives the terms of the PTC one-turn spin map.
  (#1208, #1209)

- 2024-09-26 Changed: Clearer message when the parameter file for the IBS programs is missing. (#1207)

- 2024-09-23 Fixed: Parsing of the Tao `show lattice -s` option. (#1205)

- 2024-09-23 Fixed: Array allocation bug in `radiation_integrals`. (#1203)

- 2024-09-21 Fixed: Tao data initialization. Several pointers and indexes in the data and variable
  structures were not initialized. (#1201)

- 2024-09-17 Fixed: Tao output of `beam_init%distribution_type` with the `show` command. (#1199)

- 2024-09-17 Fixed: Bookkeeping when a controller element controls a `cartesian_map` parameter. To save
  memory, elements can share the same field map. The map is now made separate for an element whose map
  parameters are being varied. (#1196)

- 2024-09-16 Added: Regression test `write_foreign_test` for translation of Bmad lattices to other formats.
  The translation code was split into separate files for each format. (#1192)

- 2024-09-14 Changed: The `spin_stroboscope` program now takes six component phase space vectors
  `orbit_start` and `orbit_stop` for setting the range of starting orbits. (#1187, #1191)

- 2024-09-06 Added: `ltt%ramp_particle_energy_without_rf` parameter in long_term_tracking. If True, the
  particle energy is ramped with the reference energy when there is no RF. (#1181)

- 2024-09-04 Changed: Improved translation of a Bmad lattice to Elegant format. Corrected 2024-11-06.
  (#1179, #1269)

- 2024-09-01 Fixed: Dispersion bookkeeping at the beginning element of a lattice branch. (#1176)

- 2024-08-28 Fixed: Tracking with radiation while ramping. A slice of an element was wrongly marked as still
  being controlled by the ramper elements. (#1173)

- 2024-08-27 Fixed: Translation from Bmad to MAD, SAD, etc. did not output all of the lattice elements.
  Arguments `ix_start` and `ix_end` of the lattice writing routines were removed. (#1171)

- 2024-08-24 Added: `spin_tracking_model` parameter for `match` elements. Possible settings are `off` (no
  spin rotation) and `transverse_field` (rotate the spin as if the kicks were from a transverse field).
  (#1165)

- 2024-08-24 Changed: Larger default number of points for drawing Tao curves (`plot_page%n_curve_pts`).
  (#1166)

- 2024-08-17 Added: Tao `global%quiet` can now be set to `warnings` which suppresses informational messages
  but not warnings and errors. (#1157)

- 2024-08-16 Fixed: Tao parsing of expressions such as `3*data::mf.xm|model`, and long expressions are no
  longer truncated. (#1154, #1156)

- 2024-08-16 Fixed: The `searchf.py` source search script now works with Python 3.12. (#1153)

- 2024-08-15 Fixed: PTC no longer stops the program when asked to track through an `e_gun`. An error flag is
  now set instead. (#1148)

- 2024-08-14 Changed: With the Tao `quiet` command, a setting of `all` is reset at the end of a command file
  while `ALL` is not. Also fixed the default datum index. (#1145)

- 2024-08-14 Changed: The `aperture_at` and `aperture_type` of a super_slave are now shown as
  `lord_defined`. (#1142)

- 2024-08-14 Fixed: The calculation done with the Tao `show spin` command, and closed orbit error messages.
  (#1141)

- 2024-08-13 Changed: A `match` element with none of the beta functions set now has a unit transfer matrix
  instead of giving an error. (#1138)

- 2024-08-09 Fixed: `beambeam` element tracking with `sig_z = 0`, and with a finite `z_offset`, which was
  applied twice to the positions of the strong beam slices. (#1132)

- 2024-08-07 Changed: The Tao `python` command is now named `pipe`. The old name is still accepted. (#1128)

- 2024-08-07 Fixed: The Tao `set element` command no longer prints unneeded error messages when some of the
  elements do not have the given attribute. (#1130)

- 2024-08-06 Fixed: Bookkeeping for elements supported by a `girder`, and girders with an origin of
  `global_coordinates`. (#1127)

- 2024-08-04 Fixed: Setting of attributes of super_slave and multipass_slave elements. (#1123)

- 2024-08-03 Fixed: A `ramper` element that controls an attribute that none of its slaves have now gives an
  error. (#1122)

- 2024-08-02 Fixed: `ltt_track1_preprocess` is no longer executed before long_term_tracking has been set up,
  which could happen when the lattice was being parsed. (#1121)

- 2024-08-02 Added: Tao now times plot calculations. Also, the number of plot points was increased to 4001.
  (#1115)

- 2024-08-01 Changed: Use of the old parameter `beam_init%file_name` now generates an error message saying
  that `beam_init%position_file` should be used instead. (#1113)

- 2024-08-01 Fixed: Printing of information for an element that is controlled by a ramper. (#1112)

- 2024-07-30 Fixed: HomeBrew detection on Intel based Macs now uses `brew --prefix`. (#1095)

- 2024-07-30 Added: `-spin_tune` option to the Tao `show spin` command for calculating the amplitude
  dependent spin tune. (#1051)

- 2024-07-27 Fixed: The parser now converts tabs in a lattice file to blanks. (#1089)

- 2024-07-24 Fixed: Tao `python spin_resonance` command, where the n0 vector was not labeled as an array.
  Also added a tutorial on ring design. (#1076, #1078)

- 2024-07-20 Fixed: Radiation setup failure when the orbit is extremely unstable. An error flag is now
  returned and passed along. (#1074)

- 2024-07-17 Fixed: `ele_to_fibre` now preserves the element's Taylor map. (#1071)

- 2024-07-16 Changed: The external packages repository was renamed from `bmad-external-deps` to
  `bmad-external-packages`. (#1066)

- 2024-07-16 Fixed: Tao `python` commands `plot_lat_layout` and `floor_plan`. (#1060, #1069)

- 2024-07-15 Fixed: Bookkeeping for when Tao needs to recalculate the derivative matrix used in
  optimization. (#1065)

- 2024-07-14 Fixed: Spin resonance strength calculation when the spin tune is degenerate (no well defined n0
  axis). (#1059)

- 2024-07-10 Fixed: The Tao `set particle_start` command for photon energies. (#1052)

- 2024-07-10 Fixed: `mad8_to_bmad` and `madx_to_bmad` translation of parameter redefinitions such as
  `z[volt] = ...`, which were missing the units conversion factor. (#1048, #1049, #1050)

- 2024-07-08 Fixed: long_term_tracking now gives an error if `ltt%split_bends_for_stochastic_rad` is used
  with energy ramping since the two are incompatible. (#1046)

- 2024-07-07 Added: `h_misalign` surface grids can be used with Laue diffraction. The `surface` grid was
  split into separate `segmented`, `displacement`, and `h_misalign` parameters. (#1041, #1044)

- 2024-07-07 Added: The `e_cooling` program can now simulate a finite length modulator and kicker, and
  multiple turns. (#1043)

- 2024-06-28 Fixed: With a blank `track_end`, Tao now tracks a beam to the end of the lattice branch instead
  of only to the beginning. (#1037)

- 2024-06-28 Added: `-isf` option to the Tao `show spin` command for displaying the invariant spin field.
  (#1034, #1035)

- 2024-06-28 Changed: `dynamic_aperture` program parameter `dpz` renamed `pz`. The old name is still
  accepted. (#1032)

- 2024-06-27 Fixed: Array allocation in the generalized gradient fitting program. (#1029)

- 2024-06-27 Changed: PTC/FPP library updated to the latest version from Etienne Forest. Further updates on
  2024-08-04, 08-07, 08-10 and 09-16. (#1025, #1124, #1129, #1135, #1194)

- 2024-06-27 Fixed: Tao `python` commands `beam`, `plot_graph`, and `ele:photon`. The `beam` command now
  accepts a lattice branch and outputs the comb save parameters. (#1012, #1017, #1021, #1027)

- 2024-06-22 Deprecated: Automatic bookkeeping (`bmad_com%auto_bookkeeper = T`). Programs should use
  intelligent bookkeeping where `set_flags_for_changed_attribute` is called after an element attribute is
  changed. A warning is now printed if automatic bookkeeping is needed. (#1013)

- 2024-06-20 Fixed: The Tao `set beam` command. Parameters like `dump_at` can now be set blank and quoted
  element names are accepted. (#1009, #1011)

- 2024-06-19 Added: `fiducial_pt` switch for bends. With a setting of `entrance_end`, `center`, or
  `exit_end`, varying the bend strength, length, or angle keeps the shape of the bend (rectangular length
  and pole faces) the same relative to the fiducial point. The default is `none`. Also added the
  `l_rectangle` attribute. (#1004, #1006, #1007)

- 2024-06-13 Changed: long_term_tracking no longer deletes existing beam files. (#1005)

- 2024-06-06 Fixed: `lat_sanity_check` checking of the Twiss parameters of `match` elements. (#999)

- 2024-06-05 Fixed: Tao's element search with constructs such as `Q*, ~QZ*`, which were incorrectly split at
  the comma. Also fixed the Gaussian random number generator when a sigma cutoff is used.

- 2024-06-04 Fixed: Data types in the output of the Tao `python bunch1` command. (#994)

- 2024-06-01 Fixed: Finding the beam tracking end points in Tao when the end point is a super_lord. (#988)

- 2024-05-30 Changed: `dark_current_tracker` column labels are now correct when `global_frame = F`. (#977)

- 2024-05-30 Added: `set_twiss` routine which sets the Twiss parameters at the beginning of a lattice branch
  so that the Twiss parameters at a given element have the desired values. The dispersion derivative
  calculation was also reworked. (#976, #980, #989, #990)

- 2024-05-26 Fixed: The type of the resulting super_slave when an `sbend` is superimposed on a drift. (#972)

- 2024-05-26 Added: The initial position is now included in the `dynamic_aperture` output. (#973)

- 2024-05-18 Fixed: Twiss ellipse in Tao phase space plots. (#967)

- 2024-05-16 Changed: The `aperture_by_tracking` program now detects unreasonably small apertures. (#965)

- 2024-05-15 Fixed: An `instrument` superimposed on a `pipe` now stays an `instrument` even if misaligned.
  Before, it became an `em_field` element. (#963)

- 2024-05-10 Added: Short-range wakes can now be given by a table of the wake as a function of z (`z_long`).
  The kick is calculated by convolution using FFTs, and the wake can be smoothed. The new `wake_plot`
  program can be used to plot wakes. Developed through 2025-01-14. (#959, #960, #1279, #1284, #1285, #1288,
  #1294, #1313, #1327, #1336, #1342, #1365)

- 2024-05-07 Fixed: Orbit setting in the Tao `cut_ring` command. The command can set `particle_start` from
  the orbit in the ring before the ring is cut or restored. This is now done correctly, and `-static` only
  sets `particle_start` if the particle is alive. (#957, #958)

- 2024-05-04 Changed: The Tao `show beam` command now shows more of the `beam_init` parameters. Also fixed:
  `set beam_init center_jitter` did not work. (#952)

- 2024-05-04 Added: GitHub release workflow which builds the Bmad and Tao manuals and attaches them to the
  release. (#946, #947, #948, #950, #951)

- 2024-05-02 Fixed: The Tao `python space_charge_com` command now outputs `space_charge_mesh_size` and
  `csr3d_mesh_size` as three component integer arrays (`INT_ARR`) instead of as malformed scalars. (#942)

- 2024-05-01 Fixed: The `getf` source search script no longer fails when there is a continuation character
  (`&`) on the line that defines a routine. (#939)

- 2024-04-30 Fixed: Bug in the SODOM-2 program where the lattice was copied instead of being pointed to, and
  the lattice was parsed with an unneeded `parse_lat` argument. (#937)

- 2024-04-30 Changed: The `dark_current_tracker` program now writes output with full precision, accepts
  longer file names, and does more error checking. (#936)

- 2024-04-25 Added: `ix_ele` to the output of the Tao `python bunch1` command. (#933)

- 2024-04-24 Removed: The `srdt_lsq_soln` program, since it is not supported and Tao has this functionality.
  (#930)

- 2024-04-24 Fixed: Tracking through a `foil` element when the element is offset. (#930)

- 2024-04-23 Changed: On macOS, whether HomeBrew or MacPorts is installed is now automatically detected and
  the search paths and the `CC` and `CXX` compilers are set accordingly. If both are installed, the
  environment variable `BMAD_MAC_PACKAGE` must be set to select which one to use. The `ACC_USE_MACPORTS`
  variable is no longer used and has been removed from `util/dist_prefs`. (#925, #935)

- 2024-04-21 Removed: The `make_a_matching_knob` utility program. (#929)

- 2024-04-19 Removed: Gprof profiling references in the compile scripts. (#924)

- 2024-04-19 Changed: `offset_particle` is faster when there are no offsets since the drift to the target
  position is now skipped if the distance is negligible. (#922)

- 2024-04-17 Changed: Cleaned up the logic that selects which CSR/space charge tracking code is used for a
  given combination of `csr_method`, `space_charge_method`, and `tracking_method`. With incompatible
  settings, an error message is printed and all particles of the bunch are marked as lost. (#919)

- 2024-04-16 Fixed: The `set_ele_attribute` routine now sets `err_flag` to True when there is an unknown
  variable in the expression to be evaluated. (#917)

- 2024-04-16 Fixed: The Tao `set ele` command when the attribute is a controller variable and the value is
  an expression that Bmad cannot evaluate but Tao can.

- 2024-04-16 Changed: Tao parameter `global%dead_cutoff` renamed `global%beam_dead_cutoff`. This is the
  fraction of particles lost in a bunch above which beam tracking is stopped.

- 2024-04-16 Fixed: Race condition when tracking a beam with OpenMP. If `bmad_com%auto_bookkeeper` was
  initially off, the multipole cache was not used. `track1_bunch_csr` turned the cache on for speed and the
  cache was then initialized by several threads at once during tracking. The multipole cache is now
  initialized before tracking. (#911)

- 2024-04-16 Fixed: Ramper bookkeeping when rampers control overlays and groups. The new bookkeeping is also
  more efficient in terms of computation time. (#911)

- 2024-04-15 Added: New Tao command `show rampers`, which lists the ramper elements of a lattice and what
  they control.

- 2024-04-15 Changed: On macOS, `DYLD_FALLBACK_LIBRARY_PATH` is now used instead of `DYLD_LIBRARY_PATH`.
  (#913)

- 2024-04-11 Changed: The build scripts now respect a user set `CC` on macOS. (#909)

- 2024-04-10 Added: `e_cooling` program for simulating coherent electron cooling. This first version does
  single-pass cooling. (#910)

- 2024-04-10 Changed: Argument `field_overlap_ptr` of the `pointer_to_lord` and `pointer_to_slave` routines
  renamed `lord_type`. (#908)

- 2024-04-08 Added: First version of translation of a Bmad lattice to Julia, along with the `bmad_to_julia`
  program. This later became the SciBmad translation. The routines that write lattice files and print
  element information are now in the new directory `bmad/output`. (#904, #905, #907)

- 2024-04-06 Changed: `foil` element attribute `drel_thickness_dx` replaced by `dthickness_dx`, the change
  in absolute thickness with x. (#904)

- 2024-04-03 Fixed: Parsing of `foil` element parameters. Also, scattering is now turned off for the closed
  orbit calculation by setting `scatter_method` to `off`. (#901)

- 2024-04-02 Fixed: Removed an error check which prevented tracking with `space_charge_method` set to
  `fft_3d`. (#898)

- 2024-04-01 Fixed: MPI message printing in `long_term_tracking` now respects `ltt%print_info_messages`.
  (#896)

- 2024-03-29 Fixed: Reading a digested lattice file when the lattice file has been moved or modified.
  Reading now stops as soon as this is detected. (#895)

- 2024-03-29 Fixed: Changed attribute bookkeeping for the `k1` and `k2` attributes (and corresponding field
  attributes) of an `sbend`, so that setting one correctly updates the other. (#894)

- 2024-03-28 Fixed: The m55 and m56 transfer matrix terms of a `standing_wave` `lcavity`, which were
  previously approximated by ignoring correction terms. (#891)

- 2024-03-28 Fixed: Tao did not calculate the beam sigma matrix from the lattice when the only thing that
  needed it was a datum with an expression containing `sigma.`. (#890)

- 2024-03-28 Fixed: Evaluation of Tao `expression:` datums that have an evaluation range, that is, with a
  start or reference element. (#889)

- 2024-03-28 Changed: PTC/FPP library (`forest` directory) updated to the latest version from Etienne
  Forest. Also updated 2024-03-19. (#859, #888)

- 2024-03-27 Added: `ltt_com%ltt_tracking_happening_now` logical in long_term_tracking for use in custom
  code. (#886)

- 2024-03-27 Added: "Bunch0", the combination of all bunches, to the averages output of long_term_tracking.
  (#882)

- 2024-03-27 Changed: Reduced unnecessary output in the `tune_scan` program. (#880)

- 2024-03-25 Changed: MPI messages in long_term_tracking now go through `out_io`, so they can be controlled
  in the same way as other messages. (#869)

- 2024-03-25 Fixed: Negative `foil` thickness is now flagged as an error. (#868)

- 2024-03-23 Added: `SWAVE` parameter in translation between Bmad and MAD8, so that standing wave `lcavity`
  elements are translated correctly. (#867)

- 2024-03-22 Fixed: In the `frequency_map` program, the test for whether a particle is outside of the RF
  bucket is now relative to the z of the closed orbit. (#866)

- 2024-03-21 Added: `ltt%print_info_messages` parameter for turning informational messages on or off in
  long_term_tracking. (#865)

- 2024-03-21 Changed: If `csr_method` or `space_charge_method` is not compatible with the `tracking_method`
  of an element, all of the particles of the bunch are now marked as lost and an error message is printed.
  Previously, tracking continued. (#863, #864)

- 2024-03-20 Fixed: Calculation of particle z in beam initialization when there are multiple bunches. (#861)

- 2024-03-18 Added: Parameters `ltt%output_only_last_turns` and `ltt%output_combined_bunches` to
  long_term_tracking. If `output_only_last_turns` is set positive, only the last turns are output (default
  -1 means ignore). If `output_combined_bunches` is True (the default), output that combines all bunches is
  generated. (#856)

- 2024-03-12 Fixed: Extraction tracking in long_term_tracking. (#847)

- 2024-03-09 Changed: Better error checking of `data_type` in Tao datums. (#845)

- 2024-03-06 Fixed: Tao initialization with multiple universes that use the same lattice when RF is to be
  turned off. (#842)

- 2024-03-06 Fixed: The radiation calculation is now skipped for `taylor` elements of finite length since
  there is no field to calculate the radiation from. (#841)

- 2024-03-06 Fixed: Tao now detects an infinite loop of command files calling each other and stops with an
  error message. (#840)

- 2024-03-05 Fixed: Array allocation bug in `lat_ele_locator`, and a string overflow with variable length
  strings. (#835, #836)

- 2024-03-02 Added: Element information output (`type_ele`) now shows the floor coordinates of the slaves of
  a multipass lord. Also minor fixes to Tao. (#832)

- 2024-02-26 Fixed: Reference time calculation in `track_a_lcavity`. (#828)

- 2024-02-25 Fixed: Spin tracking using a Taylor map now respects an element's `is_on = False` setting.
  Previously the spin was still rotated by an element that was turned off. (#826)

- 2024-02-25 Changed: Tao chromatic datums that do not need a closed geometry, such as `chrom.w.a`,
  `chrom.w.b`, and the derivatives of the dispersion, orbit, and phase, can now be used with an open
  lattice. (#825)

- 2024-02-18 Fixed: long_term_tracking with energy ramping now properly initializes particles. (#820)

- 2024-02-16 Changed: The `bmad_standard` tracking of an `lcavity` can now be done in steps, set by
  `num_steps`. The default is one step. Also, the parser now ignores an extra comma at the end of a slave
  list. (#813, #818)

- 2024-02-16 Fixed: Emittance and normal mode calculation from a beam sigma matrix when the beam has no
  spread in z or pz. In this case only the transverse part is analyzed. (#817)

- 2024-02-14 Fixed: Tao logic for determining which data types must have an associated element, and a
  clearer error message if the element is missing. (#810)

- 2024-02-13 Fixed: Setting the tunes with a phase trombone in `set_tune_3d`. Previously, the b-mode tune
  was set using the target a-mode tune. The tunes are now iterated to the target values. (#809)

- 2024-02-13 Added: Tao now gives a warning if the normal modes are flipped. (#806)

- 2024-02-12 Fixed: A `match` element with `matrix = phase_trombone` can again be used in a lattice with a
  closed geometry. (#805)

- 2024-02-12 Fixed: The `tune_scan` program now properly inserts a phase trombone element. (#802)

- 2024-02-12 Fixed: Orbit initialization in the `INDIVIDUAL` simulation mode of long_term_tracking. (#801)

- 2024-02-11 Added: `beam_init%t_offset` parameter for setting a time offset of the beam. (#797, #799)

- 2024-02-10 Fixed: The Tao `set ele` command when the attribute is a controller variable, and when some
  elements in the list do not have the attribute. (#794)

- 2024-02-09 Added: New `feedback` element with `input_ele` and `output_ele` slave lists. This is for
  simulating things like RF feedback, beam position feedback, and beam cooling. Under development. (#776,
  #780, #789, #796, #813)

- 2024-02-09 Added: New dispersion derivative `deta_ds`. This is the derivative of the dispersion with
  respect to longitudinal position s. The existing `etap` is the derivative of the transverse momentum with
  respect to pz. The two differ when the reference orbit is off axis or off energy. (#789)

- 2024-02-09 Fixed: `aperture_type` setting for super_slaves. (#792)

- 2024-02-08 Added: Documentation for the `touschek_background` program. (#782)

- 2024-02-07 Fixed: Initialization of a matched 6D distribution when there is crabbing. (#775)

- 2024-02-05 Changed: The complex error function used in the beambeam calculation is now computed using the
  Faddeeva package. (#766)

- 2024-01-31 Added: Energy kick in beambeam tracking. (#763)

- 2024-01-30 Changed: Better error messages when reading a beam file. (#761)

- 2024-01-29 Added: Units in the output files and the documentation of the `ibs_ring` program. (#758)

- 2024-01-24 Changed: `set_flags_for_changed_real_attribute` no longer removes the Taylor maps of an
  element.

- 2024-01-19 Fixed: Corrected the calculation of the multiple scattering sigma using the Lynch-Dahl formula
  in `foil` tracking, along with the corresponding equations in the Bmad manual. (#743)

- 2024-01-18 Added: Code for pointing to `cartesian_map(N)%term` components so that these components can be
  controlled and varied.

- 2024-01-17 Fixed: Expression parsing of `...+d+...`. The `d` was confused with a Fortran exponent.

- 2024-01-15 Fixed: Phase calculation for a sliced `crab_cavity`.

- 2024-01-14 Added: `INDIVIDUAL` simulation mode and extraction tracking in the long_term_tracking program
  for resonant extraction simulations.

- 2024-01-11 Fixed: Spin tracking through a linear `beambeam` element. The spin rotation is now computed
  from the kick given the particle.

- 2024-01-11 Fixed: Corrected `ltt_init_tracking` logic in long_term_tracking for when beam initialization
  is needed.

- 2024-01-11 Fixed: SAD quadrupole to Bmad `sad_mult` translation.

- 2024-01-11 Added: `foil` lattice element for simulating things like charge stripping and emittance
  smoothing. The `scatter_method` switch selects the multiple scattering formula (`highland`, `lynch_dahl`,
  or `off`). The foil can be described using `material_type`, `thickness`, `density`, `area_density`, and
  `radiation_length`, and the final charge state of the particle can be set.
