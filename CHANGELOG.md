# Changelog

## 6.10.1 — 2027-01-01

### Changed

- **EPR Spectrum: a g value of your own.** For an output without a calculated g the window still opens with the offset from the centre in MHz. Tick **Choose g** and enter a value, such as a measured one, to get the magnetic field axis in mT or G.
  - It is off whenever the window opens. The entry starts at the value of the free electron, 2.00232.
  - The picture and the CSV files list it under "Chosen, not calculated".

## 6.10.0 — 2027-01-01

### Added

- **Analysis > EPR Spectrum**, also from the EPR tables: the lines of the isotropic (solution) spectrum from the calculated g(iso) and A(iso).
  - The axis is the magnetic field in mT or G at a microwave frequency of your choice, or the offset from the centre in MHz. Without a calculated g-matrix there is only the offset.
  - **Broadened curve** adds a first derivative or an absorption with a line width and shape of your choice. The picture and the CSV files say what is calculated and what was chosen.
  - Nuclei can be left out or averaged. Those of elements whose magnetic isotopes are rare, such as 13C and 17O, are left out at first. Nuclei without a calculated coupling are named.
  - No spectrum is drawn, and the reason is given, for more than one unpaired electron, a zero-field splitting, a broken-symmetry or an ROHF calculation, or couplings of an earlier structure.

## 6.9.2 — 2026-12-30

### Fixed

- **Opening another output file starts a new document in MoleditPy**, as its own File > Open does:
  - A molecule that was not saved was replaced without a question. MoleditPy now asks whether to save it; Cancel leaves everything as it was.
  - The 2D drawing, the 3D constraints and the undo history of the molecule before stayed behind the new structure. They are cleared now.
  - A file that was not opened, because its loading was cancelled or failed, still gave its name to the document that stayed. It no longer does.
  - Windows of other plugins that show the molecule before can close with it, as on File > New.
  - Nothing of this happens when the same file is read again or another job of the file is chosen.

## 6.9.1 — 2026-12-30

### Fixed

- **Density / ESP window**, fixes that the ESP Analyzer plugin already has:
  - **Electrostatic potential**: it was evaluated slightly outside of the isosurface that the window names, the more so the larger the molecule or the coarser the grid: single points were up to 2 kcal/mol off for a small molecule with the default 60 points, and up to about 11 kcal/mol on a grid as coarse as that of a 20 Å molecule. The points of the surface are now moved onto the isosurface first. Potentials saved by earlier versions are computed again.
  - A surface that does not fit in the grid was drawn cut open without a word. The potential is no longer computed on one, and the density pictures say so: increase the margin.
  - The picture disappeared when MoleditPy drew the structure again, for example with another 3D style, and was drawn over another structure opened meanwhile. It now comes back, and is hidden while another structure is shown.
  - Around the heaviest atoms with a core potential, a small shell of the density inside the atom remained at isovalues from about 0.025, and widened the color range.
  - The potential around a single closed-shell atom, which is the same everywhere on the surface, was not drawn.
  - Ghost atoms were written into the cube files of densities and orbitals as real atoms. The values were not affected; **Regenerate** a density to replace its cube.
  - A large molecule on a fine grid needs less memory for the potential.
- **MO Analysis**: when a job was run again under the same name while its old result was still open, an orbital computed then was later shown as one of the new output.

## 6.9.0 — 2026-12-28

### Added

- **File > Export Wavefunction (WFN/WFX)...**: export the parsed basis set and occupied molecular orbitals (s through g shells, closed-shell and open-shell) to AIMPAC `.wfn` or AIMAll `.wfx` files, defaulting to the open file's directory and base name. Verified on a 1,000-point 3D grid against official ORCA 6 `aim` `.wfx`/`.wfn` outputs (electron density, gradient, Laplacian, and kinetic energy density agree to the printed MO precision, $< 10^{-5}$; $< 10^{-12}$ against the internal `DensityEngine`).
- **CLI `wfn` subcommand**: convert output files to `.wfx` or `.wfn` from the command line (`wfn <file> [-f wfx|wfn] [-o PATH]`).

## 6.8.1 — 2026-12-26

### Fixed

- **NMR > Auto Merge** (6.8.0):
  - Metal complexes with eight or nine ligands no longer stop the window for up to two minutes.
  - Cis and trans ligands of a square-planar complex that is not quite flat are no longer merged, nor are the different hydrogens beside a nitrogen that is part of a cage (Tröger's base).
  - The methyl groups of carbonates and boronates, and the hydrogens of dicarboxylic acids, are merged in every conformer, and so are those of ureas, which rotate fast.
  - Saved merges that do not belong to the molecule no longer keep its atoms from being merged.
  - An element that RDKit does not know gives a message instead of an error.

## 6.8.0 — 2026-12-26

### Added

- **NMR > Auto Merge** merges all atoms that are equivalent by symmetry or by fast rotation, such as the hydrogens of a methyl group. Atoms that differ stay apart: diastereotopic CH2 hydrogens, or the two methyl groups of an amide. The merges are saved at once. Those made by hand are kept, and **Unmerge** separates a peak again. With **Simulate Coupling**, one merged peak has one set of couplings: unmerge the hydrogens of a substituted benzene ring to see their own splitting.

### Fixed

- **NMR**: with "Atom labels" ticked, the labels come back after merging and unmerging peaks.

## 6.7.0 — 2026-12-26

### Added

- **NMR > Second Order**: draws the spectrum from the spin Hamiltonian, with the roof effect and the extra lines of peaks that are close to each other. It is off by default and works together with **Simulate Coupling**. Merged atoms count as magnetically equivalent.
- The calculation can be cancelled. Above 100 coupled pairs of peaks it starts only when **Calculate** is pressed; the first-order spectrum is shown until then.
- Spectra that were calculated before are not calculated again. The latest one is kept beside the output, in `<name>-nmr_second_order.npz`, and comes back with its nucleus, field, line width and range when the window is opened again. The file can be deleted at any time.
- Up to twelve coupled nuclei, 19F and 31P included, are solved exactly. In larger systems each peak is solved with the nuclei that matter most to it: heights are mostly within 2 %, and up to about 10 % off where many peaks are crowded.

### Changed

- The controls of the **NMR** spectrum are grouped as **View**, **Peaks** and **J Coupling**, in the order of use.
- **NMR > Simulate Coupling** always works: the plugin calculates the multiplets itself, and the optional `nmrsim` package is no longer needed.
- Peaks with many different couplings no longer take exponentially long: lines closer than 1/100 of the line width are joined.

## 6.6.1 — 2026-12-26

### Fixed

- **Excited states**: with a TD-DFT gradient or relaxed density (`IRoot`), the **Dipole Moment**, **Atomic Charges** and **Bond Analysis** windows showed the values of the excited state without saying so. They now show the ground state first; the dipole and the charges of the excited state are listed beside it as `TDDFT root 1`. The dipole window also names the single states of a CASSCF.
- **NMR > Simulate Coupling** splits the peaks by couplings to 19F and 31P as well. They were left out, and an H-F doublet was drawn as a singlet.
- NMR peak merges are saved for each job of an output with several. They were shared by all of its jobs, so atoms of a different molecule could be averaged. Merges saved for such a file have to be made again.
- **Reload** in the **Forces** window also refreshes the status and the buttons of the main window.
- **TD-DFT** window: a zoom or pan of the spectrum turns the **Auto** ranges off and shows the limits in the boxes. The limits stayed fixed while Auto was still ticked, also after a change from absorption to CD.
- **Convergence** (Shift+click on **Forces**) is disabled, and **Analysis > Convergence Thresholds** says why, when no step has convergence data. An empty graph opened.
- **Compare MOs**: a cube file that cannot be read counts as missing and can be calculated again. The button said "All Cubes Ready" while the orbital was not drawn.
- **NMR**: with "Show all atom labels" ticked, the labels are drawn again after a change of the nucleus.

## 6.6.0 — 2026-12-26

### Added

- **Shift+click** on the MO Analysis, Atomic Charges, Dipole Moment, Thermochemistry and NMR buttons opens a second window, as it did on Forces and Select File.
- While Shift is held, these buttons show what they will open: **Density / ESP** (MO Analysis), **Convergence** (Forces), **Bond Analysis** (Atomic Charges), **Properties** (Dipole Moment), **Energy Components** (Thermochemistry), **EPR** (NMR) and **Select Dir** (Select File).
- **Analysis > Convergence Thresholds** opens the graph of the convergence criteria.

### Changed

- The buttons and the **Analysis** menu follow the order of a calculation: SCF, orbitals, charges, dipole, forces, optimization, frequencies, thermochemistry, TD-DFT, NMR.
- Shift acts on the buttons only. In the menus, **Select File** and **Forces** open their own window whether or not Shift is held.

## 6.5.6 — 2026-12-25

### Wrong results

- **`%compound` outputs** (6.5.5 and earlier): all steps were read as one job, so the spectra, frequencies, SCF traces or `<S**2>` of an earlier step could be shown with the last structure. Each step is now a job of its own, with the keywords of its own input (#104).
- **`%tddft DoTrans`** (6.5.5 and earlier): the spectra between excited states replaced the energies and strengths of the absorption from the ground state (#105).
- **NEB-TS energy profile** (6.5.5 and earlier): image numbers were drawn on an axis called "Path Distance (Angstrom)". The axis is now "Step" when an image has no distance (#107).
- **Averaged J couplings of merged NMR peaks** (6.5.5 and earlier): the mean was taken of the absolute values, without those below 0.1 Hz. It is now that of the signed values, as with fast exchange.
- **MO cubes** (6.5.5 and earlier): values below 1e-99 ran into the next column, so the cube of a large molecule could not be read, and the orbital shown before stayed in the view under the new name. Such values are now written as 0, and a cube that cannot be read clears the view and is reported.

### Fixed

- The charges written in the 3D view kept the values of the previous charge method (#106).
- TD-DFT window: a band width below 807 cm-1 was widened when the unit was changed to eV (#108). "Reset" ticked "Show sticks" without drawing them.
- An orbital of an earlier job could be drawn after its new calculation was cancelled.
- File > New with the trajectory window open brought the old molecule back.

## 6.5.5 — 2026-12-25

### Fixed

- Trajectory window: the box shown for the point under the mouse was cut off at the right and top edges of the graph, and lay behind the color bar of the 2D map. It now opens on the side where it fits, in front of the color bar.
- The box stayed open after the mouse had left the graph.
- Points on the frame of the 2D map showed their box only when touched from inside the frame.

Compiled from the GitHub release notes, pull requests and git history. Dates
are those of the GitHub releases.

Bugs that produced wrong results without any visible error are marked
**Wrong results**, with the versions they affected and what to redo. Several
of them looked plausible on screen, so files and figures made with an affected
version are worth checking.

## 6.5.4 — 2026-12-25

### Improved

- Electron density, spin density and potential: a saved result is now reused until the new **Regenerate** button is pressed, as for the orbitals. Before, an update of the plugin or another grid setting calculated it again. The window shows the grid of the saved result, and says so when it is not the one entered. A result of another molecule, geometry or set of orbitals is still never shown: a repeated job of the same name is calculated anew.
- The potential is saved for every isovalue, in a file that ends with it (`<job>_potential_0.002.npz`, about 0.1 MB on the default grid), so going back to an earlier isovalue needs no calculation.
- The potential now has a density of its own (`<job>_potential_density.cube`), as its grid is set separately. Calculating the electron density on another grid no longer changes it.

### Fixed

- Cancelling the potential opened the message "Calculation failed: cancelled".
- A density stopped while it was written, by a full disk for example, replaced the saved one with a file that could not be read. The saved result now stays until the new one is complete.
- Orbitals that do not fit the basis set (semi-empirical methods) are refused also when 6.5.0 or 6.5.1 has saved a density of them.

## 6.5.3 — 2026-12-25

### Wrong results

- (6.5.0 to 6.5.2) Spin-orbit corrected spectra of jobs that also print the multipole or semi-classical tables (`DecomposeFosc`, `DoFullSemiclassical`): those tables replaced the dipole strengths, and strengths of the other kinds were lost. Only the electric and velocity dipole tables are read now. Redo spectra of such jobs.
- (up to 6.5.2) Orbitals of an unfinished optimization were drawn at the last geometry, although ORCA had printed them for the first cycle only. The orbital window now says so when it opens. Redo orbital figures made from such outputs.
- (6.5.0 to 6.5.2) Density of states: ORCA prints the first 10 virtual orbitals only, unless asked for more, and the curve was drawn as zero above them. It now ends at the last printed level, and the window says how to print all of them. The occupied part was right.
- (6.5.0 to 6.5.2) Vibronic spectra written with `%esd UNIT NM` or `UNIT EV` were drawn as if the file were in cm⁻¹.
- (6.5.0 to 6.5.2) LED of about six fragments or more: the first pairs were missing from the interaction table.

### Fixed

- (6.5.0 to 6.5.2) The two orders of a resonance Raman spectrum are no longer called Franck-Condon and Herzberg-Teller, and the plot opens in cm⁻¹.
- (6.5.0 to 6.5.2) Spin-orbit corrected states: the stick CSV and the report give the initial state too, and transitions of zero energy are left out.
- (6.5.0 to 6.5.2) A g-matrix or zero-field splitting from a response calculation keeps its own method when it follows a QDPT in the same job.
- (6.5.0 to 6.5.2) Density of states with a broadening below about 0.05 eV: the grid is fine enough for the peak heights.
- (6.5.0 to 6.5.2) Conformers window: an ensemble file of another run is reported as such, not as missing. The ESD window no longer asks for a spectrum file when the run saved none.

### Verification

- The multipole spin-orbit tables, spectrum files in nm and eV, and a resonance Raman spectrum were calculated for this release with ORCA 6.1.1 and 7.0.0. All four dipole strengths of every state equal the printed ones, with and without spin-orbit coupling. The fluorescence band is at the same energy in the files in nm and eV. These outputs are part of the test suite and run in CI.
- LED of more than two fragments and an ensemble file of another run were tested with modified outputs.
- The absorption and CD curves in physical units (`ε`, `Δε`), as drawn and as exported to CSV, were compared over the whole band with curves computed from the physical constants alone (CODATA 2018): the difference is below 0.03 % of the maximum. This is in the test suite, and the formulas are in the code.

## 6.5.2 — 2026-12-25

### Fixed

- Electrostatic potential of an atom with an effective core potential: the isosurface could include a small shell inside the core of that atom, hidden by the outer surface. The potential there is large, so the highest value given was that of the hidden shell, and the automatic color range made the whole visible surface one color. The shell is left out now.

### Added

- The density and the potential are refused when the occupied orbitals are not normalised in the printed basis set, which is checked with analytic overlap integrals. Semi-empirical methods print such orbitals.

### Verification

- The norms of all occupied orbitals of the test outputs are 1 within 1e-4. The comparison with ORCA's own cube files and `orca_vpot` is unchanged.

## 6.5.1 — 2026-12-25

### Wrong results

- (6.5.0) NOCV table of an open-shell EDA: the alpha and beta channels were listed as one set, and the sum was that of the beta channels only. Both sets are now labelled and have their own sum.

### Verification

- An NH2 + BH3 run was calculated for this fix with ORCA 6.1.1 and 7.0.0. The sums in the table are the printed ones, and the channels of each set add up to them.

## 6.5.0 — 2026-12-25

The new windows are in the `Analysis` menu. How the numbers were checked is
described under Verification.

### Added

- `Electron Density / ESP`: isosurfaces of the electron density and the spin density, and the electrostatic potential mapped on the electron density. They are computed from the printed basis set and orbital coefficients, and refused when an occupied orbital is missing. After MP2 or coupled cluster they are those of the reference orbitals.
  - Isovalue, colors, opacity and grid are kept separately for each of the three, and saved.
  - The potential has the color maps of the Mapped Cube Viewer plugin (`jet_r` by default: red where negative), an adjustable range and `Fit to Surface`. Its lowest and highest values on the surface are given in a.u. and kcal/mol.
  - Cube files and potentials already computed are reused as long as the orbitals, the geometry, the grid and the plugin version are the same.
  - Refused when the listed orbitals belong to an earlier geometry than the last one, as in an unfinished optimization.
- Density of states from the orbital energies, with alpha and beta mirrored, adjustable broadening, and PNG and CSV export. It is the total one, not projected on atoms.
- VCD spectrum in the spectrum window of the frequencies, and a VCD column in the mode table.
- Spin-orbit corrected states, under `States` in the TD-DFT window. `Spin-Orbit Coupling / NTO` lists the singlet-triplet matrix elements and the natural transition orbitals.
- `Vibronic Spectrum (ESD)`: absorption, fluorescence and phosphorescence spectra with their Franck-Condon and Herzberg-Teller parts, and the rate constant. The curve is read from ORCA's `.spectrum` file beside the output.
- `EPR / Mössbauer`: g-matrix, zero-field splitting, hyperfine couplings, electric field gradient, quadrupole splitting, density at the nucleus, and the exchange coupling J of a broken-symmetry job.
- `Conformers (GOAT)`: energies and Boltzmann populations. Selecting a conformer draws it, when ORCA's `.finalensemble.xyz` lies beside the output.
- `Interaction Energy (EDA / LED)`: EDA-NOCV terms and channels, and the local energy decomposition.
- `Solvation`: energy terms and settings of CPCM, SMD and MOIST, and the GSOLV summary of ORCA 7.
- `Properties` has tabs for the rotational constants, quadrupole moment, static and dynamic polarizability, hyperpolarizability and timings.

### Fixed

- (up to 6.4.1) Restricted jobs with `LargePrint`: the density matrix printed after the orbitals was listed as a set of beta orbitals of occupation 0. The restricted orbitals themselves were right.
- (up to 6.4.1) Absorption and CD bands were centred on the printed wavelength, which has one decimal. They are now centred on the wavenumber printed beside it. At 150 nm the position changes by up to 0.05 nm.

### Verification

Reference jobs were run for this release with ORCA 6.1.1 and 7.0.0. All comparisons below are part of the test suite and run in CI.

What ORCA prints is shown as printed. The tests compare it with numbers in the outputs: g-matrix, zero-field splitting, hyperfine and Mössbauer parameters, spin-orbit spectra, static polarizability, VCD, EDA, LED, solvation, GOAT and ESD rates in both versions; frequency-dependent polarizability in ORCA 6 only, spin-orbit matrix elements and GSOLV in ORCA 7 only. Outputs cut off in the middle, or with numbers that overflowed to asterisks, are read without an error.

What the plugin computes itself is compared with ORCA's own result for the same job:

| Quantity | Reference | Jobs | Largest difference |
|---|---|---|---|
| Electron density | cube files of `%plots`, every grid point (46,656 per file; 64,000 for NH2) | 11 systems in both versions: s to h functions, a transition metal, an effective core potential, UKS, UHF, ROHF, fractional occupations, CASSCF, MP2 | 1.3e-4 relative, where the density exceeds 0.001 e/Bohr^3 |
| Spin density | the same | NH2, OH, FeO and the benzene cation in both versions | 3.4e-5 e/Bohr^3 |
| Electrostatic potential | `orca_vpot` at 1,728 points around and inside the molecule | 5 systems in both versions: s to h functions, a transition metal, an effective core potential, UKS, UHF | 8e-6 a.u. (0.005 kcal/mol); median 1e-6 a.u. |
| Absorption, also spin-orbit corrected | `orca_mapspc`, every point | 1 system in both versions | 3e-4 of the highest band |
| VCD spectrum | `orca_mapspc`, every point | 1 system in both versions | 3e-4 of the highest band |

The remaining differences come from the number of digits ORCA prints. The density of states has no counterpart in ORCA; the tests check that it integrates to the number of levels and its occupied part to the number of electrons.

The release was also reviewed by a second Claude agent, which recomputed part of the table with scripts of its own and checked the electrostatic potential by numerical integration (within 5e-5 a.u.) and against the printed dipole moment at 100 Bohr. The errors it found were fixed before the release.

## 6.4.1 — 2026-12-23

### Wrong results

- (up to 6.4.0) TD-DFT window: strengths the output has no table for were shown as 0, for example the velocity gauge and the CD spectrum of an EOM-CCSD run in ORCA 6. They are now "N/A", and the plot says that there is no such table.
- (up to 6.4.0) A relaxed scan over three or more coordinates was plotted against the first one only, so that points of different geometry lay on top of each other. All coordinates are read now. An energy map is drawn over two of them at fixed values of the others, which can be chosen under the graph; the CSV export and the command line list every coordinate.

### Fixed

- CASSCF and NEVPT2 states of another multiplicity than the ground state were missing, because ORCA lists them only in its table of transition energies. All roots are listed now, with multiplicity and root number, and the `States` selector of the TD-DFT window narrows them to one multiplicity. In a TD-DFT run with triplets it shows those as well.
- The job selector of a `$new_job` or compound output was missing when the file was opened from the main window or dropped there; only the last job could be seen.

## 6.4.0 — 2026-12-23

Checked against 60 real outputs of ORCA 6.1.1 and 7.0.0 run for this release.

### Added

- A relaxed scan over two coordinates is drawn as an energy map in the trajectory window, with both coordinates on the axes. Clicking a point shows its structure. The CSV export has a second coordinate column.
- `Graph Settings` in the trajectory window: title, axis labels, font and marker size, line and point colors, grid, energy limit, and for the map its colors, contour levels, line labels and swapped axes. Absolute/relative energy, log scale, unit and X axis moved there. The graph options and the unit are remembered; the title and axis labels are not.
- `Unselect` hides the mark of the current step, so that the graph can be saved without it.
- NBO tables of an open-shell job have a `Spin` column, and the Lewis totals are given for each spin set.
- The points of a scan that is still running, or was cut short, carry their coordinates.

### Wrong results

- (up to 6.3.0) NBO results of open-shell jobs. The population table showed the alpha electrons only, as if they were the whole atom (carbon in CH3: charge -0.786 instead of -0.487). The orbitals, hybrids and E(2) interactions were the beta set's only, so the singly occupied orbital of a radical was missing. The NAO table showed the spin density as an energy. The NBO charges in the charge window were right. Reopen such outputs and redo tables taken from them.
- (up to 6.3.0) Spin-flip TD-DFT (`sf true`). All states were labelled with the multiplicity of the high-spin reference, their energies counted from that reference, and their intensities read 0. States now have the multiplicity, energy and intensity of ORCA's spectrum, which counts from the lowest spin-flip state. ORCA 5 prints no multiplicity for them; it is then estimated from `<S**2>`. Redo spectra of such jobs.
- (up to 6.3.0) A scan over two coordinates was plotted against the first one only, so that points of different geometry lay on top of each other.
- (up to 6.3.0) CASSCF jobs showed a multiplicity of -1 and "Converged: No" although the calculation had converged. Averaging over several multiplicities, outputs without that -1 showed the one listed last; the input's is shown now.

### Fixed

- After the gradient of a TD-DFT state, `Orbital Window` is no longer listed as a transition of the last state, and the multiplicity of that excited state no longer replaces the molecule's.
- Opening an xTB optimization no longer writes a warning for every step.
- Trajectory window: switching between scan points and the full trajectory with the log scale on raised an error, and on the log scale the lowest point had no mark.

## 6.3.0 — 2026-12-22

- Support selecting among multiple vibrational frequency blocks within a single ORCA job (e.g. `OptTS` with `Calc_Hess` / `Recalc_Hess` followed by `Freq`, including `Recalc_Hess 1` workflows). `OrcaParser.parse_frequencies()` now collects every `VIBRATIONAL FREQUENCIES` block into `data["frequency_sets"]` paired with its preceding geometry (`CARTESIAN COORDINATES (ANGSTROEM)`), cycle/final label, and isolated IR/Raman/normal-mode data while keeping `data["frequencies"]` pointing to the last block for backward compatibility.
- Add a `Frequency Set` selector (`QComboBox`) to `FrequencyDialog` when a job contains multiple frequency blocks; switching blocks updates the mode list, IR/Raman spectrum window, and maps the 3D displacement vectors and animation onto that block's matching geometry (restoring the original geometry when the dialog closes).
- A running job whose last frequency block has only its header shows the finished blocks instead of "No frequency data".
- IR and Raman columns show "-" when the block has no such spectrum, instead of 0.00.
- **Wrong results** (up to 6.2.1): an orbital's cube was reused whenever a file of that name existed. In an output with several jobs, one job's orbital was shown for another; after rerunning a calculation under the same file name, the old orbital was shown. Cubes now carry the job number (`<name>_job2_MO_5.cube`) in files with several jobs, and a cube older than the output is computed again. Redo orbital pictures made in either situation.
- **Wrong results** (up to 6.2.1): for `NEB-TS` jobs with `<name>_MEP_trj.xyz` beside the output, the structure shown was the product, while the energy, frequencies, charges and orbitals were the transition state's. The transition state is kept now.
- **Wrong results** (up to 6.2.1): the path summary of `NEB-TS` jobs has no distance column, so the energies in Hartree were read as distances and the relative ones in kcal/mol as Hartree. Its `TS` row is now read too.
- **Wrong results** (up to 6.2.1): when ORCA adds a note such as "(SCF not fully converged!)" after the final energy, the energy was missing, or that of the previous optimization step was shown.
- **Wrong results** (up to 6.2.1): with `DoNTO true`, the natural transition orbital pairs of all states were listed as transitions of the last state.
- TD-DFT states of a broken-symmetry (unrestricted) run are all listed. States whose contaminated <S**2> made ORCA print another `Mult` were left out without a message.
- NEB trajectories load when the job name contains "TS" or "CI" as a word, such as `ts-hcn`.
- A quasi-restricted orbital table no longer empties the orbital list.

## 6.2.1 — 2026-12-22

- **Wrong results** (1.6.0–6.2.0): UV-Vis oscillator strengths of jobs that also print ORCA's "COMBINED ELECTRIC DIPOLE + MAGNETIC DIPOLE + ELECTRIC QUADRUPOLE" tables (`DoHigherMoments` / `DoQuad`) were overwritten by those tables: rounded to 5 decimals (weak lines, such as metal K pre-edges, became 0.00000), or replaced by the velocity-gauge value under the length label. Reopen such outputs and redo their spectra and exports.
- **Wrong results** (0.3.0–6.2.0): "Converged: Yes" was shown for an optimization that ran out of cycles or was still running, and for a job whose last SCF failed, because any earlier converged SCF was enough. The last SCF and the last optimization cycle now decide. Recheck the Properties panel of such jobs.
- **Wrong results** (0.1.0–6.2.0): MO energies and occupations read as 0.0 for the whole six-column block when two orbital energies at or below -1000 Eh touch in ORCA's printout (core orbitals of heavy atoms in all-electron calculations). Coefficients and cubes were not affected.
- **Wrong results** (5.1.0–6.2.0): when one job runs NBO more than once, the NPA populations, Lewis totals, electron configurations and NAO table came from the first run, while the charges, orbitals and E(2) table came from the last. All now come from the last run.
- NBO charges keep their Core / Valence / Rydberg / Total columns when the NAO table before them is longer than 2,000 lines (large molecules or basis sets).
- Text that only mentions "vibrational frequencies", such as an input comment or a citation after the results, no longer hides the real modes.
- ORCA's max-cycles warning no longer adds a spurious "cycle 0" step to the trajectory.
- IR/Raman window: Play stays disabled in manual displacement mode when another mode is selected.
- Closing the frequency or trajectory window while it records a GIF stops the export instead of continuing to draw into the closed window.

## 6.2.0 — 2026-12-20

- Switch multi-orbital MO cube generation (`mo_engine.BatchCalcWorker`) to shared-basis evaluation (`BasisSetEngine.evaluate_mos_on_grid`) with chunk-level parallelism and memory-bounded orbital batching, and optimize `CubeWriter.write` bulk float formatting (100% byte-identical `.cube` output, ~3–3.5× faster than per-orbital threading and lower peak memory).
- Save and restore `Grid Resolution` (`grid_points`) and `Calc Boundary Margin` (`margin`) in MO visualization presets (existing presets without those keys remain compatible).

## 6.1.2 — 2026-12-20

- Wrap the GUI status label and shorten its imaginary-mode suffix to frequencies only (up to 3 modes, with the full list in a tooltip) so long status text no longer stretches the dialog horizontally.

## 6.1.1 — 2026-12-20

- Use MoleditPy's public bulk atom-coloring API (`context.get_3d_controller().set_atom_colors(...)`, available since MoleditPy 4.11.1) in Atomic Charges apply/reset instead of mutating private `_plugin_color_overrides` directly.

## 6.1.0 — 2026-12-20

- Parallelize multi-orbital MO cube generation (multi-selection in the MO dialog and multi-orbital compare batches) via `BatchCalcWorker` using `ThreadPoolExecutor` (`max_workers = min(orbitals, cpu_count)`). Single-orbital generation remains unchanged, `mo_engine.py` is untouched, and generated `.cube` files are byte-identical to sequential generation.

## 6.0.4 — 2026-12-16

- `PLUGIN_SUPPORTED_PYTHON_VERSION` is now `">=3.9"` (was `">=3.9, <3.15"`): the plugin no longer declares an upper Python bound, so the Plugin Installer stops warning on Python 3.15 and later. Metadata only; no code or behaviour changes.
- CI also runs the test suite on Python 3.15.

## 6.0.3 — 2026-12-15

- The vendored MO evaluation engine (`orca_result_analyzer/mo_engine.py`) is now byte-identical to the canonical engine shared by the MoleditPy analyzers (ORCA / Gaussian / GAMESS Result Analyzer, Molden Analyzer), with no per-repo edits at all: the cube branding (`"ORCA Result Analyzer"`, stamped into both cube comment lines and matched by `read_generation_settings`) is assigned to `mo_engine.ANALYZER_NAME` in `mo_analysis` at import instead of being edited into the vendored copy, whose canonical default is the generic `"Result Analyzer"`. Cube files are unchanged from 6.0.2 — same comment lines, same version/grid/margin stamp, so cached cubes still read back — and no orbital values change.

## 6.0.2 — 2026-12-15

- The MO evaluation engine (`orca_result_analyzer/mo_engine.py`) is now the canonical engine shared by the MoleditPy analyzers (ORCA / Gaussian / GAMESS Result Analyzer, Molden Analyzer), replacing this plugin's drifted copy; the copies differ only in `ANALYZER_NAME` (`"ORCA Result Analyzer"` here, stamped into cube comment lines — the first line now reads `ORCA Result Analyzer Cube File:` where it used to read `ORCA Analyzer Cube File:`; the version/grid/margin stamp on the second line is unchanged, so cached cubes still read back). The shared engine evaluates p shells in canonical `px, py, pz` order where this plugin's copy used ORCA's print order `pz, px, py`, so the MO dialog now permutes each p block of the coefficient vector by `[1, 2, 0]` (`mo_analysis.canonical_mo_coeffs`) and passes every shell as spherical (`"cartesian": False`); ORCA's `f`/`g`/`h`/`i` sign conversion stays in the parser, as before. The engine also gains the other analyzers' Cartesian d–i path, which ORCA shells never select. No orbital changes: grid values computed through the dialog on the benzene def2-SVP/def2-QZVP and H₂O cc-pV5Z/cc-pV6Z fixtures (12 orbitals, 4,000 points each) agree with 6.0.1 to a maximum difference of 1.2e-15, and the `orca_plot` cube, orthonormality and ORCA 7 reference tests pass unchanged in tolerance.

## 6.0.1 — 2026-12-13

- Verified compatibility with **ORCA 7.0.0** across real outputs (`tests/test_orca7_outputs.py`: `!Raman` with polarizability-derivative columns and `%elprop Polar`, HCN/HNC TS & IRC with `_IRC_Full_trj.xyz`, triplet O₂ spin populations, benzene TD-DFT and NMR, MOIST/CPCM/MP2 final-energy last-wins, `cc-pV5Z` `C^T S C = I`, and pointwise `60³` cube comparison) and documented ORCA 5/6/7 support in `README.md`, `tests/README.md`, and `docs/MO_CALCULATION.md`. No runtime code changes from `6.0.0`.

## 6.0.0 — 2026-12-13

Verified correctness milestone release. Code and behaviour are identical to `5.8.1` (no new breaking changes); the major version marks the completion of the full correctness audit and `s`–`i` (`cc-pV6Z`) reference verification across the `5.5.0`–`5.8.1` series.

Users upgrading from `5.x` versions earlier than `5.6.3` should review the **Wrong results** entries below (especially ORCA `f`/`g`/`h`/`i` `m = ±3, ±4` sign conversion, extra coefficients in short last MO blocks, ORCA 6 SCF trace iterations, NMR `J` coupling signs, nm UV-Vis/CD spectrum clipping, open-shell NBO charges, and Mulliken/Loewdin spin populations) and regenerate affected MO cubes, figures, or exports.

## 5.8.1 — 2026-12-12

- Corrected the comment on ORCA's shell-letter table in `parser_electronic.py`: it still said I shells are refused by the engine, which has rendered them since 5.8.0; only K (`l = 7`) and beyond are refused. Comment-only change, no behaviour change.

## 5.8.0 — 2026-12-12

- **Spherical h (`l=5`) and i (`l=6`) shells in the MO window.** Basis sets up to i functions (`cc-pV5Z`, `cc-pV6Z`) are now parsed and rendered in 3D, with ORCA's sign convention (`m = ±3, ±4` inverted for `l = 5` and `l = 6`) verified by analytic `C^T S C = I` across all orbitals and point-by-point against `orca_plot` cubes (`tests/test_mo_reference_orca_high_l.py`, including h- and i-dominated virtual orbitals and `6-31G(d)`). Shells beyond i (`l >= 7`, such as k shells) are parsed by letter and refused cleanly with `UnsupportedBasisError`.

## 5.7.0 — 2026-12-12

- Raman depolarization ratios are shown. ORCA prints them beside the Raman activity ("Mode freq (cm**-1) Activity Depolarization"): 0.527709 / 0.165439 / 0.749965 for the H2O modes at 1637.77 / 3788.26 / 3882.78 cm-1 (activities 6.782360 / 77.087211 / 36.701474, `h2o_raman.out`). The Frequencies mode list has a Depolarization column next to Raman (0.5277 / 0.1654 / 0.7500), only for jobs that print one, and the Raman stick CSV reads `Raman Shift (cm-1),Activity (Å⁴/amu),Depolarization` with the unrounded ratios. The column is found from the table header, as the activity is, so ORCA 5 and 6 layouts both work; the parsed key is `raman_depol`. ([#70](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/70))
- The IRC path is shown. ORCA's IRC output prints an "IRC PATH SUMMARY" table but no geometries along the path, which it writes to `<name>_IRC_Full_trj.xyz`; the summary is now read into `irc_path` (step, energy, dE, max and RMS gradient, TS mark) and, when the trajectory beside the output has one frame per point with the same energies, each point takes its geometry from it. For `hcn_irc.out` that is 68 points from the HCN end (-93.300413 Eh, point 1) through the TS (-93.224280 Eh, point 34) to the HNC end (-93.278634 Eh, point 68). The Trajectory button opens an "IRC Path" window with the relative energy profile, the TS marked in the step label ("Step 34/68 | TS | 199.88861308 kJ/mol (Abs: -93.2242795914 Eh)") and in a TS column of its CSV; playback and GIF export work when the geometries were read, and the profile is shown alone without them. A trajectory that does not match the summary is not used, and the status bar says why. For an output with optimization steps too, the window asks which to show. `parse FILE` prints `IRC:  68 points, TS at point 34 (-93.224280 Eh), ends -93.300413 Eh (point 1) and -93.278634 Eh (point 68)` and where the geometries came from, the job list counts the IRC points, and `xyz FILE --all` writes the 68 points with the trajectory's energies (`IRC point 34  E = -93.224279591410 Eh  TS`); without the trajectory it says that the file was not found beside the output. The help and README say again what `--all` writes for an IRC. NEB path summaries are read as before. ([#71](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/71))

## 5.6.3 — 2026-12-12

- The Atomic Charges window and its CSV export dropped the atomic spin populations of open-shell Mulliken and Loewdin analyses, all earlier versions. ORCA prints them beside the charges ("MULLIKEN ATOMIC CHARGES AND SPIN POPULATIONS"): 1.000000 on each O of triplet O2 (`o2_triplet_pop.out`, `o2-opt_orb.out`), but the Mulliken and Loewdin tables showed only Idx, Atom and Charge and the CSV read `Index,Atom,Charge`, while Hirshfeld and MBIS showed their Spin column. Both tables now have the Spin column (1.0000 per O) and the CSV `Index,Atom,Charge,Spin`; charges were and are unchanged. Re-export the Mulliken or Loewdin CSV of an open-shell job if you need its spin populations. ([#67](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/67))
- `xyz FILE --all` was documented, in the README and in `xyz --help`, as writing "the points of a scan or IRC", 5.2.1 to 5.6.2; nothing reads ORCA's IRC path, and on a real IRC output (`hcn_irc.out`, 68 points) the command stopped with "has no optimisation, scan or IRC steps". An ORCA IRC output holds no geometries along the path, which ORCA writes to `<name>_IRC_Full_trj.xyz` itself; the help, the error and the README now say so. ([#68](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/68))
- New reference tests against real ORCA 6.1.1 output (`tests/test_feature_reference_orca.py`): H2O frequencies 1637.77 / 3788.26 / 3882.78 cm-1 with IR 55.06 / 4.80 / 26.26 km/mol and Raman activities 6.782360 / 77.087211 / 36.701474 (window 6.78 / 77.09 / 36.70, stick CSV unrounded); the HCN/HNC transition state shows the final frequency job's single imaginary mode, -1122.05 cm-1 (not -774.06 cm-1 from the starting Hessian), in the mode list, the imaginary count, the Thermochemistry window (G = -93.23453854 Eh) and the command line; its IRC output yields only the TS point (-93.2242795914 Eh); triplet O2 gives <S**2> 2.009065 and spin 1.000000 (Mulliken, Loewdin) and 0.999999 (Hirshfeld, MBIS) per O.

## 5.6.2 — 2026-12-12

Correctness release.

- **Wrong results, all earlier versions: the SCF Trace window and its CSV export dropped the first iterations of every ORCA 6 SCF run after the first one.** ORCA 6 prints its "Starting incremental Fock matrix formation" note under the DIIS table's header, and the trace took the next header, the SOSCF one. In `acetone-opt.out` optimization cycle 2 started at iteration 3 (iterations 1 and 2, -192.8952785858 and -192.8953690229 Eh, were missing); the ethane scan sample lost 56 of 227 iterations over 14 of its 36 SCF runs (8 printed iterations became 4), and cycle 2 of `o2-opt_orb.out` lost iterations 1 to 4. Every SCF run of every sample now matches the printed iterations. ORCA 5 outputs were not affected. **Re-export SCF trace CSV files and figures of ORCA 6 optimizations and scans.** ([#63](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/63))
- **Wrong results, all earlier versions: the NMR table showed J couplings without their sign.** ORCA prints J(H1,H2) = -12.003 Hz for methane (`nmr-coupling-test.out`); the J column, Copy Table and the table CSV read `H2=12.0`, and merged groups averaged the absolute values. The column now shows `H2=-12.0` and merged groups average the signed values; only the 0.1 Hz display cutoff uses |J|. The simulated multiplets are unchanged. **Re-copy or re-export NMR tables that list couplings.** ([#64](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/64))
- **Wrong label, 5.2.0 to 5.6.1: `parse FILE` called ORCA's FINAL SINGLE POINT ENERGY the "SCF energy".** For MP2, coupled-cluster and excited-state jobs that is the correlated or excited-state total, not the SCF energy: `mp2-test.out` showed `SCF energy:  -76.1621234984 Eh`, the MP2 total, where the SCF energy is -75.9609839786 Eh; `ccsd-test.out` showed the CCSD(T) total and `benzene-opt-vex.out` the excited-state total. The line now reads `Energy:      -76.1621234984 Eh (final single point)`, as the Properties window labels it. The value itself was right. **Recheck any SCF energy taken from the command-line summary of a post-HF or TD-DFT job.** ([#65](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/65))
- New reference test against real ORCA output with an effective core potential (HI, def2-TZVP, 28 core electrons of iodine replaced; `tests/test_mo_reference_orca_ecp.py`): C^T S C of the parsed orbitals deviates from the identity by 1.7e-6, the dialog's cubes match orca_plot's to 2.2e-6 (relative L2, exact grid), the Molden file's orbitals match the output's to 5e-7, and HOMO/LUMO are rows 12 and 13 with 26 electrons. No code change was needed.

## 5.6.1 — 2026-12-12

Correctness release.

- **Wrong results, all earlier versions: UV-Vis and CD spectra in nm cut off long-wavelength bands**, because the range around bands broadened in cm⁻¹ was a fixed 50 nm. A 700 nm state with a 3000 cm⁻¹ FWHM was shown and exported only from 650 to 750 nm, cut at 69% and 76% of its height, and the curve ended at 800 nm whatever manual range was set. The range is now worked out in cm⁻¹. **Re-export CSV files and figures of visible or near-infrared spectra.** ([#58](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/58))
- **Wrong results, all earlier versions: saved NMR merges from an earlier result were applied unchecked.** When another molecule was calculated under the same name in the same folder, its old `-nmr_peak_info.json` groups could average a carbon with a hydrogen (a peak at -58.80 ppm instead of 2.65 and 2.57 ppm), count atoms that no longer exist, and turn a doublet into a triplet. Groups that name a missing atom or mix elements are now ignored and logged. **Reopen NMR results whose folder held a merge file from an earlier job of the same name.** ([#59](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/59))
- The final stationary-point energy of an optimization was lost when the final evaluation printed more than 1500 lines before it (a larger molecule), so the converged frame dropped out of the Trajectory window and the XYZ export. The search now runs to the end of that section and no longer reaches into a later cycle. ([#60](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/60))
- The pure d(x²−y²) function used 0.866025 for √3/2 (norm 0.9999991). The effect on cube values was under 1e-6 relative, so nothing needs to be regenerated.

## 5.6.0 — 2026-12-12

Correctness release.

- **Wrong results, all earlier versions: MO isosurfaces and cube files were wrong for basis sets with f or g functions** (def2-TZVP, def2-QZVP, cc-pVTZ and larger). ORCA's f(±3), g(±3) and g(±4) functions are the negatives of the standard real solid harmonics the engine evaluates, and their coefficients were used unchanged. Occupied and frontier orbitals of light-atom molecules barely change (under 2% of the isosurface), but virtual orbitals are wrong, often beyond recognition: on def2-QZVP benzene, `C^T S C` deviated from the identity by up to 580 instead of 8e-6. The coefficients are now converted when the output is read, the same way the Molden Analyzer reads `orca_2mkl` files, and a test checks the orthonormality of real orbitals. **Regenerate cube files and figures made from such basis sets.** ([#43](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/43))
- **Wrong results, all earlier versions: the highest virtual orbitals of about a third of all jobs got extra coefficients** when ORCA's last MO block had one or two columns: population-analysis rows were read as coefficients, and the MO window refused those orbitals. ([#44](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/44))
- **Wrong results, all earlier versions: ORCA 5 length-gauge CD spectra were all zero**, because that table's title has no "ELECTRIC DIPOLE". **Re-plot or re-export ORCA 5 CD spectra.** ([#45](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/45))
- **Wrong results, all earlier versions: every output was flagged as an NEB**, because ORCA's header credits its NEB authors, so a leftover `<name>_MEP_trj.xyz` beside any output replaced its structure and steps. ([#46](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/46))
- **Wrong results, all earlier versions: open-shell NBO charges were the beta-spin populations.** They now come from the spin-summed table. ([#47](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/47))
- **Wrong results, all earlier versions: ghost atoms (`H:`, ZA = 0) were treated as hydrogens** in the 3D structure and its bond perception, in the dipole arrow's anchor, and in the command line's XYZ export. ([#48](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/48))
- **Wrong results, all earlier versions: relaxed scans showed each converged point twice** in "All Trajectory", the convergence graph and the Forces slider, the first time before cycle 1 (41 frames instead of 36 in the ethane scan sample). ([#49](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/49))
- **Wrong results, all earlier versions: "Reload from File" in the Forces window replaced an earlier job of a multi-job output with the last job**, under the earlier job's name. ([#50](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/50))
- **Wrong results, all earlier versions: simulated NMR spectra drew wrong peak heights**, because the grid was coarser than the default 1 Hz lines (a 3:1 pair came out 2.8:1; 13C lines could drop to 8% of their height). The simulated-spectrum CSV had the same values. **Re-export simulated spectra.** ([#54](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/54))
- **IR and Raman bands were drawn √2 narrower than the Sigma setting.** Sigma is now the Gaussian standard deviation, as for TD-DFT since 3.x, so bands are √2 wider than before at the same setting. ([#55](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/55))
- The energy diagram picked the wrong HOMO and LUMO with fractional occupations; it now uses the MO table's 0.1 threshold. ([#52](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/52))
- The NBO detail window numbered hybrid atoms from 0 under NBO's 1-based header. ([#51](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/51))
- The MO table converted Hartree to eV with 27.2114 instead of CODATA 27.211386, visible only for deep core levels. ([#53](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/53))
- The TD-DFT broadening box rounded eV values to 2 decimals (3000 cm⁻¹ became 2984 cm⁻¹). ([#56](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/issues/56))

## 5.5.2 — 2026-12-11

- The analyzer keeps its light look when the operating system is in dark mode. The main window and every analysis dialog opened from it had turned black, with some menu, label and button text drawn white on light backgrounds and unreadable.

## 5.5.1 — 2026-12-10

- **Frequencies window: real vibrations could be hidden, 5.5.0 and earlier.** The mode list hid the first six (or five) modes whenever all of them were within 20 cm-1, taking them for translations and rotations. For a linear molecule whose lowest vibration is within 20 cm-1, that vibration was hidden with the five 0.00 modes, a small imaginary one included. Only the leading modes ORCA prints as exactly 0.00 (its projected translations and rotations) are now hidden, so every vibration is listed.
- The note on imaginary modes smaller than 10 cm-1 now reads "may be numerical noise; check the mode" instead of "likely numerical noise": a small imaginary mode is often noise, but only looking at the mode or reoptimising along it tells.

## 5.5.0 — 2026-12-10

- **Wrong results, 3.11.0 to 5.4.1: imaginary modes smaller than 10 cm-1 were not counted.** A mode ORCA flags as `***imaginary mode***` (for example -4.7 cm-1) was dropped from `imaginary_freq_count`, from `n_imaginary` in `jobs`, from the CLI summary and from the status label, so a structure with a small imaginary mode was reported as a minimum. Every negative frequency is now counted, as ORCA flags it and as cclib reports it; ORCA's projected translations and rotations are printed as 0.00 and are not negative. Recheck any minimum whose frequencies were read with an affected version.
- New `thermal.imaginary_freqs` and `jobs[].imaginary_freqs` list every imaginary frequency; `soft_imaginary_count` / `n_soft_imaginary` count those above -10 cm-1. The CLI summary, the status label and the Thermochemistry window list the values and mark the small ones as likely numerical noise. `IMAGINARY_FREQ_THRESHOLD` now only sets that mark.

## 5.4.1 — 2026-12-09

- NICS Analysis hands the file to the ORCA NICS Analyzer through its public `open_file()` (NICS Analyzer 0.8.2 and later) instead of its private functions, so a later NICS release cannot break the hand-off by renaming them. Older NICS releases are still opened the previous way.

## 5.4.0 — 2026-12-05

- **Wrong results, 4.0.2 to 5.3.3: triplet states were dropped.** A TD-DFT/TDA run with triplets returned only its singlets. Now every state is returned. Each state carries `mult`, read from `Mult n`, the SINGLETS/TRIPLETS header, or else the ground state. This works with ORCA 6's continued numbering and with older outputs that restart triplets at STATE 1. Triplets of a closed-shell run keep zero strengths, and the spectrum window still shows the ground-state multiplicity only.
- **Wrong results, all earlier versions: ghost atoms (`H:`, e.g. NICS points) were counted as hydrogens**, so the formula and atom count were wrong (C22H30O4 instead of C22H12O4 with 18 ghosts) and ghost shieldings were listed as H nuclei. Ghosts are now read from ZA = 0 in the A.U. coordinate table. `atom_ghost` flags them beside `atoms`, every NMR shielding entry has `ghost`, and `nics` lists the ghost points with NICS = -sigma. The summary formula and atom count leave them out, and the NMR window shows real nuclei only.
- **Wrong results, 4.1.3 to 5.3.3: multi-job outputs (`$new_job`, compound jobs) from ORCA 6 mixed jobs.** The job isolation added in 4.1.3 did not recognise ORCA 6's `$$$ JOB NUMBER n $$$` banner, so a summary could pair one job's SCF energy with another job's Gibbs energy. The banner is now recognised. Top-level keys hold the last job only. `jobs` summarises every job (keywords, energy, <S**2>, optimisation, thermochemistry, counts). The summary marks values with `[job N]` and lists each job. `parse FILE --job N` reports an earlier job, and the window shows a job selector for multi-job files.

## 5.3.3 — 2026-12-05

- Dipole moment: in earlier versions the 3D arrow was drawn reversed by default, pointing opposite to the printed vector. It now points the same way. New Anchor choice (geometric centroid, center of mass, center of nuclear charge, coordinate origin) and Position choice (arrow centered on the anchor, tail at it, or head at it).
- Code formatted with ruff; no behaviour change.

## 5.3.2 — 2026-11-23

- README restructured like the GAMESS and Gaussian READMEs.

## 5.3.1 — 2026-11-23

- README: new screenshots taken beside the MoleditPy window, with animations.

## 5.3.0 — 2026-11-19

- Thermochemistry: an Energy unit selector (Eh, kcal/mol, kJ/mol, eV) converts every energy row; copy and CSV export follow the shown unit. The Property column fits its text, so the dialog is narrower.

## 5.2.3 — 2026-11-19

- Thermochemistry: separate Value and Unit columns; any cell selection can be copied.

## 5.2.2 — 2026-11-19

- README: document the command line, with `python -m` alongside `moleditpy -r`.

## 5.2.1 — 2026-11-18

- Command line: new `xyz` command writes the final structure, or every step with `--all`.

## 5.2.0 — 2026-11-18

- Command line: new `parse` command for `moleditpy --run-plugin` prints a summary or, with `--json`, the parsed data. Optimisation convergence is reported on its own line, and partial (still running) output is accepted.

## 5.1.1 — 2026-11-18

- NBO: in 5.1.0 tables stopped at atom 100 and dropped their last row, so molecules above 100 atoms had incomplete NBO results. Fixed.

## 5.1.0 — 2026-11-15

- NBO: the remaining NBO sections are parsed and shown in Bond Analysis.

## 5.0.7 — 2026-11-14

- Declare PySide6-Essentials instead of PySide6 as the dependency.

## 5.0.6 — 2026-11-05

- A dropped file is taken as a copy and opened after the drop returns.

## 5.0.5 — 2026-10-30

- The mouse wheel scrolls settings dialogs instead of changing the control under the pointer.
- README pages use the shared MoleditPy manual layout.

## 5.0.4 — 2026-10-23

- Adopt the versioned shared maintenance tools; Zenodo drafts are kept and resumed after a failed archive.
- Tests add independent MO amplitude and UHF export references.

## 5.0.3 — 2026-10-22

Mostly affects incomplete or unusual outputs:

- Energy components lost their exponent (-2.1e-4 read as -2.1).
- Merged atom labels shifted the Hirshfeld and MBIS columns onto the wrong atoms; an empty charge scheme inherited another scheme's charges.
- A trajectory step could borrow the next step's coordinates; gradient numbering mixed 0- and 1-based atoms.
- A malformed frequency row shifted IR, Raman and normal-mode associations by one mode.
- TD-DFT states without a summary row were placed at wavelength 0.
- Analyzer window lifecycle fixes.

## 5.0.2 — 2026-10-21

- Fix MO generation callbacks.

## 5.0.1 — 2026-10-20

- Fix ORCA structure parsing on Python 3.9; declare the supported Python range.

## 5.0.0 — 2026-10-19

- MoleditPy 5: the plugin uses PySide6 and supports MoleditPy 5.x.
- Audited first-party code is licensed LGPL-3.0-or-later.

## 4.1.3 — 2026-10-11

From an audit of ten findings (issue #9):

- **Wrong results: MO coefficient rows were dropped when fixed-width numbers touched** (a negative sign filling the gap). Benzene lost rows in 6 orbitals; large basis sets lost many. Cubes for those orbitals were refused, or wrong.
- **Wrong results: multi-job files took the basis set from the first job and the coefficients from the last**, so orbitals were drawn from a mismatched basis.
- **Wrong results: open-shell orbitals and <S**2> of an earlier job survived into a later restricted job.** Final results are now isolated from preceding jobs (but see 5.4.0: ORCA 6's banner was still missed).
- The energy diagram could load another job's cube file from the same folder.
- TD-DFT stick CSV export wrote the broadened curve's values instead of the oscillator strengths (23,150,000 instead of 0.1).
- The Force viewer showed an invented 0.0 energy for cycles without one.
- A reused parser kept data from the previous file.
- The charge legend colours disagreed with the atom colours.
- NMR coupling simulation lost the frequency ratio of two-letter nuclei; deleting the active custom reference left stale shifts.

## 4.1.2 — 2026-10-09

- NMR: a completed coupling simulation was shown as cancelled.

## 4.1.1 — 2026-10-09

- XYZ trajectories: a non-positive atom count hung the loader; scientific notation in comments was mangled.
- NMR: merges were lost when saving them failed.
- A stale MEP sidecar file could replace the loaded geometry; it is now loaded only for NEB results. Closed MO windows no longer process generation results.

## 4.1.0 — 2026-10-01

- NMR: coupling simulation is off by default, cancellable, and runs off the UI thread.
- Zenodo archiving no longer invents an "updated" date and resumes leftover drafts.

## 4.0.2 — 2026-09-23

- **Wrong results: outputs holding several runs mixed them.** IR, Raman and normal modes could come from an earlier run; NMR took the first summary instead of the last; TD-DFT merged states across runs, triplets overwrote singlets of the same number, and SOC states overwrote spin-free ones. Repeated sections now take the last block.
- **Wrong results: relaxed scans paired each step's energy with the unrelaxed geometry.**
- Any negative frequency counted as imaginary.
- The MO margin was labelled Bohr but used as Angstrom.
- The energy diagram could load another molecule's cube file.
- Files in cp1252/latin-1 were decoded as UTF-16 garbage; malformed rows crashed loading.
- Close (accept) left isosurfaces and labels behind and did not save settings on Qt 6.3 and later.

## 4.0.1 — 2026-09-22

- MoleditPy compatibility badge; more tests.

## 4.0.0 — 2026-09-19

- Internal restructuring: the parser is split into four mixins and the NMR dialog into merge/plot/export mixins; settings share one read-merge-write helper; status messages go through one helper.
- Every caught error is logged with the operation that failed; broad exception handlers are narrowed or justified.
- Trajectory callbacks are guarded against a closed dialog.

## 3.15.6 — 2026-09-18

- Test coverage reported to Codecov.

## 3.15.5 — 2026-09-15

- No changes recorded.

## 3.15.4 — 2026-08-25

- The analyzer window opens 600 px to the right of the main window.

## 3.15.2 — 2026-08-25

- The analyzer window opens to the right of the main window, not at the top left.

## 3.15.1 — 2026-08-25

- The analyzer window opens offset from the main window instead of centered.

## 3.15.0 — 2026-08-23

- Optional NICS Analysis entry in the Analysis menu, opening the ORCA NICS Analyzer when it is installed.

## 3.14.2 — 2026-08-15

- Fix the loading progress dialog staying on screen after loading finishes.

## 3.14.1 — 2026-08-15

- Progress is shown while loading and reloading, and the file is named in the main window title.

## 3.14.0 — 2026-08-12

- Frequencies: each vibrational mode's dipole change on its own tab.
- Spectrum axes stay wired when a replot finds no data.
- Releases are archived to Zenodo automatically.
- MO evaluation cross-checked between def2-SVP and def2-QZVP.

## 3.13.3 — 2026-07-31

- Compare MOs: Refresh button; the window opens on the right orbitals.

## 3.13.2 — 2026-07-31

- Compare MOs: the comparison redraws live, and each cube records how it was built.

## 3.13.1 — 2026-07-31

- Compare MOs: slots fill from the table selection or the frontier orbitals; Sync Iso button.

## 3.13.0 — 2026-07-31

- New Compare MOs window.

## 3.12.2 — 2026-07-31

- The plugin version is stamped into generated cubes, and a Regenerate option rebuilds existing ones, so cubes from before 3.12.0 (wrong f/g shapes) can be found and replaced.
- Settings saving hardened.

## 3.12.1 — 2026-07-31

- **Wrong results, all earlier versions: shells the engine could not evaluate were skipped silently**, so every later shell read the wrong slice of coefficients and the orbital drawn was wrong but plausible. Such basis sets are now refused.

## 3.12.0 — 2026-07-31

Correctness release.

- **Wrong results, all earlier versions: f and g orbital isosurfaces had the wrong shape.** The f-shell normalization ignored how angular momentum was spread across the axes, so five of seven f components were not spherical harmonics (f(z³) nodal cone 28.6° instead of 39.23°); g components had inconsistent norms (g(+2) about twice g(+1)). Only basis sets with f or g functions are affected; s, p and d orbitals were always correct. **Regenerate cube files and figures made from such basis sets.** The tables are now derived and checked against scipy's spherical harmonics in CI.
- **Wrong results, all earlier versions: Raman spectra showed depolarization ratios, not activities.** The `(cm**-1)` token in the header shifted the column lookup by one, affecting the plot, the mode table and both CSV exports. ORCA 4-style IR tables read the TX column for the same reason. **Re-export Raman data.**
- CD spectrum CSV export dropped every negative band; the plot on screen was correct.
- Cube files flagged as Angstrom were converted from Bohr anyway, inflating the isosurface 1.89 times.
- ORCA 5 and earlier TD-DFT tables without an eV column read wavenumbers as eV when the detailed state block was absent.
- Mayer rows with fewer columns vanished; charge columns were taken from the first atom only; HOMO was found by electron count, wrong for fractional occupations.
- Reopening the analyzer left atom picking dead.

## 3.11.1 — 2026-07-29

- Multi-data-set cube files are de-interleaved.

## 3.11.0 — 2026-07-29

- **Wrong results: dipole components were atomic units labelled Debye** (2.54 times too small).
- **Wrong results: TD-DFT spectrum broadening was √2 too narrow** (a 3000 cm⁻¹ setting drew 2121 cm⁻¹).
- **Wrong results: J-couplings were divided by the theoretical pair count**, collapsing multiplets (for example J/6 for a methyl group).

## 3.10.3 — 2026-07-22

- Frequencies window size adjusted.

## 3.10.2 — 2026-07-21

- Analyzer dialogs never closed.

## 3.10.1 — 2026-07-18

- MO CSV export shifted every column one place left and dropped the Hartree column. Re-export MO tables made with earlier versions.
- NMR: platinum no longer inherits phosphorus's default axis range.
- Test coverage raised to 80%.

## 3.10.0 — 2026-07-16

- NMR: merging could delete the wrong peak groups or wipe the saved merge file; Esc closes every analysis dialog through its normal close path.
- Settings files are written atomically.
- MO cubes with a negative atom count (DSET_IDS block) are supported.

## 3.9.2 — 2026-07-15

- Fix 3D picking offset on Retina/HiDPI screens.

## 3.9.1 — 2026-07-11

- NMR: fix a merge crash on missing atom symbols; shift values on 3D labels (opt-in); explicit merge saving with a prompt on close.
- Corrupt cube grids are reported instead of loaded silently.

## 3.9.0 — 2026-07-08

- Status bar load summary with termination status, and a persistent imaginary-mode indicator.
- XYZ trajectory energy labels and malformed coordinates no longer crash.

## 3.8.4 — 2026-07-06

- The camera resets when a file is loaded by drop or opener.

## 3.8.3 — 2026-07-06

- Atom colour overrides are cleared on every new file load.
- NBO perturbation energies and hybrids were read from the first block, not the final one.
- Spin contamination summary moved from Atomic Charges to SCF Trace.

## 3.8.2 — 2026-07-06

- Fix a document-reset gap, faster charge colouring, first/last navigation in trajectories.

## 3.8.1 — 2026-07-04

- Release of 3.8.0's changes.

## 3.8.0 — 2026-07-04

- The 3D camera is not refitted when an analysis dialog opens.
- README and LICENSE are included in the release package.

## 3.7.0 — 2026-06-30

- The SCF trace stopped at the first SOSCF separator line, so later iterations were missing.

## 3.6.9 — 2026-06-28

- Energy diagram: symmetric electron-arrow shifting for UKS and RKS.

## 3.6.8 — 2026-06-28

- Energy diagram: electron arrows shift apart on overlapping orbital levels.

## 3.6.7 — 2026-06-28

- Existing cube files in `_cubes` subdirectories are found instead of regenerated.

## 3.6.6 — 2026-06-28

- Frequencies: manual displacement slider, double-click reset, default scale 1.0; bond drawing fallback for charged molecules.

## 3.6.5 — 2026-06-27

- Faster loading from a directory.

## 3.6.4 — 2026-06-27

- Tooltips, and cleanup of sub-dialogs.

## 3.6.3 — 2026-06-27

- Convergence graph plots the absolute energy change.

## 3.6.2 — 2026-06-27

- Housekeeping only.

## 3.6.1 — 2026-06-27

- Convergence graph layout: larger plot area, markers beside the Y axes.

## 3.6.0 — 2026-06-27

- Forces: modeless convergence-threshold graph with one Y axis per metric and a metric dropdown; follows running jobs.
- Dummy atom handling fixed.

## 3.5.1 — 2026-06-27

- Logging goes through the application's logging setup.

## 3.5.0 — 2026-06-27

- Help > About menu.

## 3.4.6 — 2026-06-26

- An analyzer opened without a file shows "No file loaded".

## 3.4.5 — 2026-06-26

- The menu entry moved to Extensions > ORCA Result Analyzer.

## 3.4.4 — 2026-06-26

- The analyzer can be opened without a file.

## 3.4.3 — 2026-06-26

- A folder or file can be dragged onto the window.

## 3.4.2 — 2026-06-26

- Select from Directory menu; dummy-atom bond fix.

## 3.4.1 — 2026-06-26

- Opening or reloading an output no longer marks the project modified.

## 3.4.0 — 2026-06-26

- DA, DU, X: and unknown dummy atom labels are handled when loading the 3D structure.

## 3.3.1 — 2026-06-26

- Fix an IndexError in the trajectory window when there are no steps.

## 3.3.0 — 2026-06-25

- ORCA run status shown in the window; Open Output button and menu.

## 3.2.1 — 2026-06-25

- Plot picks and clicks respond to the left button only.

## 3.2.0 — 2026-06-24

- New parsers: <S**2> spin contamination, dispersion correction, Mayer bond orders, NBO orbitals, hybrids and E(2) perturbation, post-HF energy components (MP2, CCSD(T)).
- Analysis menu with Bond Analysis and Properties panels, 3D highlighting and copyable tables.
- **Wrong results, all earlier versions: open-shell (UHF/UKS) orbitals were read as restricted.** Alpha orbitals were mislabelled and beta orbitals silently dropped, so HOMO/LUMO and MO diagrams were wrong for every radical, triplet or unrestricted job. Now split correctly; CHELPG and RESP charge headers match real ORCA output.

## 3.1.1 — 2026-06-22

- Internal cleanup.

## 3.1.0 — 2026-06-22

- Lint fixes; releases tagged by pushing a version tag.

## 3.0.0 — 2026-06-20

- MoleditPy 4: all host access goes through the PluginContext API; supported MoleditPy is 4.x.

## 2.6.0 — 2026-06-16

- UI usability: the TD-DFT info header stays at the top; MO rendering no longer mismatches after toggling controls.

## 2.5.4 — 2026-05-26

- Relaxed scans: scan coordinates did not match the trajectory steps; zero-energy points are filtered.

## 2.5.3 — 2026-04-30

- NMR selection visualisation fixed.

## 2.5.2 — 2026-04-23

- NMR 3D atom picking fixed; it works independently of Select Mode.

## 2.5.1 — 2026-04-23

- Fix a launch issue.

## 2.5.0 — 2026-04-23

- Optimisations include the FINAL ENERGY EVALUATION step.
- **Wrong results: the dipole magnitude was the atomic-unit value shown as Debye** (1.097 instead of 2.787 for the test molecule).
- Long file paths no longer widen the window; the directory is elided, never the file name.

## 2.4.1 — 2026-04-15

- Fix a parse error in the parser.

## 2.4.0 — 2026-04-15

- Bond orders are determined on load and when an animation stops; the 3D view resets to the final structure when a non-trajectory analysis opens.
- Bug and performance fixes across the analyzer modules.
- Headless test suite and CI.

## 1.7.3 — 2026-03-01

- NMR: nmrsim controls are always shown, greyed out with a tooltip when it is missing.

## 1.7.2 — 2026-02-20

- Fix CSV export.

## 1.7.1 — 2026-02-20

- Frequencies: Unscaled preset.

## 1.7.0 — 2026-02-20

- Improved Frequencies dialog.

## 2.3.1 — 2026-04-11

- No release notes.

## 2.3.0 — 2026-04-11

- No release notes.

## 2.2.0 — 2026-04-10

- NMR dialog fixed.

## 2.1.1 — 2026-04-06

- No release notes.

## 2.1.0 — 2026-04-04

- No release notes.

## 2.0.0 — 2026-04-02

- Updated for MoleditPy 3.0.0.

## 1.6.6 — 2026-02-17

- MO dialog numbering starts from 0.

## 1.6.5 — 2026-02-17

- Dialog management fixed; a crash when copying the MO keyword fixed.

## 1.6.4 — 2026-02-11

- IR unit fixed.

## 1.6.3 — 2026-02-10

- No release notes.

## 1.6.2 — 2026-02-10

- No release notes.

## 1.6.1 — 2026-02-10

- TD-DFT logic fixed further.

## 1.6.0 — 2026-02-10

- TD-DFT logic fixed.

## 1.5.2 — 2026-02-10

- IR graph interaction.

## 1.5.1 — 2026-02-06

- Window title updates fixed.

## 1.5.0 — 2026-02-02

- UKS orbital bug fixed (see 3.2.0: beta orbitals were still dropped until then).
- Interactive orbital dialog.

## 1.4.1 — 2026-02-01

- No release notes.

## 1.4.0 — 2026-02-01

- J-coupling processing with the optional `nmrsim` package.

## 1.3.0 — 2026-01-31

- NEB results supported.

## 1.2.2 — 2026-01-31

- No release notes.

## 1.2.1 — 2026-01-31

- No release notes.

## 1.2.0 — 2026-01-31

- ORCA 4 and 5 supported in addition to ORCA 6.

## 1.1.0 — 2026-01-31

- No release notes.

## 1.0.0 — 2026-01-30

- No release notes.

## 0.6.2 — 2026-01-30

- No release notes.

## 0.6.1 — 2026-01-29

- No release notes.

## 0.6.0 — 2026-01-29

- No release notes.

## 0.5.0 — 2026-01-28

- No release notes.

## 0.4.0 — 2026-01-28

- No release notes.

## 0.3.0 — 2026-01-28

- No release notes.

## 0.2.0 — 2026-01-27

- No release notes.

## 0.1.0 — 2026-01-27

- First release.
