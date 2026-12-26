# MoleditPy ORCA Result Analyzer Plugin

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20726011.svg)](https://doi.org/10.5281/zenodo.20726011)
[![Tests](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/actions/workflows/tests.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/actions/workflows/tests.yml)
[![codecov](https://codecov.io/gh/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/graph/badge.svg)](https://codecov.io/gh/HiroYokoyama/moleditpy_orca_result_analyzer_plugin)
[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)
[![](https://img.shields.io/static/v1?label=Sponsor&message=%E2%9D%A4&logo=GitHub&color=%23fe8e86)](https://github.com/sponsors/HiroYokoyama)
[![GitHub tag](https://img.shields.io/github/v/tag/HiroYokoyama/moleditpy_orca_result_analyzer_plugin?label=version)](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/tags)
[![GitHub Downloads](https://img.shields.io/github/downloads/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/total)](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin/releases)

A plugin for MoleditPy that reads ORCA output (`.out`) and presents it as analysis
windows: orbitals, vibrational modes, spectra, charges, bonding and optimization
paths.

This plugin is an independent project and is not affiliated with or endorsed by the
ORCA developers or FACCTs. You need your own copy of ORCA to produce the files it
reads.

## Screenshots

The analyzer works beside the MoleditPy window rather than inside a viewer of its
own. Pick an orbital, a normal mode or an optimization step, and MoleditPy's 3D view
follows: orbitals as isosurfaces, modes as arrows and animation, steps as geometries.

![Benzene HOMO, evaluated from the MO coefficients in the output and drawn in MoleditPy](img/mo.gif)

| Normal mode animation | Optimization playback |
|---|---|
| ![Acetone normal mode animated in the 3D view](img/freq.gif) | ![Acetone optimization played back step by step](img/opt.gif) |

**Main window**: a button for each common analysis, enabled when the output holds the
data. The **Analysis** menu has these and the rest.

![MoleditPy with the ORCA Result Analyzer and its Analysis menu open on a benzene job](img/main.png)

| Molecular orbitals | Compare MOs |
|---|---|
| ![Benzene HOMO](img/mo.png) | ![Benzene HOMO as a surface and LUMO as a wireframe in one view](img/mo_compare.png) |

| Electrostatic potential | Spin density |
|---|---|
| ![Electrostatic potential of benzene on the 0.002 density surface](img/esp.png) | ![Spin density of the benzene radical cation](img/spin_density.png) |

| Density of states | VCD spectrum |
|---|---|
| ![Density of states of benzene](img/dos.png) | ![VCD spectrum of hydrogen peroxide](img/vcd.png) |

| Frequencies | Atomic charges |
|---|---|
| ![Acetone IR-active mode with displacement vectors](img/freq.png) | ![Acetone Mulliken charges as atom colors and labels](img/charge.png) |

| Optimization | TD-DFT |
|---|---|
| ![Acetone optimization energy profile](img/opt.png) | ![Benzene absorption spectrum](img/tddft.png) |

| NMR | Convergence thresholds |
|---|---|
| ![Ethyl acetate 1H spectrum with the J-coupling multiplets and the shifts on the protons](img/nmr.png) | ![Gradient and step criteria across the optimization](img/conv_threshold.png) |

All taken from the jobs in `tests/sample_outputs`, except the convergence-threshold graph.

## Features

- **SCF trace**: energy against iteration, all SCF cycles of the job as one continuous plot,
  each from its first DIIS iteration through the SOSCF/TRAH steps to convergence.
- **Molecular orbitals**: energy levels with HOMO/LUMO marked, and 3D isosurfaces with
  s to i shells, smooth shading and saved color presets. **Compare MOs** shows up to
  four orbitals in one view, each with its own colors, isovalue, opacity and style,
  and generates missing cubes on demand; **Sync Iso** puts every slot on Orbital 1's
  contour level.
- **Optimization and scan**: energy against step or scanned coordinate, absolute or
  relative, in kJ/mol, kcal/mol, eV or Eh, with an optional log scale. Click a point
  to show that geometry; play the path and export it as a GIF.
- **IRC path**: the points of ORCA's IRC PATH SUMMARY, from one end through the TS
  (marked in the step label and the CSV) to the other, as a relative energy profile.
  The output holds no geometries along the path; they are read from ORCA's
  `<name>_IRC_Full_trj.xyz` beside it, when its frames match the summary, so the
  path can be stepped through, played and exported as a GIF. Without that file the
  profile is shown alone.
- **Forces**: gradient vectors for every step, with auto scaling, and RMS/MAX gradient
  and step against ORCA's criteria. **Analysis > Convergence Thresholds**
  opens the graph of the criteria directly.
- **Atomic charges**: Mulliken, Loewdin, Hirshfeld, Mayer, CHELPG, MBIS, RESP and NBO,
  shown as atom colors and labels in the 3D view; open-shell Mulliken, Loewdin,
  Hirshfeld and MBIS tables also list the atomic spin populations.
- **Electron density, spin density and electrostatic potential (ESP)** in a window of
  their own, each with its own isovalue, colors, opacity and grid. The potential is
  mapped on an isosurface of the electron density, with a choice of color maps and an
  adjustable range. They are computed from the printed orbitals, so they need the same
  keywords as the orbitals, and finished results are
  reused until **Regenerate** is pressed.
- **Density of states** (total) from the orbital energies, with alpha and beta mirrored.
- **Dipole moment** as a vector on the structure.
- **Frequencies**: normal modes with IR intensities, Raman activities and Raman
  depolarization ratios (when ORCA prints them), animated with displacement vectors;
  stick and broadened IR/Raman/VCD spectra (the Raman stick CSV carries the
  depolarization ratios); GIF export.
- **Thermochemistry**: electronic energy, ZPE, enthalpy and Gibbs energy, with optional
  vibrational, rotational and translational contributions, in Eh, kcal/mol, kJ/mol or eV.
- **TD-DFT**: excited states with simulated absorption and CD spectra, also of the
  spin-orbit corrected states; spin-orbit matrix elements and natural transition
  orbitals as tables.
- **Vibronic spectra (ESD)**: absorption, fluorescence and phosphorescence with their
  Franck-Condon and Herzberg-Teller parts, and the rate constant. The curve is read
  from the `.spectrum` file beside the output.
- **EPR and Mössbauer**: g-matrix, zero-field splitting, hyperfine couplings, electric
  field gradient, quadrupole splitting, density at the nucleus and exchange coupling J.
  The isomer shift is not computed, as it needs a calibration for the method used.
- **Conformers (GOAT)**: energies and Boltzmann populations; selecting a conformer draws
  it when the `.finalensemble.xyz` file lies beside the output.
- **Interaction energies**: EDA-NOCV and local energy decomposition (LED).
- **Solvation**: energy terms and settings of CPCM, SMD and MOIST, and the GSOLV summary.
- **NMR**: shieldings as stick spectra per nucleus against TMS, CDCl3, DMSO-d6 or custom
  references, J-coupling multiplets when ORCA prints the couplings (needs `nmrsim`;
  the table's J column keeps ORCA's sign, the multiplets use |J|),
  merging of equivalent atoms, and two-way highlighting between peaks and atoms.
- **Bond analysis**: Mayer bond orders, NBO orbitals with hybridization, and E(2)
  donor-acceptor energies; selecting a row highlights its atoms.
- **Post-HF energies and properties**: reference, MP2/CCSD correlation and (T) energies,
  <S**2>, dispersion corrections, rotational constants, quadrupole moment,
  polarizability, hyperpolarizability and timings.
- **NICS** (optional): **Analysis > NICS Analysis...** passes the open file to the
  ORCA NICS Analyzer plugin when it is installed.

Open a file through **File > Open**, by dropping it on MoleditPy or the analyzer
window, or from **Extensions > ORCA Result Analyzer**. Dropping a folder opens a
picker of the outputs in it. All analysis windows are modeless, tables copy with
`Ctrl+C`, and presets, NMR references and saved merges are remembered (a saved
merge that names a missing atom or mixes elements, for example one left by an
earlier job of the same name, is ignored).
Holding `Shift` turns some buttons of the main window into a second one, for example
MO Analysis into Density / ESP.
Shortcuts: `Ctrl+O` open, `Ctrl+D` select from directory, `Ctrl+R` reload,
`Ctrl+W` close.

## Keywords to request from ORCA

Geometries and energies need nothing extra. Orbitals, densities and the ESP need the
basis set and MO coefficients:

```text
%output
  Print[P_Basis] 2  # Required for Basis Set parsing
  Print[P_Mos] 1    # Ensure MO coefficients are printed
end
```

J-coupling multiplets in NMR need the couplings:

```text
! NMR

%eprnmr
  NUCLEI = ALL H {SHIFT, SSALL} # Required for J-coupling (nmrsim)
end
```

## Command line

The analyzer also runs without a window, so a
script, a batch job or a remote shell can read an output file directly. No
editor and no Qt window is opened.

```bash
moleditpy -r orca_result_analyzer parse job.out                 # summary
moleditpy -r orca_result_analyzer parse job.out --json          # every parsed value, as JSON
moleditpy -r orca_result_analyzer parse job.out --json -s thermal -s frequencies
moleditpy -r orca_result_analyzer xyz job.out -o final.xyz      # final structure
moleditpy -r orca_result_analyzer xyz job.out --all -o path.xyz # every step, one frame each
```

`moleditpy -r` needs MoleditPy 5.3.0 or later. `-r` is short for
`--run-plugin`; `moleditpy --list-plugins` shows the installed
plugins that can be run this way. `python -m` works just as well, from the
folder that contains the `orca_result_analyzer` folder (your plugins folder, or a checkout of
this repository), with the Python MoleditPy is installed in, and needs no
MoleditPy launcher:

```bash
python -m orca_result_analyzer parse job.out
```

`FILE` is an ORCA output file (`.out`).

| Command | What it does |
|---|---|
| `parse FILE` | Prints a summary: program version, termination, formula, charge and multiplicity, final single-point energy (`FINAL SINGLE POINT ENERGY`: the MP2, CCSD(T) or excited-state total where the job computes one, not the SCF energy), <S**2>, HOMO/LUMO gap, dipole, steps and whether an optimisation converged, the IRC path (points, TS and end energies, and whether its geometries were read), frequencies with the number of imaginary modes, Gibbs energy, excited states, NMR, charges and NBO, each only when the file has it. The last line lists the sections present. |
| `parse FILE --json` | Prints the parsed data the analysis windows read, as JSON. `-s NAME` (repeatable) keeps only those top-level sections; `--indent N` sets the indent. |
| `parse FILE --job N` | Reports job N of a compound or `$new_job` run instead of the last; works with and without `--json`. |
| `xyz FILE` | Writes the final structure as XYZ in Angstrom, with the final single-point energy in the comment line. |
| `xyz FILE --all` | Writes a multi-frame XYZ: the points of a scan, otherwise the points of an IRC path, otherwise every optimisation cycle, each with its energy in the comment line. An IRC output holds no geometries along the path; they are read from ORCA's `<name>_IRC_Full_trj.xyz` beside it (the name the output prints), and without that file the command says so. |

**Multi-job outputs** (`$new_job`, compound jobs). The top-level keys hold
the **last job only**; nothing is carried over from an earlier job, so after
`Opt Freq` followed by `NMR` the top-level `thermal` and `frequencies` are
empty. `jobs` lists every job of the run as
`{index, keywords, scf_energy, spin_s2, optimized, thermal, n_frequencies,
n_imaginary, n_excited_states, n_nmr_shieldings, n_irc_points}` (a single entry for an
ordinary file), and `--job N` gives one job's full data. The summary tags its
values with `[job N]` and lists each job. In the window, a job selector
appears under the file information for such files.

**Ghost atoms** (`H:` in the input, e.g. NICS probe points) stay in `atoms`
and `coords` so atom indices keep matching the output; `atom_ghost` is a
parallel list of booleans, every `nmr_shielding` entry has `ghost`, and `nics`
lists the ghost points as `{atom_idx, nics, coords}` with `nics` = −σ. The
summary formula and atom count leave ghosts out, and the NMR window shows real
nuclei only.

**TD-DFT** states carry `mult`. A run with triplets returns singlets and
triplets alike; states whose multiplicity differs from the ground state
(triplets of a closed-shell run) keep zero oscillator and rotatory strengths,
and the spectrum window shows only the ground-state multiplicity.

Every command takes `-o PATH` to write a file instead of standard output.
The exit status is 0 on success, 1 when the file cannot be read, is not ORCA
output or has nothing to write, and 2 for a usage error such as an unknown
section.

## Installation
Download from [Plugin Explorer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?q=ORCA+Result+Analyzer).  

Ensure the `orca_result_analyzer` folder is placed in your MoleditPy plugins directory.

## Requirements
- **MoleditPy**: Version 5.0.0 or higher, below 6.0.0.
- **ORCA Output**: Supports ORCA 5, 6, and 7 `.out` files (verified against ORCA 5.0.4, 6.1.1, and 7.0.0; ORCA 4-style IR/TD-DFT layouts are also handled). Basis set info (`Print[P_Basis] 2`) is required for MO Cube generation.
- **Dependencies**: `rdkit`, `matplotlib`, `Pillow` (PIL), and `pyvista` (for 3D vectors). `nmrsim` is optional (for J-coupling simulation). 

## Development

Run the test suite with `python run_tests.py` (it forwards any pytest
arguments). Use that wrapper rather than calling `pytest` directly — it
disables third-party plugin autoload so local runs match CI.

Tests run on Python 3.9–3.13 and 3.15 with no Qt binding installed; the dialogs are
exercised headlessly through `tests/gui_harness.py`. CI reports coverage on
every run, with a target of **above 80%**.

See [tests/README.md](tests/README.md) for how the suite is organised, the Qt
harness, and the sample ORCA files it parses; [CONTRIBUTING.md](CONTRIBUTING.md)
for the contribution workflow.

[docs/MO_CALCULATION.md](docs/MO_CALCULATION.md) documents how molecular
orbitals are evaluated — basis-function normalization, the spherical-harmonic
component tables, and how to verify a change to them numerically rather than
by eye. Read it before touching `mo_engine.py`.

## Other result analyzers

- [Gaussian Result Analyzer](../../../moleditpy_gaussian_result_analyzer/): Gaussian output and formatted checkpoints
- [GAMESS Result Analyzer](../../../moleditpy_gamess_result_analyzer/): GAMESS (US) output
- [Molden Analyzer](../../../moleditpy_molden_analyzer/): Molden files from ORCA, Psi4, PySCF, Molpro, xtb and others
- [Quantum ESPRESSO Result Analyzer](../../../moleditpy_quantum_espresso_result_analyzer/): `pw.x` output and the files of the post-processing programs
- [VASP Result Analyzer](../../../moleditpy_vasp_result_analyzer/): `vasprun.xml`

## License Note on Sample Output Files

The test fixtures in `tests/sample_outputs/` are ORCA quantum chemistry output files (`.out`) generated by running [ORCA](https://orcaforum.kofo.mpg.de/) on publicly available molecular geometries (benzene, acetone).

ORCA is proprietary software distributed free for academic use under its own license. These output files are included solely as test fixtures for the parser. They are **excluded from this project's LGPL-3.0-or-later license** — they are not source code of this project and carry no additional redistribution grant beyond what the general scientific community norm considers acceptable for test data.

If you need to regenerate these files, you will need your own ORCA installation.

## License & Disclaimer

This project is licensed under the GNU Lesser General Public License v3.0 (LGPLv3) - see the [LICENSE](LICENSE) file for details. As open-source software, it is provided 'as is' without warranty of any kind, and the author assumes no responsibility or liability for the results. Although outputs have been carefully verified, users are strongly encouraged to independently check and validate them for critical applications (such as publications). If you encounter any bugs, please open an issue.




## Licensing scope

First-party code in this migration is LGPL-3.0-or-later. See [LICENSE](LICENSE), [COPYING](COPYING) and [dependency/provenance terms](LICENSING.md). Third-party components and historical releases retain their own terms.
