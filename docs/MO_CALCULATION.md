# How Molecular Orbitals Are Evaluated

Reference for `orca_result_analyzer/mo_engine.py`, which evaluates molecular orbitals parsed from ORCA `.out` files on a 3-D grid and writes Gaussian `.cube` files.

The goal is that anyone changing the MO engine or parser can verify correctness numerically against independent references rather than by eye — see [Verification and reference agreement](#5-verification-and-reference-agreement-s-through-i).

## 1. Overview and supported shells

A molecular orbital is evaluated as a linear combination of atom-centred contracted Gaussian basis functions:

```
psi_i(r) = sum_mu  C[mu][i] * phi_mu(r)
```

`C` comes from ORCA's `MOLECULAR ORBITALS` block (`parser_electronic.parse_mo_coeffs`, requiring `!PrintMOs` or `Print[P_MOs] 1`), and each `phi_mu` is built from the `BASIS SET IN INPUT FORMAT` block (`parser_electronic.parse_basis_set`, requiring `!PrintBasis` or `Print[P_Basis] 2`). `BasisSetEngine.evaluate_mo_on_grid` evaluates `psi_i(r)` over the 3-D grid.

### Supported shell types (`S` through `I`)

ORCA uses pure spherical harmonics for all `l >= 2`. `_precompute_shells` folds contraction coefficients, primitive normalizations, and angular weights into one coefficient array per component. `mo_engine.py` is the canonical engine shared by the MoleditPy analyzers (ORCA / Gaussian / GAMESS Result Analyzer, Molden Analyzer), vendored byte-identically in each (the cube branding is assigned to `mo_engine.ANALYZER_NAME` in `mo_analysis` at import); it evaluates components in canonical order, so ORCA-specific conventions are adapted at the feed boundary: shells are passed with `"cartesian": False` (`MODialog.get_engine`), each p block is permuted from ORCA's `pz, px, py` print order to canonical `px, py, pz` by `[1, 2, 0]` (`mo_analysis.canonical_mo_coeffs`), and the sign convention below is converted on parse. The engine's Cartesian d–i path is for the other programs; ORCA shells never set it.

| `type` | Shell | Count | Order |
|---|---|---|---|
| 0 | S | 1 | — |
| 1 | P | 3 | `px, py, pz` (canonical; ORCA prints `pz, px, py`) |
| 2 | D (spherical) | 5 | `m = 0, +1, −1, +2, −2` |
| 3 | F (spherical) | 7 | `m = 0, +1, −1, +2, −2, +3, −3` |
| 4 | G (spherical) | 9 | `m = 0, +1, −1, …, +4, −4` |
| 5 | H (spherical) | 11 | `m = 0, +1, −1, …, +5, −5` |
| 6 | I (spherical) | 13 | `m = 0, +1, −1, …, +6, −6` |

### Refusing unsupported basis sets

Shells beyond `I` (`K` and higher, `l >= 7`) are parsed by letter (`_SHELL_L` covers `S P D F G H I K`) so the engine refuses them by name:

- `_precompute_shells` raises `UnsupportedBasisError` instead of skipping the shell (skipping leaves `start_idx` misaligned and silently shifts every later MO coefficient).
- `mo_analysis` also checks `len(coeffs) == engine.n_basis` and refuses mismatches with an explicit dialog rather than silently truncating the vector.

## 2. Mathematical formulation

### Cartesian Gaussian primitives

A primitive of angular momentum `(l, m, n)` with `L = l + m + n` is

```
g(r) = N(alpha, l, m, n) * x^l y^m z^n * exp(-alpha * r^2)
```

`_normalization_prefactor` computes `N` so that `integral |g|^2 dV = 1`:

```
N = (2*alpha/pi)^(3/4) * sqrt( (8*alpha)^L * l! m! n! / ((2l)! (2m)! (2n)!) )
```

equivalent to `(2*alpha/pi)^(3/4) * (4*alpha)^(L/2) / sqrt((2l-1)!! (2m-1)!! (2n-1)!!)`. Crucially, `N` depends on how `L` is distributed across axes — for example `N(0,0,3) / N(2,0,1) = 1 / sqrt(5)`.

### Spherical solid harmonics (`_build_sph_defs`)

Real solid harmonics `r^l Y_lm` (without Condon–Shortley phase) are written as polynomials in raw Cartesian monomials — e.g., `f(z^3) ~ 2z^3 - 3x^2 z - 3y^2 z`. Because the engine evaluates **normalized** Cartesian primitives `N(l,m,n) * x^l y^m z^n`, `_build_sph_defs` performs two steps for every `f`, `g`, `h`, and `i` component:

1. **Shape**: divide each raw monomial coefficient by `N_cart_part(l, m, n)` to recover the exact solid harmonic polynomial.
2. **Scale**: normalize the linear combination to `<phi|phi> = 1` using the closed-form intra-shell overlap in `_angular_overlap`:

```
S(a, b) = 2^L * (A-1)!! (B-1)!! (C-1)!! * N_cart_part(a) * N_cart_part(b)
```

where `A = a_x + b_x` (zero if any of `A, B, C` is odd). Only the integer polynomials are hand-written; all normalization constants are derived. The `d` table uses exact constants (`np.sqrt(3) / 2` for `d(x^2-y^2)`).

## 3. ORCA-specific conventions

### Sign convention (`ORCA_INVERTED_COMPONENTS`)

ORCA defines `m = ±3` (for `l >= 3`) and `m = ±4` (for `l >= 4`, including `h` at `l = 5` and `i` at `l = 6`) with the **opposite sign** to the standard real solid harmonics evaluated by the engine. Notably, `m = ±5` and `m = ±6` are **not** inverted in ORCA.

To keep `mo_engine.py` identical across the sibling plugins, the sign convention is applied once on parse in `parser_electronic.parse_orca_signs` using:

```python
ORCA_INVERTED_COMPONENTS = {
    3: (3, -3),
    4: (3, -3, 4, -4),
    5: (3, -3, 4, -4),
    6: (3, -3, 4, -4),
}
```

It negates those MO coefficients in place and sets `data["orca_sign_fix"] = True`. Without this conversion, `max |C^T S C - I|` reaches `580` on `def2-QZVP` benzene (`f`/`g`) and `7.82` on `cc-pV6Z` H₂O (`h`/`i`) instead of `~1e-5`. See also [PySCF #2352](https://github.com/pyscf/pyscf/issues/2352) for the same ORCA `f(±3)` sign discrepancy when comparing overlaps with libcint/PySCF.

### MO table parsing guards

- ORCA's `MOLECULAR ORBITALS` parser checks each coefficient row's AO label against `^\d+[spdfghik]` and stops at `TIMINGS` or `*` banners, preventing trailing population-analysis lines from being appended to short 1–2 column last MO blocks.
- Multi-job files isolate each job's basis set and MO table so the final job's coefficients are never paired with an earlier job's basis set or spin state.

## 4. Grid and cube output

- `CalcWorker` builds a padded bounding box around the molecule, evaluates the MO on it, and writes a Gaussian `.cube` file in **Bohr** (Z-fastest / C order; `vis._build_grid` reshapes to X-fastest / F order for PyVista `StructuredGrid`), stamping the plugin version, grid size, and margin into the second comment line.
- Every Bohr ↔ Angstrom conversion uses `0.529177249`.
- A negative voxel count on the `NX` line indicates Angstrom grid spacing; `vis._build_grid` honours that flag rather than converting unconditionally.

## 5. Verification and reference agreement (`s` through `i`)

Changes to basis functions or MO parsing must be verified numerically, never by eye:

1. **Angular shape (`tests/test_mo_engine.py`)**: Every spherical component (`d` through `i`) is compared against `scipy.special.sph_harm_y` on random unit vectors (cosine similarity = `1.000000`).
2. **Exact normalization (`tests/test_mo_engine.py`, `tests/test_port_orca.py`)**: Quadrature check plus closed-form `_angular_overlap` check to `1e-12`.
3. **Closed-form nodal cones (`tests/test_mo_engine.py`)**: `f(z^3)` at `39.23°` (`5 cos^2 theta = 3`) and `g(z^4)` at `30.56°` and `70.12°` (`cos^2 theta = (3 ± 2 sqrt(6/5)) / 7`).
4. **Analytic `C^T S C = I` and `orca_plot` / ORCA 7 cube comparison (`tests/test_mo_orthonormality.py`, `tests/test_mo_reference_orca*.py`, `tests/test_feature_reference_orca7.py`)**: Direct comparison against ORCA 6.1.1's `orca_plot` cubes (80³ grids, fixed phase, no sign flip), plus ORCA 7.0.0 `cc-pV5Z` `C^T S C = I` (`max |C^T S C - I| = 2.2e-5`) and pointwise comparison against ORCA 7.0.0's own `60³` benzene HOMO/LUMO cubes (`correlation > 0.999999999`, `max diff < 5e-6`):

| Job | Basis / shells | `max \|C^T S C - I\|` | Tested cubes (0-based MO) | rel. L2 vs `orca_plot` | Cosine similarity |
|---|---|---|---|---|---|
| `orca_nico4` | `def2-TZVP` / `def2-QZVP` (`f`, `g` on Ni, 293 / 540 MOs) | `3.3e-6` / `3.1e-6` | 41, 42, 246, 247 / 468, 471 | `1.4e-5` – `4.5e-5` | `>= 1 - 1e-9` |
| `orca_hi_ecp` | `def2-TZVP` + def2 ECP (HI, 26e⁻) | `1.7e-6` | 13, 14 | `2.2e-6` | `>= 1 - 1e-11` |
| `orca_ch2_triplet` | UKS triplet CH₂ (α & β) | `< 1e-5` | α 4, 5 / β 3, 4 | `< 5e-5` | `> 0.99999999` |
| `orca_h2o_631gd` | `6-31G(d)` (18 MOs) | `< 2e-5` | 4, 5, 10, 15 | `< 5e-5` | `> 0.99999999` |
| `orca_h2o_ccpv5z` | `cc-pV5Z` (`h`, `l=5`, 201 MOs) | `< 5e-5` | 4, 5, 99, 194 | `< 1.2e-4` | `> 0.99999999` |
| `orca_h2o_ccpv6z` | `cc-pV6Z` (`h` & `i`, `l=6`, 322 MOs) | `3.2e-5` | 4, 5, 100, 181 (`h`-max), 200, 289 (`i`-max) | `9.6e-5` (MO 289) | `0.9999999954` (MO 289) |

Residuals match the 6-decimal rounding of ORCA's printed MO table and the 6-decimal grid step in `orca_plot`'s cube header.

## 6. Historical bugs

Recorded so regressions in subtle, visually plausible failure modes stay visible:

- **Spherical `h`/`i` support and `l = 5, 6` sign convention (added in 5.8.0)**: Extended `mo_engine.py` and `ORCA_INVERTED_COMPONENTS` to `l = 5, 6` (`m = ±3, ±4` inverted, `m = ±5, ±6` uninverted).
- **`d(x^2-y^2)` 6-digit rounding (fixed in 5.6.1)**: Used `0.866025` instead of `sqrt(3)/2` (norm `0.9999991`, cube effect `< 1e-6`).
- **ORCA `f(±3)` and `g(±3, ±4)` sign convention (fixed in 5.6.0)**: Coefficients were used without sign conversion, distorting virtual orbitals and leaving `C^T S C` off by up to `580` on `def2-QZVP` benzene.
- **Extra coefficients in short last MO blocks (fixed in 5.6.0, #44)**: When ORCA's final MO block had 1–2 columns, population-analysis rows matched the column count and were appended as coefficients, causing the MO window to refuse the highest virtual orbitals.
- **Fractional HOMO/LUMO & Hartree-to-eV constant (fixed in 5.6.0, #52/#53)**: Energy diagram used a different occupation threshold than the MO table's `0.1`, and `27.2114` was used instead of CODATA `27.211386`.
- **Touching MO coefficients and multi-job mixing (fixed in 4.1.3)**: Fixed-width MO coefficients touching at a negative sign were dropped; multi-job files paired the first job's basis set with the last job's coefficients; open-shell orbitals leaked into a later restricted job.
- **`f`/`g` spherical harmonic normalization, silent shell skipping, and Angstrom cubes (fixed in 3.12.0–3.12.2)**: Hand-typed `f` tables ignored `N(l,m,n)` topology differences (`f(z^3)` nodal cone `28.6°` instead of `39.23°`); `g` tables had unequal norms (`g(+2)` ≈ 2× `g(+1)`); unsupported shells were skipped silently (`3.12.1`); Angstrom-flagged cubes were converted from Bohr anyway (1.89× inflation); version stamping was added in `3.12.2`.
- **Open-shell UHF/UKS orbitals read as restricted (fixed in 3.2.0)**: Beta orbitals were silently dropped and alpha orbitals mislabelled.
