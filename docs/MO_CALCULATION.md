# How molecular orbitals are evaluated

Reference for `orca_result_analyzer/mo_engine.py`, which turns the basis set
and MO coefficients parsed out of an ORCA output file into values on a 3-D
grid, and then into a Gaussian cube file.

The intent is that anyone changing this file can check their work against
something other than "the picture still looks like an orbital" — see
[Verifying a change](#verifying-a-change) at the end.

## The quantity being computed

A molecular orbital is a linear combination of atom-centred basis functions:

```
psi_i(r) = sum_mu  C[mu][i] * phi_mu(r)
```

`C` comes from ORCA's `MOLECULAR ORBITALS` block (`parser.parse_mo_coeffs`),
and each `phi_mu` is a contracted Gaussian built from the `BASIS SET IN INPUT
FORMAT` block (`parser.parse_basis_set`). `BasisSetEngine.evaluate_mo_on_grid`
sums that expression over every grid point.

Everything below is about getting `phi_mu` exactly right. Getting it *nearly*
right is the failure mode this document exists to prevent: a mis-normalized
basis function still produces a plausible-looking orbital with lobes in the
right places and the right symmetry, and only reveals itself when you measure
a nodal angle.

## Primitives

A Cartesian Gaussian primitive of angular momentum `(l, m, n)` is

```
g(r) = N(alpha, l, m, n) * x^l y^m z^n * exp(-alpha * r^2)
```

`N` is `_normalization_prefactor` and makes the primitive unit-normalized
(`integral |g|^2 dV = 1`):

```
N = (2*alpha/pi)^(3/4) * sqrt( (8*alpha)^L * l! m! n! / ((2l)! (2m)! (2n)!) )
```

with `L = l + m + n`. This follows from the standard form

```
N = (2*alpha/pi)^(3/4) * (4*alpha)^(L/2) / sqrt((2l-1)!! (2m-1)!! (2n-1)!!)
```

by substituting `(2l-1)!! = (2l)! / (2^l l!)`.

**The part that matters:** `N` depends on how `L` is *distributed* across the
three axes, not just on `L`. For an f shell,

```
N(0,0,3) / N(2,0,1) = 1/sqrt(5)
```

so `z^3` and `x^2 z` are scaled differently even though both are f functions.

## Shells

A shell shares one set of exponents and contraction coefficients across all
its components. `_precompute_shells` folds the contraction coefficients, the
per-primitive `N`, and the component weight into a single coefficient array,
so evaluation is a dot product against `exp(-alpha_k r^2)` per shell.

Components per shell type, in the order ORCA emits them:

| type | shell | count | order |
|---|---|---|---|
| 0 | S | 1 | — |
| 1 | P | 3 | pz, px, py |
| 2 | D (spherical) | 5 | m = 0, +1, −1, +2, −2 |
| 3 | F (spherical) | 7 | m = 0, +1, −1, +2, −2, +3, −3 |
| 4 | G (spherical) | 9 | m = 0, +1, −1, …, +4, −4 |
| 5 | H (spherical) | 11 | m = 0, +1, −1, …, +5, −5 |
| 6 | I (spherical) | 13 | m = 0, +1, −1, …, +6, −6 |

ORCA writes spherical (`5D`/`7F`) functions for d and above in standard
output; the engine assumes this. For `l = 5` and `l = 6`, ORCA inverts the
`m = ±3, ±4` components relative to standard real solid harmonics (the same
`m` values as `l = 4`), handled in `ORCA_INVERTED_COMPONENTS`.

## Refusing what cannot be rendered exactly

Anything beyond I (K shells, `l >= 7`)
has no definitions here. `_precompute_shells` raises `UnsupportedBasisError`
rather than skipping the shell: skipping left `start_idx` unset and
`current_idx` unadvanced, so every later shell read the wrong slice of the MO
coefficient vector — a silently wrong orbital with nothing on screen to say
so.

`mo_analysis` adds a second, broader guard. ORCA prints one coefficient per
basis function, so if `len(coeffs) != engine.n_basis` the basis set that was
rebuilt is not the one the coefficients belong to — most often a shell
`parser.parse_basis_set` did not recognise, since it only matches the letters
`S P D F G H I K`. That mismatch used to be absorbed by `min(len(raw), n_basis)`,
which silently truncated the vector and left every coefficient after the gap
paired with the wrong basis function.

Both refusals surface as a dialog naming the cause. Prefer adding that kind
of guard over a best-effort render: a partially-correct orbital is
indistinguishable from a correct one by eye.

## Spherical components: the subtle part

Each spherical component is written as a weighted sum of Cartesian monomials.
For example `f(z^3)` should have the shape of the real solid harmonic

```
r^3 * Y_30  ~  z(5z^2 - 3r^2)  =  2z^3 - 3x^2 z - 3y^2 z
```

The trap is that `(2, -3, -3)` are the coefficients on the **raw monomials**,
while the engine evaluates **normalized** Cartesian functions
`N(l,m,n) * x^l y^m z^n`. Because `N(0,0,3) != N(2,0,1)`, feeding the raw
coefficients through produces a different polynomial:

```
0.894 z^3 - 3x^2 z - 3y^2 z        (wrong — not proportional to any Y_lm)
```

The nodal cone moves from 39.2° to 28.6°, and the lobe proportions are wrong.
It still renders as a recognisable f orbital.

`_build_sph_defs` handles both halves of the correction:

1. **Shape** — divide each raw coefficient by `N(l,m,n)`, recovering the
   intended polynomial in the normalized-Cartesian basis.
2. **Scale** — normalize the whole component so `<phi|phi> = 1`, using the
   exact angular overlap from `_angular_overlap`. This matches s/p/d, which
   are already unit-normalized, so components of different `l` mix correctly
   inside one MO.

The angular overlap is closed-form. For monomials `a` and `b` in the same
shell the radial part cancels, leaving

```
S(a,b) = 2^L * (A-1)!! (B-1)!! (C-1)!! * N(a) * N(b)
```

where `A = a_x + b_x` and so on, zero if any of `A`, `B`, `C` is odd. The
`2^L` is chosen so a single monomial has `S(a,a) = 1`.

Only the f and g polynomials are hand-written; every constant is derived.
This is deliberate — the f and g tables were hand-derived and wrong in two
different ways. The d table is still written out by hand, with its one
irrational constant, `sqrt(3)/2` in d(x^2-y^2), computed rather than typed.

## ORCA's sign convention

ORCA's own `m = ±3` (for `l >= 3`) and `m = ±4` (for `l >= 4`, including `h`
at `l = 5` and `i` at `l = 6`) functions are the **negatives** of the standard
real solid harmonics this engine evaluates (the same tables as the Gaussian,
GAMESS and Molden analyzers' engines). Notably, `m = ±5` and `m = ±6` are
**not** inverted in ORCA. Every other component, and the `m = 0, +1, -1, +2,
-2, ...` order, agrees.

The engine is kept identical to its siblings; the difference is resolved once,
when the output is read. `parse_orca_signs` (in `parser_electronic.py`)
negates those coefficients using `ORCA_INVERTED_COMPONENTS`, the same table the
Molden analyzer applies to files written by `orca_2mkl`, and sets
`data["orca_sign_fix"]`. So the stored coefficients of those inverted components
carry the engine's sign, not the sign ORCA printed; every other coefficient is
exactly as printed. Anything that feeds coefficients to the engine gets the
right sign without doing anything itself.

Left unconverted, the orbital still renders and still looks plausible, which
is why this survived the shape, norm and nodal-angle checks below: they test
each basis function on its own and cannot see a per-component sign
convention. Measured on the def2-QZVP benzene sample, `C^T S C` deviated from
the identity by up to 580 (0.031 among occupied orbitals) instead of 8e-6, and
on H₂O `cc-pV6Z` (322 orbitals, with `h` and `i` shells) `max |C^T S C - I|`
jumps from `3.2e-5` to `7.82` without the `l = 5, 6` sign conversion.

## Historical bugs

Both were fixed in v3.12.0. They are recorded here because both were live for
a long time and neither was visually obvious.

- **f shells** used one hand-typed scalar per component, applied to
  components mixing different `N` topologies. Five of the seven were
  distorted; m = ±2 were correct by luck, being the only ones whose monomials
  share a topology.
- **g shells** did divide by `N`, but used hand-typed angular prefactors that
  disagreed *between* components — `g(+2)` came out with about twice the norm
  of `g(+1)`, so lobes of one component dominated others in a mixed MO.

A third, harmless one was fixed in v5.6.1: d(x^2-y^2) used the typed
constant 0.866025 for `sqrt(3)/2`, leaving that function at norm 0.9999991.
Its contribution to an orbital was 4.7e-7 too small, which changed cube values
by under 1e-6 relative. The quadrature check below (4 decimal places) cannot
see an error that small; `tests/test_port_orca.py` now requires every d, f
and g component to have angular norm 1 to within 1e-12, using the exact
`_angular_overlap`.

## Grid and cube output

`CalcWorker` builds a padded bounding box around the molecule, evaluates the
MO on it, and writes a Gaussian cube. Cube geometry is in **Bohr**; the
molecule is stored in Angstrom, so the engine converts on the way in
(`mo_analysis.get_engine`) and `vis.py` converts back on the way out. A
negative voxel count on the `NX` line means the grid is already in Angstrom —
`vis._build_grid` honours that flag rather than converting unconditionally.

Cube values are written Z-fastest (C order); PyVista's `StructuredGrid`
expects points X-fastest (F order), which is why `_build_grid` reshapes and
re-flattens rather than passing the array straight through.

## Verifying a change

Anything touching the basis functions should be checked numerically, not
visually. Three checks of the functions themselves are in
`tests/test_mo_engine.py`; a fourth, against the program, is in
`tests/test_mo_orthonormality.py`:

**1. Shape against an external reference.** A pure basis function must be
radial × `Y_lm`. This is convention-independent: a program's normalization
convention fixes an overall constant per component, it cannot make the
angular part something that is not a spherical harmonic. Compare against
`scipy.special.sph_harm_y` on random directions; cosine similarity must be
1.000000 for every component.

**2. Normalization.** Every component of every shell must integrate to 1
against itself. `TestSphericalShellNormalization` does this on a spherical
quadrature grid, to 4 decimal places; `tests/test_port_orca.py` repeats it
with the exact angular overlap, to 1e-12. Unequal norms within a shell mean the same MO coefficients
produce the wrong linear combination.

**3. Nodal angles.** These have closed forms and are the most sensitive to
the errors above:

| function | condition | angle from +z |
|---|---|---|
| f(z^3) | 5cos²θ = 3 | 39.23° |
| g(z^4) | cos²θ = (3 ± 2√(6/5))/7 | 30.56°, 70.12° |

A distorted component still has the right symmetry and sign pattern, so
these angles are usually the first thing to move.

**4. Orthonormality of the program's own orbitals.** The checks above test the
engine against mathematics; only this one tests it against ORCA.
`tests/test_mo_orthonormality.py` builds the overlap matrix `S` of the engine's
basis functions analytically and requires `C^T S C = I`, to the rounding of
the printed coefficients, for every orbital of real outputs (def2-SVP for
s/p/d, def2-QZVP for f and g). A wrong component order, sign, normalization or
contraction in any shell breaks it by orders of magnitude, and it fails if the
ORCA sign conversion is removed.

## Reference agreement (s through i)

`tests/test_mo_reference_orca.py` and `tests/test_mo_reference_orca_high_l.py`
check analytic `C^T S C = I` across all orbitals and compare grid values
directly against ORCA 6.1.1's `orca_plot` cubes (fixed phase, no sign flip):

| Job | Basis / shells | `max \|C^T S C - I\|` | Tested cubes (0-based MO) | rel. L2 vs `orca_plot` | Cosine similarity |
|---|---|---|---|---|---|
| `orca_nico4` | `def2-TZVP` / `def2-QZVP` (`f`, `g` on Ni, 293 / 540 MOs) | `3.3e-6` / `3.1e-6` | 41, 42, 246, 247 / 468, 471 | `1.4e-5` – `4.5e-5` | `>= 1 - 1e-9` |
| `orca_h2o_631gd` | `6-31G(d)` (18 MOs) | `< 2e-5` | 4, 5, 10, 15 | `< 5e-5` | `> 0.99999999` |
| `orca_h2o_ccpv5z` | `cc-pV5Z` (`h`, `l=5`, 201 MOs) | `< 5e-5` | 4, 5, 99, 194 | `< 1.2e-4` | `> 0.99999999` |
| `orca_h2o_ccpv6z` | `cc-pV6Z` (`h` & `i`, `l=6`, 322 MOs) | `3.2e-5` | 4, 5, 100, 181 ($h$-max), 200, 289 ($i$-max, $\sum c_i^2=0.83$) | `9.6e-5` (MO 289) | `0.9999999954` (MO 289) |

Residuals match the 6-decimal rounding of ORCA's printed MO table and the
6-decimal grid step in `orca_plot`'s cube header.
