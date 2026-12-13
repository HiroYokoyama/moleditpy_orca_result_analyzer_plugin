"""
tests/test_orca7_outputs.py

The ORCA 7.0.0 counterparts of the 6.1.1 feature-reference checks
(tests/test_feature_reference_orca.py), against the real outputs in
tests/sample_outputs/feature_reference/orca7_*/ and
mo_reference/orca7_h2o_ccpv5z/:

- orca7_h2o_raman/h2o_raman7.out: H2O PBE Opt Freq Raman (the new !Raman
  keyword; B3LYP native is rejected for Raman), E = -76.272683820009 Eh.
  The 7.0 RAMAN SPECTRUM table appends six polarizability-derivative
  columns (axx..ayz) after Depolarization; activity 7.237601 / 76.631671 /
  36.254641 and depolarization 0.532865 / 0.162414 / 0.750000 at
  1607.87 / 3689.59 / 3788.79 cm-1 must still come from their own columns.
- orca7_h2o_raman_elprop/h2o_raman_elprop.out: the legacy %elprop Polar
  route, same job as the 6.1 fixture, E = -76.321269062181 (6.1.1 gave
  -76.321269061983), Raman activity 6.782305 / 77.087259 / 36.701458.
- orca7_hcn_ts_irc/hcn_irc.out: IRC from the HCN <-> HNC TS, path summary
  from the HCN end (-93.300420) through the TS (-93.224280, point 13) to
  the HNC end (-93.278653), 29 points, geometries from
  hcn_irc_IRC_Full_trj.xyz.
- mo_reference/orca7_h2o_ccpv5z/h2o_mo.out: RHF cc-pV5Z with printed MOs
  and basis, E = -76.067090831691, 201 orbitals over 51 shells. C^T S C
  over every printed orbital (as in test_mo_orthonormality) pins the MO
  sign convention: with the parser's f/g sign flips the deviation is
  2.2e-5, undoing them it is 35, so 7.0 kept ORCA's convention.
- orca7_benzene_cube/: B3LYP def2-TZVP, E = -232.183250304573, with
  ORCA-written HOMO (MO 20) / LUMO (MO 21) / electron-density cubes on a
  60^3 grid, and basis+MOs printed (90 shells, 222 orbitals). The MO
  cubes integrate to |psi|^2 = 0.99999; the density cube integrates to
  40.42 of benzene's 42 electrons (the box truncates the tails). The
  analyzer engine evaluated on ORCA's cube grid reproduces ORCA's cube
  values: correlation 0.99999999995 (HOMO) / 0.99999999996 (LUMO), max
  deviation 4.4e-6 / 5.0e-6, RMS 1.1e-7, sign agreement 1.0 wherever
  |psi| > 1e-4 -- the printed-coefficient rounding level.
- orca7_h2o_moist / orca7_h2o_cpcm / orca7_h2o_mp2: final energies
  -76.436338476452 / -76.436627719466 / -76.313006245777; the MOIST and
  MP2 component lines must not hijack the last-wins final energy.
- orca7_o2_triplet/o2_triplet.out: triplet O2 UHF def2-TZVP Opt,
  E = -149.687763141327, <S**2> = 2.040741, Mulliken spin 1.0 per O.
- orca7_benzene_tddft/benzene_tddft.out: B3LYP def2-TZVP TDDFT, 5 singlet
  roots from 5.425256 eV (228.5 nm); FINAL SINGLE POINT ENERGY is the
  first excited state's total (-231.983875803959), as in 6.1 outputs.
- orca7_benzene_nmr/benzene_nmr.out: GIAO shieldings, C 49.063-49.174 ppm,
  H 24.245-24.255 ppm, E = -232.183250304573.
  (TDDFT and NMR are separate jobs: combined, the CIS job type rejects
  GIAO NMR at input check.)
"""

import os
import sys
import unittest
from unittest.mock import MagicMock

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
import test_mo_orthonormality as _orth
from _parser_loader import load_standalone_parser

CLI = gui_harness.load_isolated("cli")
F = gui_harness.load_isolated("freq_analysis")
V = gui_harness.load_isolated("vis")

_REF = os.path.join(os.path.dirname(__file__), "sample_outputs", "feature_reference")
_MO_REF = os.path.join(os.path.dirname(__file__), "sample_outputs", "mo_reference")
_RAMAN7 = os.path.join(_REF, "orca7_h2o_raman", "h2o_raman7.out")
_ELPROP = os.path.join(_REF, "orca7_h2o_raman_elprop", "h2o_raman_elprop.out")
_IRC = os.path.join(_REF, "orca7_hcn_ts_irc", "hcn_irc.out")
_IRC_FULL = os.path.join(_REF, "orca7_hcn_ts_irc", "hcn_irc_IRC_Full_trj.xyz")
_CUBE_DIR = os.path.join(_REF, "orca7_benzene_cube")
_CUBE = os.path.join(_CUBE_DIR, "benzene_cube.out")
_MOIST = os.path.join(_REF, "orca7_h2o_moist", "h2o_moist.out")
_CPCM = os.path.join(_REF, "orca7_h2o_cpcm", "h2o_cpcm.out")
_MP2 = os.path.join(_REF, "orca7_h2o_mp2", "h2o_mp2.out")
_O2 = os.path.join(_REF, "orca7_o2_triplet", "o2_triplet.out")
_MO = os.path.join(_MO_REF, "orca7_h2o_ccpv5z", "h2o_mo.out")
_TDDFT = os.path.join(_REF, "orca7_benzene_tddft", "benzene_tddft.out")
_NMR = os.path.join(_REF, "orca7_benzene_nmr", "benzene_nmr.out")

_ALL = [_RAMAN7, _ELPROP, _IRC, _CUBE, _MOIST, _CPCM, _MP2, _O2, _MO, _TDDFT, _NMR]

_CACHE = {}


def _data(path):
    if path not in _CACHE:
        _CACHE[path] = CLI.parse_file(path)
    return _CACHE[path]


def _tree_rows(dlg, ncols=5):
    tree = dlg.tree
    return [
        [tree.topLevelItem(i).text(c) for c in range(ncols)]
        for i in range(tree.topLevelItemCount())
    ]


class VersionAndTermination(unittest.TestCase):
    def test_all_fixtures_are_orca_7_0_0(self):
        for path in _ALL:
            with self.subTest(fixture=os.path.basename(path)):
                self.assertEqual(_data(path)["version"], "7.0.0")

    def test_termination(self):
        for path in _ALL:
            with self.subTest(fixture=os.path.basename(path)):
                self.assertEqual(
                    _data(path)["termination_status"], "Terminated normally"
                )


class H2ORaman7(unittest.TestCase):
    def test_energy_and_frequencies(self):
        d = _data(_RAMAN7)
        self.assertEqual(d["scf_energy"], -76.272683820009)
        vib = [(f["freq"], f["ir"], f["raman"]) for f in d["frequencies"][6:]]
        self.assertEqual(
            vib,
            [
                (1607.87, 47.43, 7.237601),
                (3689.59, 2.23, 76.631671),
                (3788.79, 19.68, 36.254641),
            ],
        )
        self.assertEqual([f["freq"] for f in d["frequencies"][:6]], [0.0] * 6)
        self.assertEqual(d["thermal"]["imaginary_freq_count"], 0)

    def test_depolarization_ratios_are_read(self):
        # The appended axx..ayz columns must not shift this column.
        d = _data(_RAMAN7)
        self.assertEqual(
            [f["raman_depol"] for f in d["frequencies"][6:]],
            [0.532865, 0.162414, 0.75],
        )
        self.assertNotIn("raman_depol", d["frequencies"][0])

    def test_frequency_window_rows(self):
        d = _data(_RAMAN7)
        dlg = F.FrequencyDialog(
            MagicMock(), d["frequencies"], d["atoms"], d["coords"], MagicMock()
        )
        self.assertEqual(dlg.tree.headerItem().text(5), "Depolarization")
        self.assertEqual(
            [row[4:] for row in _tree_rows(dlg, 6)],
            [["7.24", "0.5329"], ["76.63", "0.1624"], ["36.25", "0.7500"]],
        )


class H2ORamanElprop(unittest.TestCase):
    def test_energy_and_frequencies(self):
        d = _data(_ELPROP)
        self.assertEqual(d["scf_energy"], -76.321269062181)
        vib = [(f["freq"], f["ir"], f["raman"]) for f in d["frequencies"][6:]]
        self.assertEqual(
            vib,
            [
                (1637.77, 55.06, 6.782305),
                (3788.28, 4.8, 77.087259),
                (3882.78, 26.26, 36.701458),
            ],
        )
        self.assertEqual(
            [f["raman_depol"] for f in d["frequencies"][6:]],
            [0.527719, 0.165438, 0.749966],
        )


class HCNIrc7(unittest.TestCase):
    def test_path_summary(self):
        path = _data(_IRC)["irc_path"]
        self.assertEqual([p["step"] for p in path], list(range(1, 30)))
        self.assertEqual(
            [(p["step"], p["energy"], p["de_kcal"]) for p in path if p["ts"]],
            [(13, -93.22428, 0.0)],
        )
        self.assertEqual(
            (path[0]["energy"], path[0]["de_kcal"], path[0]["max_grad"], path[0]["rms_grad"]),
            (-93.30042, -47.778376, 0.000322, 0.00015),
        )
        self.assertEqual((path[-1]["energy"], path[-1]["de_kcal"]), (-93.278653, -34.119645))
        self.assertEqual(min(p["energy"] for p in path), -93.30042)

    def test_geometries_come_from_the_full_trajectory(self):
        d = _data(_IRC)
        self.assertEqual(d["irc_trj_file"], "hcn_irc_IRC_Full_trj.xyz")
        self.assertEqual(os.path.normpath(d["irc_trj_path"]), os.path.normpath(_IRC_FULL))
        self.assertTrue(all(point["coords"] for point in d["irc_path"]))


class H2OMo7(unittest.TestCase):
    def test_mos_and_basis_parsed(self):
        d = _data(_MO)
        self.assertEqual(d["scf_energy"], -76.067090831691)
        self.assertEqual(len(d["basis_set_shells"]), 51)
        self.assertEqual(len(d["mo_coeffs"]), 201)

    def test_sign_convention_unchanged_in_orca_7(self):
        parser = load_standalone_parser().OrcaParser()
        with open(_MO, encoding="utf-8") as handle:
            parser.load_from_memory(handle.read(), _MO)
        data = parser.data
        shells = [
            {
                "type": s["l"],
                "center": np.array(s["origin"], float) / _orth._BOHR,
                "exps": np.array(s["exps"], float),
                "coeffs": np.array(s["coeffs"], float),
                "cartesian": bool(s.get("cartesian", False)),
            }
            for s in data["basis_set_shells"]
        ]
        engine = _orth.ENGINE.BasisSetEngine(shells)
        overlap = _orth._overlap_matrix(_orth._basis_functions(engine))
        mos = list(data["mo_coeffs"].values())
        signed = np.array([_orth._coefficients(mo) for mo in mos]).T
        self.assertEqual(signed.shape, (engine.n_basis, len(mos)))
        deviation = np.abs(signed.T @ overlap @ signed - np.eye(len(mos))).max()
        self.assertLess(deviation, _orth._TOLERANCE)
        # Undoing the parser's flips gives ORCA's own convention; if 7.0
        # had changed it, this is the side that would be orthonormal.
        undo = parser.orca_component_signs()
        unsigned = np.array([_orth._coefficients(mo, undo) for mo in mos]).T
        deviation = np.abs(unsigned.T @ overlap @ unsigned - np.eye(len(mos))).max()
        self.assertGreater(deviation, 1.0)


class FinalEnergies7(unittest.TestCase):
    """Last-wins must land on FINAL SINGLE POINT ENERGY, not a component."""

    def test_moist(self):
        self.assertEqual(_data(_MOIST)["scf_energy"], -76.436338476452)

    def test_cpcm(self):
        self.assertEqual(_data(_CPCM)["scf_energy"], -76.436627719466)

    def test_mp2(self):
        self.assertEqual(_data(_MP2)["scf_energy"], -76.313006245777)


class O2Triplet7(unittest.TestCase):
    def test_energy_spin_and_population(self):
        d = _data(_O2)
        self.assertEqual(d["scf_energy"], -149.687763141327)
        self.assertEqual(d["spin_s2"]["actual"], 2.040741)
        self.assertEqual(d["spin_s2"]["ideal"], 2.0)
        mulliken = d["charges"]["Mulliken"]
        self.assertEqual([row["spin"] for row in mulliken], [1.0, 1.0])
        self.assertEqual([row["charge"] for row in mulliken], [0.0, -0.0])


class BenzeneCube7(unittest.TestCase):
    """ORCA-written cubes through the viewer's own cube reader (vis)."""

    @classmethod
    def setUpClass(cls):
        cls.reader = V.CubeVisualizer.__new__(V.CubeVisualizer)

    def _cube(self, name):
        path = os.path.join(_CUBE_DIR, name)
        with open(path, encoding="utf-8") as handle:
            header = [next(handle) for _ in range(3)]
        meta = self.reader._parse_cube(path)
        volume = abs(float(np.linalg.det(np.array(meta["vectors"]))))
        return header, meta, np.asarray(meta["data"], float), volume

    def test_output_parses(self):
        d = _data(_CUBE)
        self.assertEqual(d["scf_energy"], -232.183250304573)
        self.assertEqual(len(d["atoms"]), 12)
        self.assertEqual(len(d["basis_set_shells"]), 90)
        self.assertEqual(len(d["mo_coeffs"]), 222)

    def test_mo_cubes_are_normalised(self):
        for name, index in (("benzene_homo.cube", 20), ("benzene_lumo.cube", 21)):
            with self.subTest(cube=name):
                header, meta, data, volume = self._cube(name)
                self.assertEqual(
                    header[1].strip(), f"Molecular orbital {index} of operator 0"
                )
                self.assertEqual(int(header[2].split()[0]), -12)
                self.assertEqual(meta["dims"], (60, 60, 60))
                self.assertEqual(len(data), 60**3)
                # 0.99999 measured for both.
                self.assertAlmostEqual(float((data**2).sum() * volume), 1.0, places=3)

    def test_density_cube_integral(self):
        header, meta, data, volume = self._cube("benzene_eldens.cube")
        self.assertEqual(header[1].strip(), "Total electron density")
        self.assertEqual(int(header[2].split()[0]), 12)
        self.assertEqual(meta["dims"], (60, 60, 60))
        # 42 electrons, but the 60^3 box truncates the density tails:
        # 40.42 measured. Pin the measured value, not the electron count.
        self.assertAlmostEqual(float(data.sum() * volume), 40.42, delta=0.05)


class BenzeneTddft7(unittest.TestCase):
    def test_excited_states(self):
        d = _data(_TDDFT)
        # FINAL SINGLE POINT ENERGY after TDDFT is the first excited
        # state's total energy, ground (-232.183250304573) + 0.199375 au.
        self.assertEqual(d["scf_energy"], -231.983875803959)
        states = d["tddft"]
        self.assertEqual([s["state"] for s in states], [1, 2, 3, 4, 5])
        self.assertEqual(
            [(s["energy_ev"], s["energy_nm"]) for s in states],
            [
                (5.425256, 228.5),
                (6.304153, 196.7),
                (7.26112, 170.8),
                (7.267695, 170.6),
                (7.635379, 162.4),
            ],
        )
        self.assertEqual(states[0]["osc"], 1.69e-07)
        self.assertTrue(all(s["mult"] == 1 for s in states))


class BenzeneNmr7(unittest.TestCase):
    def test_shieldings(self):
        d = _data(_NMR)
        self.assertEqual(d["scf_energy"], -232.183250304573)
        rows = d["nmr_shielding"]
        self.assertEqual(len(rows), 12)
        self.assertEqual(
            [(r["atom_idx"], r["atom_sym"], r["shielding"]) for r in rows],
            [
                (0, "C", 49.174),
                (1, "C", 49.063),
                (2, "C", 49.063),
                (3, "C", 49.174),
                (4, "C", 49.063),
                (5, "C", 49.063),
                (6, "H", 24.255),
                (7, "H", 24.245),
                (8, "H", 24.245),
                (9, "H", 24.255),
                (10, "H", 24.245),
                (11, "H", 24.245),
            ],
        )


def _engine_for(path):
    parser = load_standalone_parser().OrcaParser()
    with open(path, encoding="utf-8") as handle:
        parser.load_from_memory(handle.read(), path)
    shells = [
        {
            "type": s["l"],
            "center": np.array(s["origin"], float) / _orth._BOHR,
            "exps": np.array(s["exps"], float),
            "coeffs": np.array(s["coeffs"], float),
            "cartesian": bool(s.get("cartesian", False)),
        }
        for s in parser.data["basis_set_shells"]
    ]
    return parser, _orth.ENGINE.BasisSetEngine(shells)


def _coeffs(parser, mo):
    return np.array(
        [c["coeff"] for c in parser.data["mo_coeffs"][f"{mo}_restricted"]["coeffs"]],
        float,
    )


class EngineCube7(unittest.TestCase):
    """Analyzer-generated cube values from the 7.0 fixtures.

    Engine evaluation of the 7.0 h2o_mo coefficients is normalised on a
    grid: HOMO (MO 4) integrates to 0.99977 over a 12-bohr box at
    0.2-bohr spacing. The LUMO (MO 5) reaches 0.97326; cc-pV5Z virtuals
    are diffuse and the box truncates them.

    benzene_cube.out printed basis+MOs (Print[P_Basis] 2), so the engine
    can be evaluated on ORCA's own cube grid and compared pointwise
    with ORCA's cube values: HOMO correlation 0.99999999995, max
    deviation 4.4e-6, RMS 1.11e-7; LUMO correlation 0.99999999996, max
    deviation 5.0e-6, RMS 1.07e-7; sign agreement 1.0 at every point
    with |psi| > 1e-4. That is the rounding of the printed coefficients
    (and of the cube values), and it also pins the sign convention in
    real space: a flipped f/g convention would show up here.
    """

    def test_engine_mo_values_are_normalised(self):
        parser, engine = _engine_for(_MO)
        axis = np.linspace(-6, 6, 61)
        spacing = axis[1] - axis[0]
        grid = np.array(np.meshgrid(axis, axis, axis, indexing="ij")).reshape(3, -1).T
        for mo, expected in ((4, 0.99977), (5, 0.97326)):
            with self.subTest(mo=mo):
                values = engine.evaluate_mo_on_grid(mo, grid, _coeffs(parser, mo))
                integral = float((values**2).sum() * spacing**3)
                self.assertAlmostEqual(integral, expected, delta=0.001)

    def test_engine_cube_matches_orca_cube(self):
        parser, engine = _engine_for(_CUBE)
        self.assertEqual(engine.n_basis, 222)
        reader = V.CubeVisualizer.__new__(V.CubeVisualizer)
        for name, mo in (("benzene_homo.cube", 20), ("benzene_lumo.cube", 21)):
            with self.subTest(cube=name):
                meta = reader._parse_cube(os.path.join(_CUBE_DIR, name))
                self.assertFalse(meta["is_angstrom"])  # ORCA writes bohr
                # Cube data is z-fastest: index rows run x slowest, so
                # this grid lines up point for point with meta["data"].
                indices = np.indices(meta["dims"]).reshape(3, -1).T
                grid = np.asarray(meta["origin"], float) + indices @ np.array(
                    meta["vectors"], float
                )
                values = engine.evaluate_mo_on_grid(mo, grid, _coeffs(parser, mo))
                reference = np.asarray(meta["data"], float)
                deviation = values - reference
                correlation = float(np.corrcoef(values, reference)[0, 1])
                significant = np.abs(reference) > 1e-4
                sign_agreement = float(
                    np.mean(
                        np.sign(values[significant])
                        == np.sign(reference[significant])
                    )
                )
                # Measured: correlation 0.99999999995 / 0.99999999996,
                # max deviation 4.4e-6 / 5.0e-6, RMS 1.11e-7 / 1.07e-7.
                self.assertGreater(correlation, 0.999999999)
                self.assertEqual(sign_agreement, 1.0)
                self.assertLess(float(np.abs(deviation).max()), 1e-5)
                self.assertLess(float(np.sqrt(np.mean(deviation**2))), 2e-7)


if __name__ == "__main__":
    unittest.main()
