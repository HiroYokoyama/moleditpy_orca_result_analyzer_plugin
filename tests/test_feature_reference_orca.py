"""
tests/test_feature_reference_orca.py

Frequencies, Raman, a transition state, an IRC and open-shell population
analyses checked against real ORCA 6.1.1 output
(tests/sample_outputs/feature_reference/, hcn_ts.out gzip-compressed, contents
unchanged):

- orca_h2o_raman/h2o_raman.out: H2O B3LYP Opt NumFreq, %elprop Polar 1,
  E = -76.321269061983 Eh. IR 55.06 / 4.80 / 26.26 km/mol and Raman activity
  6.782360 / 77.087211 / 36.701474 at 1637.77 / 3788.26 / 3882.78 cm-1.
  ORCA's depolarization ratios (0.527709, 0.165439, 0.749965) have no control
  in the plugin and are not read.
- orca_hcn_ts_irc/hcn_ts.out: HCN <-> HNC OptTS Freq, E = -93.224273604750.
  The Hessian at the starting geometry prints -774.06 cm-1 as an imaginary
  mode; the final frequency job at the TS has one imaginary mode, -1122.05
  cm-1, and G = -93.23453854 Eh. Every view must show the final one.
- orca_hcn_ts_irc/hcn_irc.out: IRC from that TS (MaxIter 100), both directions
  converged, path summary from the HCN end (-93.300413) through the TS
  (-93.224280) to the HNC end (-93.278634), 68 points. The output holds no
  geometries along the path (ORCA writes them to hcn_irc_IRC_Full_trj.xyz),
  and the plugin has no IRC view: only the single point at the TS is read.
- orca_o2_triplet_pop/o2_triplet_pop.out: triplet O2 UKS B3LYP/def2-TZVP,
  E = -150.329852647454, <S**2> = 2.009065. Mulliken and Loewdin print charge
  and spin (1.000000 per O); Hirshfeld and MBIS print charge 0.000001 and
  spin 0.999999 per O (MBIS also population 7.999999).
"""

import contextlib
import csv
import gzip
import io
import os
import shutil
import sys
import tempfile
import unittest
from unittest.mock import MagicMock

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness

CLI = gui_harness.load_isolated("cli")
F = gui_harness.load_isolated("freq_analysis")
TH = gui_harness.load_isolated("thermal_analysis")
T = gui_harness.load_isolated("traj_analysis")
C = gui_harness.load_isolated("charge_analysis")

_REF = os.path.join(os.path.dirname(__file__), "sample_outputs", "feature_reference")
_RAMAN = os.path.join(_REF, "orca_h2o_raman", "h2o_raman.out")
_TS_GZ = os.path.join(_REF, "orca_hcn_ts_irc", "hcn_ts.out.gz")
_IRC = os.path.join(_REF, "orca_hcn_ts_irc", "hcn_irc.out")
_O2 = os.path.join(_REF, "orca_o2_triplet_pop", "o2_triplet_pop.out")

_CACHE = {}


def _tmpdir():
    if "tmp" not in _CACHE:
        _CACHE["tmp"] = tempfile.mkdtemp(prefix="orca_feature_ref_")
    return _CACHE["tmp"]


def tearDownModule():
    if "tmp" in _CACHE:
        shutil.rmtree(_CACHE.pop("tmp"), ignore_errors=True)


def _ts_path():
    """hcn_ts.out decompressed to a temp file, as the user would have it."""
    path = os.path.join(_tmpdir(), "hcn_ts.out")
    if not os.path.exists(path):
        with gzip.open(_TS_GZ, "rt", encoding="utf-8") as src:
            text = src.read()
        with open(path, "w", encoding="utf-8") as dst:
            dst.write(text)
    return path


def _data(path):
    if path not in _CACHE:
        _CACHE[path] = CLI.parse_file(path)
    return _CACHE[path]


def _cli(*argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            code = CLI.main(list(argv))
        except SystemExit as exc:
            code = exc.code
    return code, out.getvalue(), err.getvalue()


class _Isolated(unittest.TestCase):
    """Redirect each dialog module's settings path into a temp dir."""

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        for mod in (F, TH, T, C):
            saved = mod.__file__
            mod.__file__ = os.path.join(self._tmp.name, "mod.py")
            self.addCleanup(setattr, mod, "__file__", saved)


def _tree_rows(dlg):
    tree = dlg.tree
    return [
        [tree.topLevelItem(i).text(c) for c in range(5)]
        for i in range(tree.topLevelItemCount())
    ]


def _thermal_rows(data):
    dlg = TH.ThermalTableDialog(None, data)
    return {row[0]: row[1] for row in dlg.table_rows()}


class H2ORaman(_Isolated):
    def test_energy_and_frequencies(self):
        d = _data(_RAMAN)
        self.assertEqual(d["scf_energy"], -76.321269061983)
        vib = [(f["freq"], f["ir"], f["raman"]) for f in d["frequencies"][6:]]
        self.assertEqual(
            vib,
            [
                (1637.77, 55.06, 6.78236),
                (3788.26, 4.80, 77.087211),
                (3882.78, 26.26, 36.701474),
            ],
        )
        self.assertEqual([f["freq"] for f in d["frequencies"][:6]], [0.0] * 6)
        self.assertEqual(d["thermal"]["imaginary_freq_count"], 0)

    def test_frequency_window_rows(self):
        d = _data(_RAMAN)
        dlg = F.FrequencyDialog(
            MagicMock(), d["frequencies"], d["atoms"], d["coords"], MagicMock()
        )
        self.assertEqual(
            _tree_rows(dlg),
            [
                ["6", "1637.77", "1637.77", "55.06", "6.78"],
                ["7", "3788.26", "3788.26", "4.80", "77.09"],
                ["8", "3882.78", "3882.78", "26.26", "36.70"],
            ],
        )

    def test_raman_sticks_export_the_printed_activities(self):
        d = _data(_RAMAN)
        win = F.FreqSpectrumWindow(MagicMock(), d["frequencies"])
        win.radio_raman.setChecked(True)
        win.switch_spectrum_type()
        path = os.path.join(self._tmp.name, "sticks.csv")
        self.assertTrue(win.spectrum.save_sticks_csv(path))
        with open(path, encoding="utf-8") as fh:
            rows = list(csv.reader(fh))
        self.assertEqual(
            [(float(x), float(y)) for x, y in rows[1:]],
            [(1637.77, 6.78236), (3788.26, 77.087211), (3882.78, 36.701474)],
        )

    def test_command_line(self):
        code, out, err = _cli("parse", _RAMAN)
        self.assertEqual(code, 0, err)
        self.assertIn("Energy:      -76.3212690620 Eh (final single point)", out)
        self.assertIn("Frequencies: 3 modes, 0 imaginary", out)
        self.assertIn("Gibbs:       -76.31772738 Eh at 298.15 K", out)


class HCNTransitionState(_Isolated):
    def test_the_final_frequency_job_is_read(self):
        d = _data(_ts_path())
        self.assertEqual(d["scf_energy"], -93.22427360475)
        vib = [(f["freq"], f["ir"]) for f in d["frequencies"][6:]]
        self.assertEqual(vib, [(-1122.05, 0.0), (2090.03, 10.31), (2626.89, 150.74)])
        self.assertNotIn(-774.06, [f["freq"] for f in d["frequencies"]])

    def test_imaginary_count_and_thermochemistry(self):
        d = _data(_ts_path())
        thermal = d["thermal"]
        self.assertEqual(thermal["imaginary_freq_count"], 1)
        self.assertEqual(thermal["imaginary_freqs"], [-1122.05])
        self.assertEqual(thermal["electronic_energy"], -93.2242736)
        self.assertEqual(thermal["zpe"], 0.01074593)
        self.assertEqual(thermal["enthalpy"], -93.20975049)
        self.assertEqual(thermal["entropy"], 0.02478805)
        self.assertEqual(thermal["gibbs"], -93.23453854)
        self.assertEqual(d["jobs"][0]["n_imaginary"], 1)
        self.assertEqual(d["jobs"][0]["imaginary_freqs"], [-1122.05])

    def test_windows(self):
        d = _data(_ts_path())
        dlg = F.FrequencyDialog(
            MagicMock(), d["frequencies"], d["atoms"], d["coords"], MagicMock()
        )
        self.assertEqual(
            _tree_rows(dlg),
            [
                ["6", "-1122.05", "-1122.05", "0.00", "0.00"],
                ["7", "2090.03", "2090.03", "10.31", "0.00"],
                ["8", "2626.89", "2626.89", "150.74", "0.00"],
            ],
        )
        rows = _thermal_rows(d["thermal"])
        self.assertTrue(rows["Imaginary Frequencies"].startswith("1 (-1122."))
        self.assertEqual(rows["Gibbs Free Energy (G)"], "-93.23453854")

    def test_optimisation_steps(self):
        steps = _data(_ts_path())["scan_steps"]
        self.assertEqual(
            [(s["type"], s["energy"]) for s in steps],
            [
                ("opt_cycle", -93.2273409),
                ("opt_cycle", -93.224273516),
                ("opt_cycle", -93.224333004),
                ("opt_cycle", -93.2242842),
                ("opt_cycle", -93.224275708),
                ("opt_final", -93.22427360475),
            ],
        )
        dlg = T.TrajectoryResultDialog(MagicMock(), steps, context=MagicMock())
        self.assertEqual(dlg.energies[-1], -93.22427360475)
        self.assertEqual(len(dlg.steps), 6)

    def test_command_line(self):
        code, out, err = _cli("parse", _ts_path())
        self.assertEqual(code, 0, err)
        self.assertIn("Frequencies: 3 modes, 1 imaginary (-1122.0 cm-1)", out)
        self.assertNotIn("774", out)
        self.assertIn("Gibbs:       -93.23453854 Eh at 298.15 K", out)
        self.assertIn("Optimised:   converged", out)


class HCNIrc(_Isolated):
    def test_only_the_transition_state_point_is_read(self):
        d = _data(_IRC)
        self.assertEqual(d["scf_energy"], -93.22427959141)
        self.assertEqual(d["scan_steps"], [])
        self.assertEqual(d["frequencies"], [])

    def test_xyz_all_does_not_promise_irc_points(self):
        """The output has no IRC geometries; the help used to say --all wrote them."""
        code, out, err = _cli("xyz", _IRC, "--all")
        self.assertEqual((code, out), (1, ""))
        self.assertIn("has no optimisation or scan steps", err)
        self.assertNotIn("IRC", err)
        code, out, _ = _cli("xyz", "--help")
        self.assertEqual(code, 0)
        self.assertNotIn("IRC", out)


class O2TripletPopulations(_Isolated):
    def test_spin_contamination(self):
        d = _data(_O2)
        self.assertEqual(d["scf_energy"], -150.329852647454)
        self.assertEqual(d["mult"], 3)
        self.assertEqual(d["spin_s2"]["actual"], 2.009065)
        self.assertEqual(d["spin_s2"]["ideal"], 2.0)

    def test_every_scheme_carries_the_printed_spin(self):
        charges = _data(_O2)["charges"]
        expected = {
            "Mulliken": [(0.0, 1.0), (0.0, 1.0)],
            "Loewdin": [(0.0, 1.0), (0.0, 1.0)],
            "Hirshfeld": [(0.000001, 0.999999), (0.000001, 0.999999)],
            "MBIS": [(0.000001, 0.999999), (0.000001, 0.999999)],
        }
        for scheme, values in expected.items():
            with self.subTest(scheme=scheme):
                rows = charges[scheme]
                self.assertEqual([r["atom_sym"] for r in rows], ["O", "O"])
                self.assertEqual([(r["charge"], r["spin"]) for r in rows], values)
        self.assertEqual([r["population"] for r in charges["MBIS"]], [7.999999] * 2)
        self.assertEqual(
            [(r["valency"], r["bonded_valency"]) for r in charges["Mayer"]],
            [(2.3652, 1.8233)] * 2,
        )

    def _dialog(self):
        host = MagicMock()
        host.file_path = os.path.join(self._tmp.name, "o2_triplet_pop.out")
        return C.ChargeDialog(host, _data(_O2)["charges"])

    def test_charge_window_shows_mulliken_and_loewdin_spin(self):
        dlg = self._dialog()
        for scheme, spin in (
            ("Mulliken", "1.0000"),
            ("Loewdin", "1.0000"),
            ("Hirshfeld", "1.0000"),
            ("MBIS", "1.0000"),
        ):
            with self.subTest(scheme=scheme):
                dlg.on_type_change(scheme)
                headers = [
                    dlg.table.horizontalHeaderItem(c).text()
                    for c in range(dlg.table.columnCount())
                ]
                self.assertIn("Spin", headers)
                col = headers.index("Spin")
                self.assertEqual(
                    [dlg.table.item(r, col).text() for r in range(2)], [spin, spin]
                )

    def test_csv_export_has_the_mulliken_spin(self):
        dlg = self._dialog()
        dlg.on_type_change("Mulliken")
        out = os.path.join(self._tmp.name, "charges.csv")
        saved = C.QFileDialog
        C.QFileDialog = MagicMock()
        C.QFileDialog.getSaveFileName.return_value = (out, "CSV Files (*.csv)")
        self.addCleanup(setattr, C, "QFileDialog", saved)
        dlg.export_csv()
        with open(out, encoding="utf-8") as fh:
            rows = list(csv.reader(fh))
        self.assertEqual(rows[0], ["Index", "Atom", "Charge", "Spin"])
        self.assertEqual(rows[1:], [["0", "O", "-0.0", "1.0"], ["1", "O", "0.0", "1.0"]])

    def test_command_line(self):
        code, out, err = _cli("parse", _O2)
        self.assertEqual(code, 0, err)
        self.assertIn("<S**2>:      2.0091 (ideal 2.0)", out)
        self.assertIn("Charges:     Mulliken, Loewdin, Hirshfeld, MBIS, Mayer", out)


if __name__ == "__main__":
    unittest.main()
