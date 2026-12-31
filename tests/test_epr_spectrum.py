"""Isotropic EPR spectrum: line pattern, curve and the window around them.

The couplings and g values are those ORCA 6 printed for the methyl radical
(B3LYP/EPR-III) and the p-benzosemiquinone anion. The curve is compared with a
plain sum over every line, which shares no code with the plugin.
"""

import csv
import itertools
import math
import os
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gui_harness
from _parser_loader import load_standalone_parser

W = gui_harness.load_isolated("epr_spectrum")
S = W.sim
FOLDER = os.path.join(HERE, "sample_outputs", "result_tables")

METHYL = (2.0026799, [(-65.1825, 0.5), (-65.1834, 0.5), (-65.1834, 0.5)])
SEMIQUINONE = (2.0052669, [(a, 0.5) for a in (-6.3986, -6.4116, -6.3986, -6.4116)])


def _model(case):
    g, nuclei = case
    return S.resonance_field(9.5, g), [(S.coupling_to_mt(a, g), i) for a, i in nuclei]


def _data(name):
    parser = load_standalone_parser("epr_spectrum").OrcaParser()
    path = os.path.join(FOLDER, name + ".out")
    with open(path, encoding="utf-8") as handle:
        parser.load_from_memory(handle.read(), path)
    return parser.data


def _line_sum(center, nuclei, width, x, gaussian, derivative):
    """Every m combination on its own."""
    projections = [[k - i for k in range(int(2 * i) + 1)] for _a, i in nuclei]
    total, count = np.zeros_like(x), 0
    for ms in itertools.product(*projections):
        u = x - center - sum(a * m for (a, _i), m in zip(nuclei, ms))
        if gaussian:
            s = width / 2
            y = np.exp(-(u**2) / (2 * s**2)) / (s * math.sqrt(2 * math.pi))
            y = -u / s**2 * y if derivative else y
        else:
            h = width * math.sqrt(3) / 2
            y = h / math.pi / (u**2 + h**2)
            y = -2 * u / (u**2 + h**2) * y if derivative else y
        total, count = total + y, count + 1
    return total / count


class TestLines(unittest.TestCase):
    def test_methyl_is_a_1331_quartet(self):
        center, nuclei = _model(METHYL)
        self.assertAlmostEqual(center, 338.9227, 3)
        fields, heights = S.hyperfine_lines(center, nuclei, 0.005)
        np.testing.assert_allclose(heights * 8, [1, 3, 3, 1])
        np.testing.assert_allclose(np.diff(fields), 2.3255, atol=2e-4)
        self.assertAlmostEqual(fields.mean(), center, 6)

    def test_semiquinone_is_a_14641_quintet(self):
        """The two calculated couplings differ by far less than a line width."""
        center, nuclei = _model(SEMIQUINONE)
        self.assertAlmostEqual(center, 338.4854, 3)
        fields, heights = S.hyperfine_lines(center, nuclei, 0.0015)
        np.testing.assert_allclose(heights * 16, [1, 4, 6, 4, 1])
        np.testing.assert_allclose(np.diff(fields), 0.22821, atol=1e-4)
        self.assertEqual(len(S.hyperfine_lines(center, nuclei, 0)[0]), 9)

    def test_number_of_lines_follows_the_spin(self):
        for spin in (0.5, 1.0, 1.5, 2.5, 3.5):
            with self.subTest(spin=spin):
                fields, heights = S.hyperfine_lines(330.0, [(2.0, spin)], 0)
                self.assertEqual(len(fields), 2 * spin + 1)
                np.testing.assert_allclose(heights, 1 / (2 * spin + 1))
                np.testing.assert_allclose(np.diff(fields), 2.0)

    def test_many_nuclei_stay_a_short_list(self):
        nuclei = [(0.1 * math.pi * (1 + 0.013 * k), 1.0) for k in range(60)]
        fields, heights = S.hyperfine_lines(330.0, nuclei, 0.001)
        self.assertLess(len(fields), 10_000)
        self.assertAlmostEqual(heights.sum(), 1.0)
        self.assertAlmostEqual((fields * heights).sum(), 330.0, 6)
        variance = sum(a * a * i * (i + 1) / 3 for a, i in nuclei)
        found = ((fields - 330.0) ** 2 * heights).sum()
        self.assertAlmostEqual(found / variance, 1.0, 3)


class TestCurve(unittest.TestCase):
    def test_agrees_with_a_sum_over_all_lines(self):
        mixed = (2.0043, [(82.5, 1.0), (-57.1, 0.5), (12.3, 1.5), (200.0, 2.5)])
        for name, case, width in (
            ("methyl", METHYL, 0.05),
            ("semiquinone", SEMIQUINONE, 0.02),
            ("mixed spins", mixed, 0.3),
        ):
            center, nuclei = _model(case)
            reach = S.half_extent(nuclei) * 1.2
            for gaussian, derivative in itertools.product((False, True), repeat=2):
                with self.subTest(name, gaussian=gaussian, derivative=derivative):
                    x, y, drawn = S.simulate(
                        center,
                        nuclei,
                        width,
                        center - reach,
                        center + reach,
                        gaussian,
                        derivative,
                    )
                    self.assertEqual(drawn, width)
                    expected = _line_sum(center, nuclei, width, x, gaussian, derivative)
                    # The absorption wings of the periodic copies are the largest error.
                    atol = 3e-4 * np.abs(expected).max()
                    np.testing.assert_allclose(y, expected, rtol=0, atol=atol)

    def test_width_is_the_peak_to_peak_width(self):
        for gaussian in (False, True):
            with self.subTest(gaussian=gaussian):
                x, y, _w = S.simulate(330.0, [], 0.4, 325.0, 335.0, gaussian)
                self.assertAlmostEqual(x[np.argmin(y)] - x[np.argmax(y)], 0.4, 1)
                self.assertLess(x[np.argmax(y)], x[np.argmin(y)])

    def test_a_range_too_wide_for_the_width_is_reported(self):
        x, _y, drawn = S.simulate(330.0, [], 0.001, 0.0, 10_000.0)
        self.assertGreater(drawn, 0.001)
        self.assertLess(len(x), 1_000_000)


class TestLimitations(unittest.TestCase):
    def test_parser_reads_the_nuclear_spin(self):
        for version in (6, 7):
            data = _data(f"epr_orca{version}")
            self.assertEqual([n["spin"] for n in data["epr_nuclei"]], [1.0, 0.5, 0.5])
            self.assertEqual(S.limitations(data), [])

    def test_a_dipolar_only_coupling_is_not_used(self):
        with open(os.path.join(FOLDER, "epr_orca6.out"), encoding="utf-8") as handle:
            text = handle.read()
        parser = load_standalone_parser("epr_dipolar").OrcaParser()
        parser.load_from_memory(text.replace("HFC: iso  =YES", "HFC: iso  = NO"), "a")
        usable, missing = S.hyperfine_nuclei(parser.data)
        self.assertEqual((usable, len(missing)), ([], 3))

    def test_missing_values_are_named(self):
        nucleus = {"atom_idx": 1, "atom_sym": "H", "spin": 0.5, "a": [], "a_iso": 5.0}
        g = {"method": "SCF", "g_iso": 2.0, "g": []}
        for data, words in (
            ({"epr_nuclei": [nucleus], "mult": 2}, "No g-matrix"),
            ({"g_matrices": [g], "mult": 2}, "No isotropic hyperfine"),
            ({"g_matrices": [g], "epr_nuclei": [nucleus], "mult": 3}, "is 3, not 2"),
        ):
            with self.subTest(words):
                self.assertTrue(S.has_spectrum(data))
                (note,) = S.limitations(data)
                self.assertIn(words, note)

    def test_a_triplet_with_zero_field_splitting(self):
        notes = " ".join(S.limitations(_data("zfs_orca7")))
        self.assertIn("zero-field splitting", notes)
        self.assertIn("multiplicity is 3", notes)

    def test_no_spectrum_from_moessbauer_values_alone(self):
        self.assertFalse(S.has_spectrum(_data("moss2_orca7")))
        self.assertFalse(S.has_spectrum({}))


class TestWindow(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.tmp = folder.name
        saved = W.__file__
        W.__file__ = os.path.join(self.tmp, "module.py")
        self.addCleanup(lambda: setattr(W, "__file__", saved))

    def _open(self, case=METHYL, carbon=None):
        g, nuclei = case
        rows = [("H", 1, i, a) for a, i in nuclei]
        if carbon is not None:
            rows.insert(0, ("C", 13, 0.5, carbon))
        data = {
            "mult": 2,
            "g_matrices": [{"method": "SCF", "g": [g] * 3, "g_iso": g}],
            "epr_nuclei": [
                {
                    "atom_idx": k,
                    "atom_sym": sym,
                    "isotope": isotope,
                    "spin": spin,
                    "a": [a] * 3,
                    "a_iso": a,
                }
                for k, (sym, isotope, spin, a) in enumerate(rows)
            ],
        }
        return W.EprSpectrumDialog(None, data, os.path.join(self.tmp, "job.out"))

    def test_rare_isotopes_are_left_out_until_ticked(self):
        dialog = self._open(carbon=81.2111)
        self.assertEqual([n["used"] for n in dialog.nuclei], [False] + [True] * 3)
        self.assertEqual(len(dialog._spectrum()[3][0]), 4)
        with patch.object(dialog, "_selected", return_value=[0]):
            dialog.set_used(True)
        self.assertEqual(len(dialog._spectrum()[3][0]), 8)

    def test_averaged_nuclei_share_the_mean_of_the_signed_couplings(self):
        dialog = self._open((2.0, [(-10.0, 0.5), (4.0, 0.5), (30.0, 0.5)]))
        with patch.object(dialog, "_selected", return_value=[0, 1]):
            dialog.average_selected()
            self.assertEqual(W.average_couplings(dialog.nuclei), [-3.0, -3.0, 30.0])
            dialog.separate_selected()
        self.assertEqual(W.average_couplings(dialog.nuclei), [-10.0, 4.0, 30.0])

    def test_different_isotopes_are_not_averaged(self):
        dialog = self._open(carbon=81.2111)
        with patch.object(dialog, "_selected", return_value=[0, 1]):
            with patch.object(W.QMessageBox, "information") as message:
                dialog.average_selected()
        message.assert_called_once()
        self.assertEqual({n["group"] for n in dialog.nuclei}, {0})

    def test_gauss_shows_the_same_spectrum(self):
        dialog = self._open()
        _h, (x_mt, y_mt) = dialog.curves()
        dialog.on_unit(1)
        headers, (x_g, y_g) = dialog.curves()
        self.assertEqual(headers[0], "Magnetic field (G)")
        self.assertAlmostEqual(dialog.spin_width.value(), 0.5)
        np.testing.assert_allclose(x_g, 10 * x_mt)
        np.testing.assert_allclose(y_g, y_mt, atol=1e-9)

    def test_own_range_is_kept(self):
        dialog = self._open()
        dialog.chk_auto.setChecked(False)
        dialog.on_auto(False)
        dialog.spin_min.setValue(337.0)
        dialog.spin_max.setValue(339.0)
        x = dialog.curves()[1][0]
        self.assertAlmostEqual(x[0], 337.0, 2)
        self.assertAlmostEqual(x[-1], 339.0, 2)

    def test_csv_holds_the_curve(self):
        dialog = self._open()
        path = os.path.join(self.tmp, "epr.csv")
        namespace = type(dialog).save_csv.__globals__
        with patch.object(
            namespace["QFileDialog"],
            "getSaveFileName",
            return_value=(path, ""),
            create=True,
        ):
            dialog.save_csv()
        with open(path, encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.reader(handle))
        self.assertEqual(
            rows[0], ["Magnetic field (mT)", "First derivative (arb. units)"]
        )
        values = np.array(rows[1:], dtype=float)
        self.assertAlmostEqual(np.abs(values[:, 1]).max(), 1.0)
        # The strongest pair of lines starts at the second one.
        self.assertAlmostEqual(values[np.argmax(values[:, 1]), 0], 337.735, 2)

    def test_settings_survive_but_not_the_range(self):
        dialog = self._open()
        dialog.spin_frequency.setValue(34.0)
        dialog.combo_mode.setCurrentIndex(1)
        dialog.combo_unit.setCurrentIndex(1)
        dialog.on_unit(1)
        dialog.spin_width.setValue(0.8)
        dialog.save_settings()
        other = self._open(SEMIQUINONE)
        self.assertEqual(other.spin_frequency.value(), 34.0)
        self.assertEqual(other.combo_mode.currentText(), "Absorption")
        self.assertEqual(other.combo_unit.currentText(), "G")
        self.assertAlmostEqual(other.spin_width.value(), 0.8)
        self.assertTrue(other.chk_auto.isChecked())

    def test_texts_name_what_is_not_calculated(self):
        dialog = self._open()
        self.assertIn("not results of the calculation", dialog.lbl_values.text())
        self.assertFalse(dialog.lbl_limits.isVisible())
        dialog.spin_width.setValue(0.01)
        dialog.redraw()
        self.assertIn("second-order", dialog.lbl_limits.text())


if __name__ == "__main__":
    unittest.main()
