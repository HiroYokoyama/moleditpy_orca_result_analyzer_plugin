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
V = gui_harness.load_isolated("epr_values")
FOLDER = os.path.join(HERE, "sample_outputs", "result_tables")

METHYL = (2.0026793, [(-65.1825, 0.5), (-65.1834, 0.5), (-65.1834, 0.5)])
SEMIQUINONE = (2.0052669, [(a, 0.5) for a in (-6.3986, -6.4116, -6.3986, -6.4116)])


def _model(case):
    """The case on a field axis in mT at 9.5 GHz."""
    g, nuclei = case
    return S.resonance_field(9.5, g), [(a * S.mt_per_mhz(g), i) for a, i in nuclei]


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


class TestNames(unittest.TestCase):
    def test_ranges_are_shortened(self):
        atoms = [(0, "O"), (1, "C"), (2, "C"), (3, "C"), (5, "O"), (6, "C"), (7, "C")]
        self.assertEqual(S.atom_names(atoms), "O (0, 5), C (1-3, 6, 7)")


class TestValues(unittest.TestCase):
    """What is taken from ORCA outputs, and what stops the spectrum."""

    def _text(self, *changes):
        with open(os.path.join(FOLDER, "epr_orca6.out"), encoding="utf-8") as handle:
            text = handle.read()
        for old, new in changes:
            self.assertIn(old, text)
            text = text.replace(old, new)
        parser = load_standalone_parser("epr_changed").OrcaParser()
        parser.load_from_memory(text, "a.out")
        return V.epr_values(parser.data)

    def test_values_are_those_printed(self):
        for version, a_n in ((6, 82.529), (7, 82.529)):
            with self.subTest(orca=version):
                values = V.epr_values(_data(f"epr_orca{version}"))
                self.assertEqual((values["reasons"], values["missing"]), ([], {}))
                self.assertEqual([n["spin"] for n in values["nuclei"]], [1.0, 0.5, 0.5])
                self.assertAlmostEqual(values["nuclei"][0]["a_mhz"], a_n, 2)
                self.assertAlmostEqual(values["g"][0][1], 2.004, 3)

    def test_no_g_is_put_in_place_of_a_missing_one(self):
        values = self._text(("ELECTRONIC G-MATRIX", "SOMETHING ELSE"))
        self.assertEqual((values["g"], values["reasons"]), ([], []))

    def test_a_dipolar_only_coupling_is_not_used(self):
        values = self._text(("HFC: iso  =YES", "HFC: iso  = NO"))
        self.assertIn("no isotropic hyperfine", values["reasons"][0])

    def test_rohf_and_higher_spin_are_not_drawn(self):
        for change, word in (
            ((".... UHF", ".... ROHF"), "ROHF"),
            (
                ("Multiplicity       :   2", "Multiplicity       :   3"),
                "multiplicity 3",
            ),
        ):
            with self.subTest(word):
                (reason,) = self._text(change)["reasons"]
                self.assertIn(word, reason)

    def test_values_of_an_earlier_structure_are_not_drawn(self):
        end = "ORCA TERMINATED NORMALLY"
        later = "\nCARTESIAN COORDINATES (ANGSTROEM)\n---\n\n" + end
        values = self._text((end, later))
        self.assertIn("earlier structure", values["reasons"][0])
        self.assertEqual(values["g"], [])

    def test_uncalculated_and_ecp_nuclei_are_named(self):
        data = dict(_data("epr_orca6"))
        data["atoms"] = ["N", "H", "H", "C"]
        data["nuclear_charges"] = [5.0, 1.0, 1.0, 6.0]
        values = V.epr_values(data)
        self.assertEqual([n["symbol"] for n in values["nuclei"]], ["H", "H"])
        self.assertEqual(list(values["missing"].values()), [[(3, "C")], [(0, "N")]])

    def test_zero_field_splitting_and_broken_symmetry_are_not_drawn(self):
        data = _data("epr_orca6")
        for key in ("zero_field_splitting", "exchange_coupling"):
            with self.subTest(key):
                self.assertEqual(
                    len(V.epr_values(dict(data, **{key: [1]}))["reasons"]), 1
                )

    def test_moessbauer_values_alone_give_no_spectrum(self):
        for data in (_data("moss2_orca7"), _data("zfs_orca7"), {}):
            self.assertTrue(V.epr_values(data)["reasons"])


class TestWindow(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.tmp = folder.name
        saved = W.__file__
        W.__file__ = os.path.join(self.tmp, "module.py")
        self.addCleanup(lambda: setattr(W, "__file__", saved))

    def _open(self, case=METHYL, carbon=None, with_g=True, missing=None):
        g, nuclei = case
        rows = [("H", "1H", i, a) for a, i in nuclei]
        if carbon is not None:
            rows.insert(0, ("C", "13C", 0.5, carbon))
        values = {
            "reasons": [],
            "g": [("SCF", g)] if with_g else [],
            "missing": missing or {},
            "label": "A(iso)",
            "source": "A(iso) as printed.",
            "nuclei": [
                {"index": k, "symbol": sym, "isotope": iso, "spin": spin, "a_mhz": a}
                for k, (sym, iso, spin, a) in enumerate(rows)
            ],
        }
        return W.EprSpectrumDialog(None, values, os.path.join(self.tmp, "job.out"))

    def _export(self, dialog, name):
        path = os.path.join(self.tmp, "epr.csv")
        with patch.object(
            W.QFileDialog, "getSaveFileName", return_value=(path, ""), create=True
        ):
            getattr(dialog, name)()
        with open(path, encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.reader(handle))
        notes = [row[0] for row in rows if row[0].startswith("#")]
        body = rows[len(notes) :]
        return notes, body[0], np.array(body[1:], dtype=float)

    def test_opens_on_the_calculated_lines_alone(self):
        dialog = self._open()
        self.assertFalse(dialog.chk_curve.isChecked())
        fields, heights = dialog.lines(0.01)
        np.testing.assert_allclose(heights * 3, [1, 3, 3, 1])
        self.assertAlmostEqual(fields.mean(), 338.9227, 3)

    def test_without_g_there_is_no_field(self):
        dialog = self._open(with_g=False)
        self.assertEqual([u[0] for u in dialog.units], ["MHz"])
        self.assertFalse(dialog.spin_frequency.isEnabled())
        self.assertFalse(dialog.chk_g.isChecked())
        self.assertEqual(dialog.axis_label(), "Offset from the centre (MHz)")
        lines, _heights = dialog.lines(0.01)
        np.testing.assert_allclose(lines[[0, -1]], [-97.7747, 97.7747], atol=1e-4)
        notes = dialog.notes(True)
        self.assertIn("g not calculated", notes[0])
        self.assertNotIn("GHz", " ".join(notes))
        self.assertNotIn("second-order", dialog.lbl_values.text())

    def _choose_g(self, dialog, checked=True):
        dialog.chk_g.setChecked(checked)
        dialog.on_choose_g(checked)

    def test_a_chosen_g_gives_a_field_and_is_named_as_chosen(self):
        dialog = self._open(with_g=False)
        self._choose_g(dialog)
        self.assertEqual(dialog.axis_label(), "Magnetic field (mT)")
        self.assertTrue(dialog.spin_frequency.isEnabled())
        self.assertIn("g = 2.00232, microwave", " ".join(dialog.notes(False)))
        dialog.spin_g.setValue(2.00268)
        dialog.on_own_g(2.00268)
        self.assertAlmostEqual(dialog.lines(0.01)[0][0], 335.4344, 3)
        title = dialog.canvas.axes.get_title(loc="left")
        for text in (title, "\n".join(self._export(dialog, "save_lines")[0])):
            self.assertIn("Calculated: A(iso); g not calculated", text)
            self.assertIn(
                "Chosen, not calculated: g = 2.00268, microwave frequency 9.5 GHz",
                text,
            )
        dialog.combo_unit.setCurrentIndex(2)
        dialog.on_unit(2)
        self.assertNotIn("Chosen", " ".join(dialog.notes(False)))

    def test_without_the_chosen_g_the_field_is_gone(self):
        dialog = self._open(with_g=False)
        self._choose_g(dialog)
        self._choose_g(dialog, False)
        self.assertEqual([u[0] for u in dialog.units], ["MHz"])
        self.assertFalse(dialog.spin_frequency.isEnabled())
        self.assertAlmostEqual(dialog.spin_width.value(), 1.4, 2)
        self.assertNotIn("Chosen", " ".join(dialog.notes(False)))

    def test_a_chosen_g_is_off_in_the_next_window(self):
        dialog = self._open(with_g=False)
        self._choose_g(dialog)
        dialog.save_settings()
        following = self._open(with_g=False)
        self.assertFalse(following.chk_g.isChecked())
        self.assertEqual(following.axis_label(), "Offset from the centre (MHz)")

    def test_a_calculated_g_cannot_be_replaced(self):
        self.assertIsNone(self._open().chk_g)

    def test_rare_isotopes_are_left_out_until_ticked(self):
        dialog = self._open(carbon=81.2111)
        self.assertEqual([n["used"] for n in dialog.nuclei], [False] + [True] * 3)
        self.assertEqual(len(dialog.lines(0.01)[0]), 4)
        self.assertIn("Left out: C (0)", dialog.notes(False))
        with patch.object(dialog, "_selected", return_value=[0]):
            dialog.set_used(True)
        self.assertEqual(len(dialog.lines(0.01)[0]), 8)

    def test_averaging_is_off_until_asked_for_and_then_named(self):
        dialog = self._open((2.0, [(-10.0, 0.5), (4.0, 0.5), (30.0, 0.5)]))
        self.assertEqual(W.average_couplings(dialog.nuclei), [-10.0, 4.0, 30.0])
        self.assertNotIn("Averaged", " ".join(dialog.notes(True)))
        with patch.object(dialog, "_selected", return_value=[0, 1]):
            dialog.average_selected()
            self.assertEqual(W.average_couplings(dialog.nuclei), [-3.0, -3.0, 30.0])
            self.assertIn("Averaged couplings: H (0, 1)", dialog.notes(False))
            dialog.separate_selected()
        self.assertEqual(W.average_couplings(dialog.nuclei), [-10.0, 4.0, 30.0])

    def test_different_isotopes_are_not_averaged(self):
        dialog = self._open(carbon=81.2111)
        with patch.object(dialog, "_selected", return_value=[0, 1]):
            with patch.object(W.QMessageBox, "information") as message:
                dialog.average_selected()
        message.assert_called_once()
        self.assertEqual({n["group"] for n in dialog.nuclei}, {0})

    def test_every_axis_shows_the_same_curve(self):
        dialog = self._open()
        dialog.chk_curve.setChecked(True)
        dialog.redraw()
        _h, (mt, y_mt) = dialog.curves()
        for index, scale in ((1, 10.0), (2, 1 / S.mt_per_mhz(METHYL[0]))):
            dialog.combo_unit.setCurrentIndex(index)
            dialog.on_unit(index)
            _h, (x, y) = dialog.curves()
            shift = 338.9227 * scale if index == 2 else 0.0
            np.testing.assert_allclose(
                np.interp(mt * scale - shift, x, y)[50:-50], y_mt[50:-50], atol=0.02
            )

    def test_own_range_is_kept(self):
        dialog = self._open()
        dialog.chk_auto.setChecked(False)
        dialog.on_auto(False)
        dialog.spin_min.setValue(337.0)
        dialog.spin_max.setValue(339.0)
        x = dialog.curves()[1][0]
        self.assertAlmostEqual(x[0], 337.0, 2)
        self.assertAlmostEqual(x[-1], 339.0, 2)

    def test_exported_lines_hold_calculated_values(self):
        missing = {"No calculated coupling, no splitting drawn": [(4, "O")]}
        dialog = self._open(missing=missing)
        notes, headers, values = self._export(dialog, "save_lines")
        self.assertEqual(headers, ["Magnetic field (mT)", "Relative intensity"])
        text = "\n".join(notes)
        self.assertIn("Chosen, not calculated: microwave frequency 9.5 GHz", text)
        self.assertIn("O (4)", text)
        self.assertNotIn("Lorentzian", text)
        self.assertAlmostEqual(values[0, 0], 335.4345, 3)
        self.assertAlmostEqual(values[:, 1].max(), 1.0)

    def test_exported_curve_names_what_was_chosen(self):
        notes, headers, values = self._export(self._open(), "save_csv")
        self.assertEqual(headers[1], "First derivative (arb. units)")
        self.assertIn("Lorentzian lines, ΔBpp = 0.05 mT", "\n".join(notes))
        self.assertAlmostEqual(np.abs(values[:, 1]).max(), 1.0)
        self.assertAlmostEqual(values[np.argmax(values[:, 1]), 0], 337.735, 2)

    def test_picture_carries_the_notes(self):
        dialog = self._open()
        title = dialog.canvas.axes.get_title(loc="left")
        self.assertIn("Calculated: A(iso), g(iso) = 2.00268", title)
        self.assertIn("not calculated: microwave frequency", title)

    def test_settings_survive_but_not_the_range(self):
        dialog = self._open()
        dialog.spin_frequency.setValue(34.0)
        dialog.combo_mode.setCurrentIndex(1)
        dialog.combo_unit.setCurrentIndex(1)
        dialog.on_unit(1)
        dialog.spin_width.setValue(0.8)
        dialog.save_settings()
        without_g = self._open(with_g=False)
        self.assertEqual(without_g.spin_width.value(), 1.4)
        without_g.save_settings()
        other = self._open(SEMIQUINONE)
        self.assertEqual(other.spin_frequency.value(), 34.0)
        self.assertEqual(other.combo_mode.currentText(), "Absorption")
        self.assertEqual(other.combo_unit.currentText(), "G")
        self.assertAlmostEqual(other.spin_width.value(), 0.8)
        self.assertTrue(other.chk_auto.isChecked())


if __name__ == "__main__":
    unittest.main()
