"""The Electron Density / ESP window: settings of each kind, drawing, and refusals."""

import os
import shutil
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import gui_harness

A = gui_harness.load_isolated("density_analysis")
E = gui_harness.load_isolated("esp")


def _data(**changes):
    """One s function on a hydrogen-like atom pair, two electrons."""
    data = {
        "atoms": ["H", "H"],
        "coords": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]],
        "charge": 0,
        "nuclear_charges": [1.0, 1.0],
        "mo_coeffs": {
            "0_alpha": {"spin": "alpha", "occ": 1.0, "coeffs": [{"coeff": 1.0}]},
            "0_beta": {"spin": "beta", "occ": 1.0, "coeffs": [{"coeff": 1.0}]},
        },
        "orbital_energies": [{"occ": 1.0}, {"occ": 1.0}],
    }
    data.update(changes)
    return data


class _Case(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        for name in ("CubeVisualizer", "draw_potential", "clear_potential"):
            patcher = patch.object(A, name)
            setattr(self, name, patcher.start())
            self.addCleanup(patcher.stop)
        patcher = patch.object(A, "__file__", os.path.join(self.tmp, "x.py"))
        patcher.start()
        self.addCleanup(patcher.stop)
        self.CubeVisualizer.return_value.load_file.return_value = True

    def _dialog(self, **changes):
        host = MagicMock()
        host.parser.data = _data(**changes)
        dialog = A.DensityDialog.__new__(A.DensityDialog)
        with patch.object(A.QDialog, "__init__", lambda self, *a: None):
            A.DensityDialog.__init__(dialog, host)
        return dialog

    def _select(self, dialog, kind):
        dialog.on_kind_selected([k for k, _label in dialog.kinds].index(kind))


class TestSettings(_Case):
    def test_each_kind_has_its_own_isovalue(self):
        dialog = self._dialog()
        self.assertAlmostEqual(dialog.spin_iso.value(), 0.02)
        dialog.spin_iso.setValue(0.03)
        self._select(dialog, A.SPIN)
        self.assertAlmostEqual(dialog.spin_iso.value(), 0.005)
        self._select(dialog, A.POTENTIAL)
        self.assertAlmostEqual(dialog.spin_iso.value(), 0.002)
        self._select(dialog, A.ELECTRON)
        self.assertAlmostEqual(dialog.spin_iso.value(), 0.03)

    def test_settings_are_saved(self):
        dialog = self._dialog()
        self._select(dialog, A.SPIN)
        dialog.spin_iso.setValue(0.0012)
        dialog.closeEvent(MagicMock())
        again = self._dialog()
        self.assertAlmostEqual(again.settings[A.SPIN]["iso"], 0.0012)
        self.assertAlmostEqual(again.settings[A.ELECTRON]["iso"], 0.02)

    def test_the_default_colormap_is_red_where_negative(self):
        self.assertEqual(A.DEFAULTS[A.POTENTIAL]["cmap"], "jet_r")

    def test_spin_density_is_offered_only_with_beta_orbitals(self):
        self.assertIn(A.SPIN, dict(self._dialog().kinds))
        restricted = {"0": {"spin": "restricted", "occ": 2.0, "coeffs": []}}
        self.assertNotIn(A.SPIN, dict(self._dialog(mo_coeffs=restricted).kinds))


class TestDrawing(_Case):
    def _with_potential(self):
        dialog = self._dialog()
        self._select(dialog, A.POTENTIAL)
        dialog.results[A.POTENTIAL] = {
            "path": "a.cube",
            "iso": 0.002,
            "surface": "surface",
            "values": np.array([-0.05, 0.02]),
            "source": (1, 2, 3),
        }
        dialog.fit_range()
        return dialog

    def test_density_is_drawn_at_the_isovalue_shown(self):
        dialog = self._dialog()
        dialog.results[A.ELECTRON] = "a.cube"
        dialog.spin_iso.setValue(0.04)
        dialog.redraw()
        args, kwargs = self.CubeVisualizer.return_value.show_iso.call_args
        self.assertAlmostEqual(args[0], 0.04)
        self.assertEqual(kwargs["color_p"], "#2e8b8b")

    def test_potential_range_is_fitted_to_the_surface(self):
        dialog = self._with_potential()
        self.assertEqual(self.draw_potential.call_args[0][3], (-0.05, 0.02))
        self.assertIn("-0.0500 to 0.0200 a.u.", dialog.lbl_result.text())
        self.assertIn("-31.4 to 12.6 kcal/mol", dialog.lbl_result.text())

    def test_reversed_range_is_refused(self):
        dialog = self._with_potential()
        self.draw_potential.reset_mock()
        dialog.spin_vmin.setValue(1.0)
        dialog.redraw()
        self.draw_potential.assert_not_called()

    def test_another_isovalue_computes_the_potential_there(self):
        dialog = self._with_potential()
        dialog._map_potential = MagicMock()
        dialog._isovalue_entered()
        dialog._map_potential.assert_not_called()
        dialog.spin_iso.setValue(0.004)
        dialog._isovalue_entered()
        dialog._map_potential.assert_called_once_with("a.cube", (1, 2, 3))

    def test_changing_the_kind_clears_the_picture(self):
        dialog = self._with_potential()
        self.clear_potential.reset_mock()
        self._select(dialog, A.ELECTRON)
        self.clear_potential.assert_called_once()


class TestReuse(_Case):
    def setUp(self):
        super().setUp()
        self.output = os.path.join(self.tmp, "job.out")
        self.cube = os.path.join(self.tmp, "job_electron_density.cube")
        self._write(self.output, "output", 100)

    def _write(self, path, text, age):
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(text)
        os.utime(path, (1e9 - age, 1e9 - age))

    def _dialog(self, **changes):
        dialog = super()._dialog(**changes)
        dialog.parent_dlg.parser.filename = self.output
        return dialog

    def _stamp(self, grid=60, margin="4.0", version=A.PLUGIN_VERSION, age=0):
        text = f"t\nORCA Result Analyzer v{version} grid={grid} margin={margin}\n"
        self._write(self.cube, text, age)

    def test_cube_is_reused_only_for_the_same_output_grid_and_version(self):
        dialog = self._dialog()
        self.assertFalse(dialog._cube_reusable(self.cube))
        self._stamp()
        self.assertTrue(dialog._cube_reusable(self.cube))
        for changed in (
            {"grid": 40},
            {"margin": "3.0"},
            {"version": "1.0.0"},
            {"age": 200},  # the job was run again
        ):
            with self.subTest(changed=changed):
                self._stamp(**changed)
                self.assertFalse(dialog._cube_reusable(self.cube))

    def test_potential_is_reused_only_for_the_same_points(self):
        dialog = self._dialog()
        path = os.path.join(self.tmp, "job_potential.npz")
        points, values = np.arange(6.0).reshape(2, 3), np.array([0.1, 0.2])
        dialog._save_potential(path, points, values)
        np.testing.assert_array_equal(dialog._saved_potential(path, points), values)
        self.assertIsNone(dialog._saved_potential(path, points + 1e-6))
        self._write(path, "damaged", 0)
        self.assertIsNone(dialog._saved_potential(path, points))


class TestRefusals(_Case):
    def _message(self, kind, **changes):
        dialog = self._dialog(**changes)
        self._select(dialog, kind)
        with (
            patch.object(A.QMessageBox, "warning") as warning,
            patch.object(A, "CalcWorker") as worker,
        ):
            dialog.calculate()
        worker.assert_not_called()
        return warning.call_args[0][2]

    def test_potential_needs_charges_that_add_up(self):
        text = self._message(A.POTENTIAL, nuclear_charges=[1.0, 3.0])
        self.assertIn("do not add up", text)
        text = self._message(A.POTENTIAL, nuclear_charges=[])
        self.assertIn("do not add up", text)

    def test_missing_orbitals_are_refused(self):
        text = self._message(A.ELECTRON, orbital_energies=[{"occ": 2.0}] * 3)
        self.assertIn("every occupied orbital", text)


class TestPotential(unittest.TestCase):
    """One normalized s Gaussian has a closed form: erf(sqrt(2a) r) / r."""

    def setUp(self):
        self.engine = gui_harness.load_isolated("mo_engine").BasisSetEngine(
            [
                {
                    "type": 0,
                    "center": np.zeros(3),
                    "exps": np.array([0.8]),
                    "coeffs": np.array([1.0]),
                    "cartesian": False,
                }
            ]
        )

    def _potential(self):
        return E.ElectrostaticPotential(
            self.engine, np.ones((1, 1)), [2.0], [1.0], np.zeros((1, 3))
        )

    def test_s_gaussian(self):
        from math import erf, sqrt

        r = np.array([0.01, 0.5, 1.0, 3.0, 9.0, 60.0])
        points = np.column_stack([r, 0 * r, 0 * r])
        exact = [(1.0 - 2.0 * erf(sqrt(1.6) * x)) / x for x in r]
        np.testing.assert_allclose(self._potential().evaluate(points), exact, rtol=1e-9)

    def test_boys_function_against_quadrature(self):
        x, w = np.polynomial.legendre.leggauss(80)
        x, w = (x + 1) / 2, w / 2
        t = np.array(
            [0.0, 1e-6, 0.049, 0.05, 0.051, 3.3, 17.0, 39.96, 40.0, 41.0, 90.0]
        )
        found = E.boys(10, t, E._boys_table(10))
        for m in range(11):
            exact = [(w * x ** (2 * m) * np.exp(-value * x * x)).sum() for value in t]
            np.testing.assert_allclose(found[m], exact, rtol=1e-9, atol=1e-15)

    def test_stopping(self):
        points = np.ones((5000, 3))
        self.assertIsNone(self._potential().evaluate(points, lambda _f: False))

    def test_threads_give_the_same_values(self):
        points = np.random.default_rng(0).normal(size=(5000, 3))
        potential = self._potential()
        np.testing.assert_array_equal(
            potential.evaluate(points), potential.evaluate(points, workers=3)
        )


if __name__ == "__main__":
    unittest.main()
