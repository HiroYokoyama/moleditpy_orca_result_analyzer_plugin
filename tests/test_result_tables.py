"""Sections added to the parser for the table, curve and conformer windows.

The outputs in sample_outputs/result_tables were run for this suite with ORCA 6.1.1
and 7.0.0. Expected values are the numbers printed there. What the plugin computes
itself is tested in test_against_orca_tools.py.
"""

import os
import re
import sys
import unittest
from unittest.mock import MagicMock

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gui_harness
from _parser_loader import load_standalone_parser

FOLDER = os.path.join(HERE, "sample_outputs", "result_tables")
_PARSED = {}


def _data(name):
    if name not in _PARSED:
        parser = load_standalone_parser("result_tables").OrcaParser()
        path = os.path.join(FOLDER, name + ".out")
        with open(path, encoding="utf-8") as handle:
            parser.load_from_memory(handle.read(), path)
        _PARSED[name] = parser.data
    return _PARSED[name]


def _both(name):
    return [(v, _data(f"{name}_orca{v}")) for v in (6, 7)]


class TestElectricProperties(unittest.TestCase):
    def test_static_values(self):
        for version, data in _both("elprop"):
            with self.subTest(orca=version):
                self.assertEqual(len(data["rotational_constants"]["cm"]), 3)
                np.testing.assert_allclose(
                    data["quadrupole"]["total_au"][:3],
                    [-5.234939467, -3.083517588, -4.2455666],
                    atol=2e-6,
                )
                (alpha,) = data["polarizabilities"]
                self.assertIsNone(alpha["frequency"])
                expected = {6: (4.92101, 17.940183), 7: (4.92098, 17.93293)}[version]
                self.assertEqual(alpha["isotropic"], expected[0])
                self.assertEqual(data["hyperpolarizability"]["yyz"], expected[1])

    def test_dynamic_polarizabilities_keep_their_frequency(self):
        found = _data("dynpol_orca6")["polarizabilities"]
        self.assertEqual([p["frequency"] for p in found[:2]], [0.043, 0.077])
        self.assertAlmostEqual(found[0]["isotropic"], 4.94183)


class TestDamagedOutput(unittest.TestCase):
    def test_overflowed_and_cut_sections_do_not_stop_the_parser(self):
        """Fortran prints asterisks for a number too wide for its field."""
        tables = gui_harness.load_isolated("result_tables")
        parser_class = load_standalone_parser("damaged").OrcaParser
        names = (
            "elprop_orca7",
            "dynpol_orca6",
            "epr_orca7",
            "moss2_orca7",
            "smd_orca7",
            "eda_orca7",
        )
        heading = re.compile(
            r"POLARIZABILITY TENSOR|QUADRUPOLE MOMENT|G-MATRIX|HYPERFINE|Delta-EQ|CPCM|EDA|NOCV"
        )
        for name in names:
            with open(os.path.join(FOLDER, name + ".out"), encoding="utf-8") as handle:
                lines = handle.read().split("\n")
            starts = [i for i, line in enumerate(lines) if heading.search(line)]
            for start in starts[:: max(1, len(starts) // 6)]:
                stars = [re.sub(r"\d", "*", x) for x in lines[start : start + 40]]
                for kind, text in (
                    ("cut", lines[: start + 5]),
                    ("overflow", lines[:start] + stars + lines[start + 40 :]),
                ):
                    with self.subTest(output=name, line=start, kind=kind):
                        parser = parser_class()
                        parser.load_from_memory("\n".join(text), name)
                        tables.electric_tabs(parser.data)
                        tables.epr_tabs(parser.data)
                        tables.solvation_tabs(parser.data)
                        tables.interaction_tabs(parser.data)


class TestEpr(unittest.TestCase):
    def test_g_matrix_and_hyperfine(self):
        for version, data in _both("epr"):
            with self.subTest(orca=version):
                g = data["g_matrices"][-1]
                expected = {
                    6: [2.0021660, 2.0035698, 2.0070612],
                    7: [2.0021727, 2.0034175, 2.0068711],
                }[version]
                self.assertEqual(g["g"], expected)
                nitrogen = data["epr_nuclei"][0]
                self.assertEqual((nitrogen["atom_sym"], nitrogen["isotope"]), ("N", 14))
                self.assertAlmostEqual(nitrogen["a_iso"], 82.529, 2)

    def test_zero_field_splitting(self):
        for version, data in _both("zfs"):
            with self.subTest(orca=version):
                self.assertEqual(
                    data["zero_field_splitting"][-1]["D"],
                    {6: 2.692782, 7: 2.701088}[version],
                )

    def test_moessbauer(self):
        for version, data in _both("moss2"):
            with self.subTest(orca=version):
                (iron,) = [n for n in data["epr_nuclei"] if n["atom_sym"] == "Fe"]
                self.assertEqual(
                    iron["quadrupole_splitting_mm_s"],
                    {6: 0.428272, 7: 0.426560}[version],
                )
                self.assertAlmostEqual(iron["rho0"], 11190.7876, 1)

    def test_g_matrices_of_one_job_can_be_told_apart(self):
        for version, data in _both("cas"):
            with self.subTest(orca=version):
                self.assertEqual(
                    [g["method"] for g in data["g_matrices"]],
                    ["CASSCF, SOC", "CASSCF, SOC + SSC"],
                )

    def test_a_repeated_soc_spectrum_replaces_the_first_one(self):
        """As for CASSCF, then NEVPT2 energies: no state may mix the two."""
        with open(os.path.join(FOLDER, "cas_orca7.out"), encoding="utf-8") as fh:
            text = fh.read()
        lines = text.split("\n")
        start = next(i for i, l in enumerate(lines) if "SOC CORRECTED ABSORPTION" in l)
        end = start + 6
        while lines[end].strip():
            end += 1
        row = next(i for i in range(start, end) if "->" in lines[i])
        parts = lines[row].split()
        values = [p for p in parts if re.fullmatch(r"\d+\.\d+", p)]
        changed = lines[row]
        for old, new in zip(
            values[:4], ("9.000000", "72589.9", "137.8", "0.123456789")
        ):
            changed = changed.replace(old, new, 1)
        again = lines[start - 1 : row] + [changed, "", ""]
        parser = load_standalone_parser("soc_twice").OrcaParser()
        parser.load_from_memory("\n".join(lines[: end + 1] + again + lines[end:]), "x")
        states = parser.data["soc_states"]
        found = [s for s in states if s["osc_len"] == 0.123456789]
        self.assertEqual(len(found), 1)
        self.assertEqual((found[0]["energy_ev"], found[0]["energy_nm"]), (9.0, 137.8))

    def test_every_initial_state_of_a_degenerate_ground_state_is_kept(self):
        for version, data in _both("cas"):
            with self.subTest(orca=version):
                self.assertAlmostEqual(
                    data["zero_field_splitting"][-1]["D"], 1.001583, 3
                )
                keys = [(s["initial"], s["state"]) for s in data["soc_states"]]
                self.assertEqual(len(keys), len(set(keys)))
                self.assertGreater(len({i for i, _s in keys}), 1)


class TestEnergies(unittest.TestCase):
    def test_solvation(self):
        for version, data in _both("smd"):
            with self.subTest(orca=version):
                self.assertEqual(data["solvation"]["model"], "SMD")
                self.assertAlmostEqual(
                    data["solvation"]["energies"]["SMD CDS (Gcds)"], 0.0022985, 6
                )
        summary = _data("gsolv_orca7")["solvation"]["gsolv"]
        self.assertAlmostEqual(summary[0]["eh"], -76.321119597)
        self.assertAlmostEqual(summary[1]["eh"], -76.329963209)

    def test_eda(self):
        for version, data in _both("eda"):
            with self.subTest(orca=version):
                terms = {t["label"]: t["kcal"] for t in data["eda"]["terms"]}
                self.assertEqual(terms["Pauli Energy"], {6: 157.49, 7: 157.61}[version])
                self.assertEqual(terms["Bond Energy"], {6: -47.01, 7: -46.99}[version])
                self.assertTrue(data["eda"]["nocv"])

    def test_open_shell_nocv_keeps_alpha_and_beta_apart(self):
        tables = gui_harness.load_isolated("result_tables")
        for version, data in _both("eda_open"):
            with self.subTest(orca=version):
                tabs = {t: rows for t, _h, rows in tables.interaction_tabs(data)}
                rows = {r[0]: r[1:] for r in tabs["NOCV"]}
                self.assertEqual(len(rows), len(tabs["NOCV"]))
                alpha, beta = {
                    6: ("-35.27 -289.81 254.54", "-49.89 -154.74 104.85"),
                    7: ("-35.39 -291.01 255.62", "-50.05 -153.50 103.45"),
                }[version]
                self.assertEqual(rows["Sum alpha"][2:], alpha.split())
                self.assertEqual(rows["Sum beta"][2:], beta.split())
                for spin in ("alpha", "beta"):
                    total = sum(float(rows[f"{k} {spin}"][2]) for k in range(1, 10))
                    self.assertAlmostEqual(total, float(rows[f"Sum {spin}"][2]), 1)

    def test_led(self):
        for version, data in _both("led"):
            with self.subTest(orca=version):
                total = data["led"]["interactions"][-1]
                self.assertEqual(total["label"], "Total interaction")
                self.assertAlmostEqual(total["kcal"], -29.406, 2)

    def test_timings(self):
        parser = load_standalone_parser("result_tables").OrcaParser()
        parser.load_from_memory(
            "Timings for individual modules:\n\n"
            "Sum of individual times          ...        3.000 sec (=   0.050 min)\n"
            "Startup calculation              ...        1.000 sec (=   0.017 min)"
            "  33.3 %\n"
            "SCF iterations                   ...        2.000 sec (=   0.033 min)"
            "  66.7 %\n"
            "                             ****ORCA TERMINATED NORMALLY****\n"
            "TOTAL RUN TIME: 0 days 0 hours 0 minutes 3 seconds 120 msec\n",
            "t.out",
        )
        modules = parser.data["timings"]["modules"]
        self.assertIn(
            ("SCF iterations", 2.0), [(m["label"], m["seconds"]) for m in modules]
        )
        self.assertIn("3 seconds", parser.data["timings"]["total"])


class TestSpectra(unittest.TestCase):
    def test_vcd(self):
        for version, data in _both("vcd"):
            with self.subTest(orca=version):
                vcd = [m.get("vcd") for m in data["frequencies"]][-6:]
                np.testing.assert_allclose(
                    vcd, [197.37, -7.37, 8.27, -6.2, -49.9, 24.4], atol=0.5
                )

    def test_phosphorescence(self):
        esd = _data("phosp_orca7")["esd"]
        self.assertEqual(esd["kind"], "phosphorescence")
        self.assertIn(
            ["Phosphorescence rate constant", "9.974107e-01 s-1"], esd["rows"]
        )
        spectrum = esd["spectrum"]
        peak = int(np.argmax(spectrum["total"]))
        self.assertAlmostEqual(spectrum["energy"][peak], 21362.830044)
        self.assertAlmostEqual(
            spectrum["total"][peak], spectrum["fc"][peak] + spectrum["ht"][peak], 4
        )
        first = _data("phosp_orca7")["socme"][0]
        self.assertEqual((first["triplet"], first["singlet"]), (1, 0))
        self.assertAlmostEqual(first["norm"], 58.97)

    def test_rate_constants(self):
        for name, value in (
            ("phosp_orca6", "8.195425e-01 s-1"),
            ("phosp_orca7", "9.974107e-01 s-1"),
            ("fluor_orca6", "1.834915e+05 s-1"),
            ("fluor_orca7", "1.834913e+05 s-1"),
        ):
            with self.subTest(output=name):
                rows = dict(map(tuple, _data(name)["esd"]["rows"]))
                self.assertIn(value, rows.values())

    def test_date_of_the_spectrum_file_is_shown(self):
        curves = gui_harness.load_isolated("curve_analysis")
        path = _data("phosp_orca7")["esd"]["path"]
        self.assertRegex(
            curves._file_label(path), r"^phosp\.spectrum, written \d{4}-\d\d-\d\d"
        )

    def test_missing_spectrum_file_is_named(self):
        esd = _data("fluor_orca7")["esd"]
        self.assertEqual((esd["file"], esd["spectrum"]), ("fluor.spectrum", None))


class TestConformers(unittest.TestCase):
    def test_table_and_structures(self):
        found = _data("goat_orca7")["conformers"]
        self.assertAlmostEqual(found["rows"][1]["energy_kcal"], 0.681)
        self.assertAlmostEqual(found["rows"][1]["percent"], 14.7)
        self.assertEqual(len(found["structures"]), len(found["rows"]))
        self.assertAlmostEqual(found["structures"][0]["energy"], -15.4521546935)
        rows = _data("goat_orca6")["conformers"]["rows"]
        self.assertAlmostEqual(rows[1]["energy_kcal"], 0.681)
        self.assertAlmostEqual(rows[1]["percent"], 14.85)

    def test_ensemble_of_another_run_is_not_used(self):
        # The file beside both outputs belongs to the ORCA 7 one.
        self.assertEqual(_data("goat_orca6")["conformers"]["structures"], [])


class TestDensity(unittest.TestCase):
    def setUp(self):
        self.density = gui_harness.load_isolated("density")

    def test_orbitals_of_an_earlier_cycle_are_noticed(self):
        path = os.path.join(FOLDER, "..", "o2-opt_orb.out")
        with open(path, encoding="utf-8", errors="replace") as fh:
            lines = fh.read().split("\n")
        for count, outdated in ((2600, True), (len(lines), False)):
            with self.subTest(lines=count):
                parser = load_standalone_parser("cut").OrcaParser()
                parser.load_from_memory("\n".join(lines[:count]), "o2.out")
                self.assertTrue(parser.data["mo_coeffs"])
                self.assertIs(parser.data["mo_geometry_outdated"], outdated)

    def test_partial_orbital_list_is_refused(self):
        data = _data("dens_orca7")
        some = dict(list(data["mo_coeffs"].items())[1:])
        with self.assertRaises(self.density.IncompleteOrbitalsError):
            self.density.occupied_orbitals(some, data["orbital_energies"])
        with self.assertRaises(self.density.IncompleteOrbitalsError):
            self.density.occupied_orbitals({}, data["orbital_energies"])


class TestTabs(unittest.TestCase):
    def setUp(self):
        self.tables = gui_harness.load_isolated("result_tables")

    def test_every_row_fills_its_columns(self):
        names = [n[:-4] for n in sorted(os.listdir(FOLDER)) if n.endswith(".out")]
        titles = set()
        for name in names:
            data = _data(name)
            for make in (
                self.tables.electric_tabs,
                self.tables.timing_tabs,
                self.tables.epr_tabs,
                self.tables.soc_tabs,
                self.tables.solvation_tabs,
                self.tables.interaction_tabs,
            ):
                for title, headers, rows in make(data):
                    titles.add(title)
                    with self.subTest(output=name, tab=title):
                        self.assertTrue(rows)
                        self.assertEqual({len(r) for r in rows}, {len(headers)})
        self.assertGreaterEqual(len(titles), 14)

    def test_no_data_means_no_tabs(self):
        for make in (
            self.tables.electric_tabs,
            self.tables.timing_tabs,
            self.tables.epr_tabs,
            self.tables.soc_tabs,
            self.tables.solvation_tabs,
            self.tables.interaction_tabs,
        ):
            self.assertEqual(make({}), [])

    def test_printed_kcal_is_not_recomputed(self):
        tabs = {
            t: rows for t, _h, rows in self.tables.interaction_tabs(_data("eda_orca7"))
        }
        self.assertIn(["Pauli Energy", "0.251167690", "157.61"], tabs["EDA"])


class TestDensityOfStates(unittest.TestCase):
    def setUp(self):
        self.curves = gui_harness.load_isolated("curve_analysis")

    def test_integrates_to_the_number_of_levels(self):
        grid = np.linspace(-20, 20, 8001)
        dos = self.curves.density_of_states([-5.0, 0.0, 3.0], grid, 0.5)
        self.assertAlmostEqual(float(dos.sum() * (grid[1] - grid[0])), 3.0, 6)
        half = self.curves.density_of_states([0.0], [0.0, 0.25], 0.5)
        self.assertAlmostEqual(half[1] / half[0], 0.5)

    def test_occupied_part_counts_electrons(self):
        """A singly occupied ROHF level holds one electron, not two."""
        dialog = self.curves.DosDialog.__new__(self.curves.DosDialog)
        dialog.levels = {"restricted": [(-9.0, 2.0), (-5.0, 1.0), (3.0, 0.0)]}
        dialog.homo = -5.0
        for name, value in (("spin_min", -20), ("spin_max", 15), ("spin_fwhm", 0.5)):
            setattr(dialog, name, MagicMock(value=MagicMock(return_value=value)))
        dialog.chk_shift = MagicMock(isChecked=MagicMock(return_value=False))
        _headers, (grid, total, occupied) = dialog.curves()
        step = grid[1] - grid[0]
        self.assertAlmostEqual(float(total.sum() * step), 6.0, 6)
        self.assertAlmostEqual(float(occupied.sum() * step), 3.0, 6)

    def test_levels_by_spin(self):
        levels = self.curves.orbital_levels(_data("dens_orca7")["orbital_energies"])
        self.assertEqual(set(levels), {"alpha", "beta"})
        self.assertEqual(sum(o for _e, o in levels["alpha"]), 5)
        self.assertEqual(sum(o for _e, o in levels["beta"]), 4)


class TestConformerDialog(unittest.TestCase):
    def test_selected_row_is_drawn(self):
        module = gui_harness.load_isolated("conformer_analysis")
        dialog = module.ConformerDialog.__new__(module.ConformerDialog)
        dialog.owner = MagicMock()
        dialog.conformers = _data("goat_orca7")["conformers"]
        dialog.table = MagicMock()
        dialog.table.currentRow.return_value = 2
        dialog.on_selected()
        frame = dialog.conformers["structures"][2]
        dialog.owner.load_structure_3d.assert_called_once_with(
            structure=(frame["atoms"], frame["coords"])
        )


if __name__ == "__main__":
    unittest.main()
