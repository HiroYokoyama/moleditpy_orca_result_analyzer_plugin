"""Window of the isotropic EPR spectrum drawn from the calculated g and A values."""

import os

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
)

from . import epr_simulation as sim
from .bond_analysis import _make_table
from .curve_analysis import _CurveDialog
from .settings import load_section, save_section

_SETTINGS_KEY = "epr_spectrum"
#: Unit of the field: (name, units per mT, decimals of the fields).
_UNITS = (("mT", 1.0, 4), ("G", 10.0, 3))
_A_MT_COLUMN = 4
_AVERAGE_COLUMN = 5


def average_couplings(nuclei):
    """Couplings in MHz, those of one ``group`` replaced by their mean."""
    groups = {}
    for n in nuclei:
        if n["group"]:
            groups.setdefault(n["group"], []).append(n["a_mhz"])
    return [
        sum(groups[n["group"]]) / len(groups[n["group"]]) if n["group"] else n["a_mhz"]
        for n in nuclei
    ]


class EprSpectrumDialog(_CurveDialog):
    """Field-swept solution spectrum with a chosen frequency, line width and shape."""

    def __init__(self, parent, data, source=None):
        super().__init__(parent, "EPR Spectrum (isotropic)", source, "_epr")
        self.resize(900, 860)
        self.root.setStretch(0, 1)  # the plot takes the spare height
        self.settings_file = os.path.join(os.path.dirname(__file__), "settings.json")
        self.g_values = [
            (g["method"] or f"g-matrix {k}", g["g_iso"])
            for k, g in enumerate(data.get("g_matrices") or [], start=1)
        ]
        self.nuclei = [
            {
                "label": f"{n['atom_idx']} {n['atom_sym']}",
                "isotope": f"{n.get('isotope', '')}{n['atom_sym']}",
                "spin": n["spin"],
                "a_mhz": n["a_iso"],
                "used": n["atom_sym"] not in sim.MOSTLY_NONMAGNETIC,
                "group": 0,
            }
            for n in sim.hyperfine_nuclei(data)[0]
        ]
        self.limits = sim.limitations(data)
        self._unit = 0

        self.spin_frequency = self._spin("Microwave (GHz):", 9.5, 0.1, 2000.0, 4, 0.1)
        self.spin_width = self._spin("Line width ΔBpp:", 0.05, 0.001, 100.0, 4, 0.01)
        self.spin_width.setToolTip(
            "Peak-to-peak width of the first derivative (ΔBpp) of one line.\n"
            "Choose it to match the experiment: it is not calculated."
        )
        self.combo_shape = self._combo(("Lorentzian", "Gaussian"))
        self.combo_mode = self._combo(("First derivative", "Absorption"))
        self.combo_unit = self._combo([u[0] for u in _UNITS], self.on_unit)
        self.controls.addStretch()

        self.controls = QHBoxLayout()
        self.root.addLayout(self.controls)
        self.chk_auto = QCheckBox("Auto range")
        self.chk_auto.setChecked(True)
        self.chk_auto.toggled.connect(self.on_auto)
        self.controls.addWidget(self.chk_auto)
        self.spin_min = self._spin("From:", 0.0, 0.0, 1e6, 4, 1.0)
        self.spin_max = self._spin("to:", 0.0, 0.0, 1e6, 4, 1.0)
        self.chk_sticks = QCheckBox("Sticks")
        self.chk_sticks.setChecked(True)
        self.chk_sticks.setToolTip(
            "Positions and relative intensities of the lines. Lines closer than a "
            "tenth of the line width are drawn as one."
        )
        self.chk_sticks.toggled.connect(self.redraw)
        self.controls.addWidget(self.chk_sticks)
        self.combo_g = None
        if len(self.g_values) > 1:
            self.controls.addWidget(QLabel("g-matrix:"))
            self.combo_g = self._combo(
                [name for name, _g in self.g_values], start=len(self.g_values) - 1
            )
        self.controls.addStretch()

        self.lbl_values = QLabel()
        self.lbl_values.setWordWrap(True)
        self.root.addWidget(self.lbl_values)
        self.lbl_limits = QLabel()
        self.lbl_limits.setWordWrap(True)
        self.lbl_limits.setStyleSheet("color: #c0392b;")
        self.root.addWidget(self.lbl_limits)
        self.table = None
        if self.nuclei:
            self._add_table()
        self._add_buttons()
        self.load_settings()
        self.on_auto(True)

    # -- controls ----------------------------------------------------------

    def _spin(self, label, value, low, high, decimals, step):
        self.controls.addWidget(QLabel(label))
        spin = QDoubleSpinBox()
        spin.setKeyboardTracking(False)
        spin.setDecimals(decimals)
        spin.setRange(low, high)
        spin.setSingleStep(step)
        spin.setValue(value)
        spin.valueChanged.connect(self.redraw)
        self.controls.addWidget(spin)
        return spin

    def _combo(self, names, slot=None, start=0):
        combo = QComboBox()
        combo.addItems(list(names))
        combo.setCurrentIndex(start)
        combo.currentIndexChanged.connect(slot or self.redraw)
        self.controls.addWidget(combo)
        return combo

    def _add_table(self):
        headers = ["Atom", "Isotope", "I", "A(iso) (MHz)", "", "Averaged"]
        rows = [
            [
                n["label"],
                n["isotope"],
                f"{n['spin']:g}",
                f"{n['a_mhz']:.4f}",
                "",
                "",
            ]
            for n in self.nuclei
        ]
        self.table = _make_table(headers, rows)
        # Rules for items would hide the ticks in the Windows 11 style.
        self.table.setStyleSheet(
            "QTableWidget { selection-background-color: #cfe5ff; selection-color: #000; }"
        )
        self.table.verticalHeader().setDefaultSectionSize(24)
        for r, n in enumerate(self.nuclei):
            item = self.table.item(r, 0)
            item.setFlags(
                Qt.ItemFlag.ItemIsEnabled
                | Qt.ItemFlag.ItemIsSelectable
                | Qt.ItemFlag.ItemIsUserCheckable
            )
            item.setCheckState(
                Qt.CheckState.Checked if n["used"] else Qt.CheckState.Unchecked
            )
        self.table.setMaximumHeight(190)
        self.table.itemChanged.connect(self.on_item_changed)
        row = QHBoxLayout()
        row.addWidget(self.table)
        column = QVBoxLayout()
        for text, tip, slot in (
            (
                "Include Selected",
                "Let the selected nuclei split the lines.",
                lambda: self.set_used(True),
            ),
            (
                "Leave Out Selected",
                "Draw the spectrum without the selected nuclei.",
                lambda: self.set_used(False),
            ),
            (
                "Average Selected",
                "Use the mean coupling of the selected nuclei, for nuclei that a fast "
                "motion makes equivalent.",
                self.average_selected,
            ),
            (
                "Undo Average",
                "Use the calculated coupling of each selected nucleus again.",
                self.separate_selected,
            ),
        ):
            button = QPushButton(text)
            button.setToolTip(tip)
            button.clicked.connect(slot)
            column.addWidget(button)
        column.addStretch()
        row.addLayout(column)
        self.root.addLayout(row)
        if any(not n["used"] for n in self.nuclei):
            note = QLabel(
                "Nuclei of elements whose magnetic isotopes are rare in nature, such "
                "as 13C and 17O, are left out until you tick them."
            )
            note.setWordWrap(True)
            self.root.addWidget(note)

    def _selected(self):
        return sorted({index.row() for index in self.table.selectedIndexes()})

    def on_item_changed(self, item):
        """Follow the check box of a nucleus."""
        if item.column() == 0:
            checked = item.checkState() == Qt.CheckState.Checked
            self.nuclei[item.row()]["used"] = checked
            self.redraw()

    def set_used(self, used):
        """Tick or untick the selected nuclei."""
        self.table.blockSignals(True)
        for r in self._selected():
            self.nuclei[r]["used"] = used
            self.table.item(r, 0).setCheckState(
                Qt.CheckState.Checked if used else Qt.CheckState.Unchecked
            )
        self.table.blockSignals(False)
        self.redraw()

    def average_selected(self, _checked=False):
        """Give the selected nuclei their mean coupling."""
        rows = self._selected()
        if len(rows) < 2 or len({self.nuclei[r]["isotope"] for r in rows}) > 1:
            QMessageBox.information(
                self, "Average", "Select two or more nuclei of the same isotope."
            )
            return
        group = max(n["group"] for n in self.nuclei) + 1
        for r in rows:
            self.nuclei[r]["group"] = group
        self.redraw()

    def separate_selected(self, _checked=False):
        """Return the selected nuclei to their own couplings."""
        for r in self._selected():
            self.nuclei[r]["group"] = 0
        self.redraw()

    def on_unit(self, index):
        """Show the same line width and range in the other unit."""
        old, new = _UNITS[self._unit], _UNITS[index]
        self._unit = index
        for spin, low, high, step in (
            (self.spin_width, 0.001, 100.0, 0.01),
            (self.spin_min, 0.0, 1e6, 1.0),
            (self.spin_max, 0.0, 1e6, 1.0),
        ):
            value = spin.value() / old[1]
            spin.blockSignals(True)
            spin.setDecimals(new[2])
            spin.setRange(low * new[1], high * new[1])
            spin.setSingleStep(step * new[1])
            spin.setValue(value * new[1])
            spin.blockSignals(False)
        self.redraw()

    def on_auto(self, checked):
        """Choose the field range from the lines, or leave it to the user."""
        self.spin_min.setEnabled(not checked)
        self.spin_max.setEnabled(not checked)
        self.redraw()

    # -- settings ----------------------------------------------------------

    def load_settings(self):
        """Restore the choices of the last window."""
        saved = load_section(self.settings_file, _SETTINGS_KEY)
        for key, spin in (
            ("frequency_ghz", self.spin_frequency),
            ("width_mt", self.spin_width),
        ):
            if isinstance(saved.get(key), (int, float)):
                spin.blockSignals(True)
                spin.setValue(saved[key])
                spin.blockSignals(False)
        for key, combo in (("shape", self.combo_shape), ("mode", self.combo_mode)):
            position = combo.findText(str(saved.get(key)))
            if position >= 0:
                combo.blockSignals(True)
                combo.setCurrentIndex(position)
                combo.blockSignals(False)
        self.chk_sticks.blockSignals(True)
        self.chk_sticks.setChecked(saved.get("sticks", True) is not False)
        self.chk_sticks.blockSignals(False)
        position = self.combo_unit.findText(str(saved.get("unit")))
        if position > 0:
            self.combo_unit.blockSignals(True)
            self.combo_unit.setCurrentIndex(position)
            self.combo_unit.blockSignals(False)
            self.on_unit(position)

    def save_settings(self):
        """Remember what does not depend on the molecule."""
        save_section(
            self.settings_file,
            _SETTINGS_KEY,
            {
                "frequency_ghz": self.spin_frequency.value(),
                "width_mt": self.spin_width.value() / _UNITS[self._unit][1],
                "shape": self.combo_shape.currentText(),
                "mode": self.combo_mode.currentText(),
                "unit": self.combo_unit.currentText(),
                "sticks": self.chk_sticks.isChecked(),
            },
        )

    def reject(self):
        """Route Esc through close() so that the settings are saved."""
        self.close()

    def closeEvent(self, event):
        """Save the settings."""
        self.save_settings()
        event.accept()

    # -- spectrum ----------------------------------------------------------

    def g_iso(self):
        """The chosen isotropic g value, that of the free electron without one."""
        if not self.g_values:
            return sim.FREE_ELECTRON_G
        return self.g_values[self.combo_g.currentIndex() if self.combo_g else -1][1]

    def _model(self):
        """(centre in mT, (splitting in mT, spin) of the ticked nuclei)."""
        g = self.g_iso()
        nuclei = [
            (sim.coupling_to_mt(a, g), n["spin"])
            for n, a in zip(self.nuclei, average_couplings(self.nuclei))
            if n["used"]
        ]
        return sim.resonance_field(self.spin_frequency.value(), g), nuclei

    def _spectrum(self):
        """(field, intensity, drawn width, lines), the fields in the chosen unit."""
        center, nuclei = self._model()
        scale = _UNITS[self._unit][1]
        width = self.spin_width.value() / scale
        if self.chk_auto.isChecked():
            reach = sim.half_extent(nuclei)
            reach += max(8 * width, 0.15 * reach)
            low, high = max(0.0, center - reach), center + reach
            for spin, value in ((self.spin_min, low), (self.spin_max, high)):
                spin.blockSignals(True)
                spin.setValue(value * scale)
                spin.blockSignals(False)
        else:
            low, high = sorted(
                (self.spin_min.value() / scale, self.spin_max.value() / scale)
            )
            high = max(high, low + width)
        field, intensity, drawn = sim.simulate(
            center,
            nuclei,
            width,
            low,
            high,
            gaussian=self.combo_shape.currentIndex() == 1,
            derivative=self.combo_mode.currentIndex() != 1,
        )
        lines, heights = sim.hyperfine_lines(center, nuclei, width / 10)
        return field * scale, intensity, drawn, (lines * scale, heights)

    def curves(self):
        """The field and the intensity, scaled to a maximum of 1."""
        field, intensity, _width, _lines = self._spectrum()
        return self._columns(field, intensity)

    def _columns(self, field, intensity):
        peak = abs(intensity).max() if len(intensity) else 0.0
        return (
            [
                f"Magnetic field ({_UNITS[self._unit][0]})",
                f"{self.combo_mode.currentText()} (arb. units)",
            ],
            [field, intensity / peak if peak > 0 else intensity],
        )

    def redraw(self, _value=None):
        """Recompute and draw the spectrum and update the texts."""
        field, intensity, drawn, (lines, heights) = self._spectrum()
        headers, (x, y) = self._columns(field, intensity)
        derivative = self.combo_mode.currentIndex() != 1
        axes = self.canvas.axes
        axes.clear()
        axes.plot(x, y, color="#1f5fa8", lw=1.3)
        low = -1.08 if derivative else -0.04
        if self.chk_sticks.isChecked():
            # A strip of its own below the curve.
            strip = 0.2 * (1.08 - low)
            base = low - strip
            axes.vlines(
                lines,
                base,
                base + 0.9 * strip * heights / heights.max(),
                color="#c0392b",
                lw=1.0,
            )
            low = base
        axes.set_ylim(low, 1.08)
        if len(x) > 1:
            axes.set_xlim(x[0], x[-1])
        axes.set_yticks([])
        axes.ticklabel_format(axis="x", useOffset=False)
        axes.set_xlabel(headers[0])
        axes.set_ylabel(headers[1])
        self._update_texts(drawn)
        self.canvas.draw_idle()

    def _update_texts(self, drawn):
        center, nuclei = self._model()
        unit, scale, decimals = _UNITS[self._unit]
        source = "calculated" if self.g_values else "free electron"
        self.lbl_values.setText(
            f"g(iso) = {self.g_iso():.5f} ({source}), centre at {center * scale:.2f} "
            f"{unit}. Microwave frequency, line width and line shape are your choice, "
            "not results of the calculation."
        )
        width = self.spin_width.value() / scale
        notes = list(self.limits)
        if drawn > width * 1.001:
            notes.append(
                f"Lines are drawn {drawn * scale:.{decimals}f} {unit} wide: the range "
                "is too large for the chosen width."
            )
        shift = sim.second_order_shift(center, nuclei)
        if shift > width / 2:
            notes.append(
                f"Large couplings: the second-order shifts, up to {shift * scale:.2g} "
                f"{unit}, are left out."
            )
        self.lbl_limits.setText("\n".join(notes))
        self.lbl_limits.setVisible(bool(notes))
        if self.table is None:
            return
        g = self.g_iso()
        couplings = average_couplings(self.nuclei)
        self.table.blockSignals(True)
        self.table.horizontalHeaderItem(_A_MT_COLUMN).setText(f"Splitting ({unit})")
        for r, (n, a) in enumerate(zip(self.nuclei, couplings)):
            splitting = abs(sim.coupling_to_mt(a, g)) * scale
            self.table.item(r, _A_MT_COLUMN).setText(f"{splitting:.{decimals}f}")
            self.table.item(r, _AVERAGE_COLUMN).setText(
                f"{a:.4f} MHz (group {n['group']})" if n["group"] else ""
            )
        self.table.blockSignals(False)
