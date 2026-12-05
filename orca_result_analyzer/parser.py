"""OrcaParser: assembles the parsing mixins and drives parse_all's step order."""

import re

from .parser_structure import _StructureParsingMixin
from .parser_electronic import _ElectronicParsingMixin
from .parser_properties import _PropertyParsingMixin, AU_TO_DEBYE
from .parser_spectra import _SpectraParsingMixin, IMAGINARY_FREQ_THRESHOLD

__all__ = [
    "AU_TO_DEBYE",
    "IMAGINARY_FREQ_THRESHOLD",
    "OrcaParser",
    "ParseCancelled",
]


class ParseCancelled(Exception):
    """Raised by a progress callback to abort ``parse_all`` between steps."""


class OrcaParser(
    _StructureParsingMixin,
    _ElectronicParsingMixin,
    _PropertyParsingMixin,
    _SpectraParsingMixin,
):
    """Parser for ORCA quantum chemistry output files"""

    def __init__(self):
        self.filename = ""
        self.raw_content = ""
        self.lines = []
        self._reset_data()

    def _reset_data(self):
        """Discard every result derived from the previous input."""
        self.data = {
            "scf_traces": [],  # List of SCF energy values per iteration
            "converged": False,
            "scf_energy": None,
            "atoms": [],
            "coords": [],
            "charge": 0,
            "mult": 1,
            "frequencies": [],  # List of dicts: {freq, ir, raman, vector}
            "excitation_energies": [],  # TDDFT
            "dipole": None,
            "dipoles": None,
            "nmr_shielding": [],
            "nmr_couplings": [],
            "charges": {},  # Type -> List
            "version": None,
            "scan_steps": [],
            "all_steps": [],
            "termination_status": "Running",
        }

    #: (method name, label) in execution order. Gradients must be parsed
    #: before the trajectory so they can be linked to it.
    PARSE_STEPS = (
        ("parse_basic", "Reading job information"),
        ("parse_gradients", "Reading gradients"),
        ("parse_trajectory", "Reading trajectory"),
        ("parse_frequencies", "Reading vibrational frequencies"),
        ("parse_thermal", "Reading thermochemistry"),
        ("parse_mo_coeffs", "Reading MO coefficients"),
        ("parse_orbital_energies", "Reading orbital energies"),
        ("parse_charges", "Reading atomic charges"),
        ("parse_mayer_bond_orders", "Reading Mayer bond orders"),
        ("parse_nbo_orbitals", "Reading NBO orbitals"),
        ("parse_nbo_hybrids", "Reading NBO hybrids"),
        ("parse_nbo_perturbation", "Reading NBO perturbation analysis"),
        ("parse_nbo_totals", "Reading NBO Lewis totals"),
        ("parse_nbo_population", "Reading NBO population breakdown"),
        ("parse_nbo_configurations", "Reading NBO electron configurations"),
        ("parse_nbo_nao", "Reading NAO occupancies"),
        ("parse_nbo_bending", "Reading NBO bond bending"),
        ("parse_dipole", "Reading dipole moment"),
        ("parse_spin_contamination", "Reading spin contamination"),
        ("parse_dispersion", "Reading dispersion correction"),
        ("parse_energy_components", "Reading energy components"),
        ("parse_tddft", "Reading TD-DFT excitations"),
        ("parse_nmr", "Reading NMR data"),
        ("parse_basis_set", "Reading basis set"),
        ("parse_scf_trace", "Reading SCF convergence"),
        ("parse_scan_results_table", "Reading scan results"),
    )

    def load_from_memory(self, content, filename="", progress=None):
        """Store the ORCA output text and run parse_all on it."""
        self._reset_data()
        self.filename = filename
        self.raw_content = content
        lines = content.splitlines()
        # Concatenated runs and compound jobs must not share final properties.
        start = 0
        version_line = None
        for i, line in enumerate(lines):
            if re.match(r"^\s*Program Version\s+\d", line):
                start = i
                version_line = line
            elif re.match(r"^\s*\*?\s*JOB NUMBER\s+\d+\s*\*?\s*$", line):
                start = i
        self.lines = lines[start:]
        if version_line and not any("Program Version" in line for line in self.lines):
            self.lines.insert(0, version_line)
        self.parse_all(progress=progress)

    def parse_all(self, progress=None):
        """Run every parse step.

        *progress* is called as ``progress(done, total, label)`` before each
        step and once when finished; it may raise ``ParseCancelled`` to abort.
        """
        total = len(self.PARSE_STEPS)
        for done, (method, label) in enumerate(self.PARSE_STEPS):
            if progress is not None:
                progress(done, total, label)
            getattr(self, method)()
        if progress is not None:
            progress(total, total, "Finished")
