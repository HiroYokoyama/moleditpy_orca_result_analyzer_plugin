"""OrcaParser: assembles the parsing mixins and drives parse_all's step order."""

import re

from .parser_structure import _StructureParsingMixin, irc_trajectory_steps
from .parser_electronic import _ElectronicParsingMixin
from .parser_properties import _PropertyParsingMixin, AU_TO_DEBYE
from .parser_results import _ResultTablesParsingMixin
from .parser_spectra import (
    _SpectraParsingMixin,
    IMAGINARY_FREQ_THRESHOLD,
    classify_imaginary,
    format_imaginary,
)

__all__ = [
    "AU_TO_DEBYE",
    "IMAGINARY_FREQ_THRESHOLD",
    "OrcaParser",
    "ParseCancelled",
    "classify_imaginary",
    "format_imaginary",
    "irc_trajectory_steps",
]


class ParseCancelled(Exception):
    """Raised by a progress callback to abort ``parse_all`` between steps."""


class OrcaParser(
    _StructureParsingMixin,
    _ElectronicParsingMixin,
    _PropertyParsingMixin,
    _SpectraParsingMixin,
    _ResultTablesParsingMixin,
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
            "frequency_sets": [],  # All frequency blocks in this job
            "excitation_energies": [],  # TDDFT
            "dipole": None,
            "dipoles": None,
            "dipole_densities": [],
            "atom_ghost": [],  # Parallel to atoms: True for ghost atoms (H:, NICS points)
            "nmr_shielding": [],
            "nics": [],  # Ghost-atom NMR points: {atom_idx, nics, coords}
            "nmr_couplings": [],
            "charges": {},  # Type -> List
            "version": None,
            "scan_steps": [],
            "all_steps": [],
            "mo_geometry_outdated": False,  # orbitals of an earlier cycle
            "virtual_orbitals_cut": False,  # only the first virtual levels printed
            "nuclear_charges": [],  # per atom, reduced by an ECP
            "rotational_constants": None,  # {"cm", "mhz"}
            "quadrupole": None,
            "polarizabilities": [],  # One per method, density and frequency
            "hyperpolarizability": None,  # {"xxx": value, ...}
            "g_matrices": [],
            "zero_field_splitting": [],
            "epr_nuclei": [],  # Hyperfine, EFG and Moessbauer values per nucleus
            "exchange_coupling": None,  # Broken-symmetry J
            "socme": [],  # Spin-orbit matrix elements <T|HSO|S>
            "soc_states": [],  # Spin-orbit corrected spectrum, as "tddft"
            "nto": [],
            "solvation": None,
            "timings": None,
            "eda": None,  # EDA-NOCV
            "led": None,  # Local energy decomposition
            "conformers": None,  # GOAT ensemble
            "esd": None,  # Excited-state dynamics
            "termination_status": "Running",
            "jobs": [],  # One summary per job; see job_summary
        }
        self.job_data = []

    #: (method name, label) in execution order. Gradients must be parsed
    #: before the trajectory so they can be linked to it.
    PARSE_STEPS = (
        ("parse_basic", "Reading job information"),
        ("parse_gradients", "Reading gradients"),
        ("parse_trajectory", "Reading trajectory"),
        ("parse_irc_path", "Reading IRC path"),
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
        ("parse_orca_signs", "Converting orbital sign conventions"),
        ("parse_scf_trace", "Reading SCF convergence"),
        ("parse_scan_results_table", "Reading scan results"),
        ("parse_orbital_geometry", "Checking the geometry of the orbitals"),
        ("parse_nuclear_charges", "Reading nuclear charges"),
        ("parse_electric_properties", "Reading electric properties"),
        ("parse_epr", "Reading EPR parameters"),
        ("parse_soc", "Reading spin-orbit coupling"),
        ("parse_nto", "Reading natural transition orbitals"),
        ("parse_solvation", "Reading solvation energies"),
        ("parse_timings", "Reading timings"),
        ("parse_interaction_energy", "Reading energy decomposition"),
        ("parse_goat", "Reading conformers"),
        ("parse_esd", "Reading excited-state dynamics"),
    )

    #: ORCA's banner for each job of a compound or ``$new_job`` input,
    #: framed in ``*`` or ``$`` depending on the version. A ``%compound`` step
    #: has "COMPOUND JOB  1"; the "COMPOUND JOB MainJOB" before them is no step.
    JOB_BANNER = re.compile(
        r"^\s*[*$]*\s*(?:JOB NUMBER|COMPOUND JOB)\s+(\d+)\s*[*$]*\s*$"
    )

    def load_from_memory(self, content, filename="", progress=None):
        """Store the ORCA output text and run parse_all on it.

        Top-level keys describe the last job only; ``data["jobs"]`` summarises
        every job of the final run and ``job_data`` holds each job's full dict.
        An IRC job's points take their geometries from ORCA's
        ``<name>_IRC_Full_trj.xyz`` beside *filename* when it matches.
        """
        self._reset_data()
        self.filename = filename
        self.raw_content = content
        lines = content.splitlines()
        # Concatenated runs and compound jobs must not share final properties.
        run_start = 0
        version_line = None
        for i, line in enumerate(lines):
            if re.match(r"^\s*Program Version\s+\d", line):
                run_start = i
                version_line = line
        banners = [
            i for i in range(run_start, len(lines)) if self.JOB_BANNER.match(lines[i])
        ]
        bounds = list(zip(banners, banners[1:] + [len(lines)])) or [
            (run_start, len(lines))
        ]
        keywords = self._job_keywords(
            lines[run_start : banners[0] if banners else None]
        )

        for k, (start, end) in enumerate(bounds):
            job_lines = lines[start:end]
            if version_line and not any("Program Version" in l for l in job_lines):
                job_lines.insert(0, version_line)
            if k < len(bounds) - 1:
                job = OrcaParser()
                job.filename = filename
                job.lines = job_lines
                job.parse_all(progress=self._job_progress(progress, k, len(bounds)))
                if job.data["termination_status"] == "Running":
                    # ORCA only moves on once a job has finished.
                    job.data["termination_status"] = "Terminated normally"
                self.job_data.append(job.data)
            else:
                self.lines = job_lines
                self.parse_all(progress=self._job_progress(progress, k, len(bounds)))
                self.job_data.append(self.data)
        for data in self.job_data:
            self.attach_irc_trajectory(data)
        numbers = [int(self.JOB_BANNER.match(lines[i]).group(1)) for i in banners]
        numbers = numbers or [1]
        self.data["jobs"] = [
            job_summary(
                n,
                data,
                # A compound step echoes its own input after its banner.
                (banners and self._job_keywords(lines[start:end])[0])
                or (keywords[n - 1] if 0 < n <= len(keywords) else ""),
            )
            for n, data, (start, end) in zip(numbers, self.job_data, bounds)
        ]

    @staticmethod
    def _job_progress(progress, k, n):
        """Map one job's step progress onto the whole file's."""
        if progress is None or n == 1:
            return progress

        def report(done, total, label):
            prefix = f"Job {k + 1}/{n}: " if done < total or k == n - 1 else ""
            progress(k * total + done, n * total, prefix + label)

        return report

    @staticmethod
    def _job_keywords(echo_lines):
        """The ``!`` keyword lines of each job in the input echo."""
        keywords = [[]]
        for line in echo_lines:
            match = re.match(r"^\|\s*\d+>\s?(.*)$", line)
            if not match:
                continue
            text = match.group(1).strip()
            if text.lower().startswith("$new_job"):
                keywords.append([])
            elif text.startswith("!"):
                keywords[-1].append(text[1:].strip())
        return [" ".join(k) for k in keywords]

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


def job_summary(index, data, keywords=""):
    """The per-job values listed under ``data["jobs"]``."""
    all_freqs = [m.get("freq", 0.0) for m in data.get("frequencies") or []]
    freqs = [f for f in all_freqs if f]
    imaginary, soft = classify_imaginary(all_freqs)
    thermal = data.get("thermal") or {}
    s2 = data.get("spin_s2")
    return {
        "index": index,
        "keywords": keywords,
        "scf_energy": data.get("scf_energy"),
        "spin_s2": s2.get("actual") if isinstance(s2, dict) else None,
        "optimized": any(
            step.get("type") == "opt_final" for step in data.get("scan_steps") or []
        )
        or None,
        "thermal": dict(thermal) if thermal else None,
        "n_frequencies": len(freqs),
        "n_imaginary": len(imaginary),
        "n_soft_imaginary": len(soft),
        "imaginary_freqs": imaginary,
        "n_excited_states": len(data.get("tddft") or []),
        "n_nmr_shieldings": len(data.get("nmr_shielding") or []),
        "n_irc_points": len(data.get("irc_path") or []),
    }
