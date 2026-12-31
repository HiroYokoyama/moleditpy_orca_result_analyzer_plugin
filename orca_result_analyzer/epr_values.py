"""What an ORCA output gives for the isotropic EPR spectrum, and why it may not."""

_ELEMENTS = (
    "X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn "
    "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl "
    "Mc Lv Ts Og"
).split()


def epr_values(data):
    """Calculated values for the spectrum window.

    ``reasons`` is not empty when no spectrum can be drawn from calculated values
    alone. ``g`` lists (name, g(iso)) and may be empty. ``missing`` maps a reason to
    the (index, symbol) of the nuclei without a usable coupling.
    """
    source = data.get("hyperfine_source") or {}
    atoms = {
        i: symbol
        for i, symbol in enumerate(data.get("atoms") or [])
        if symbol in _ELEMENTS[1:]
    }
    charges = data.get("nuclear_charges") or []
    nuclei, no_core, uncovered = [], [], dict(atoms)
    for n in data.get("epr_nuclei") or []:
        index, symbol = n["atom_idx"], n["atom_sym"]
        if n.get("a_iso") is None or n.get("a_iso_off") or not n.get("spin"):
            continue
        uncovered.pop(index, None)
        if index < len(charges) and charges[index] < _ELEMENTS.index(symbol):
            no_core.append((index, symbol))
            continue
        nuclei.append(
            {
                "index": index,
                "symbol": symbol,
                "isotope": f"{n.get('isotope', '')}{symbol}",
                "spin": n["spin"],
                "a_mhz": n["a_iso"],
            }
        )
    missing = {
        "No calculated coupling, no splitting drawn": list(uncovered.items()),
        "Core replaced by an ECP, no splitting drawn": no_core,
    }
    reasons = _reasons(data, source, nuclei)
    return {
        "reasons": reasons,
        "g": [
            (g["method"] or f"g-matrix {k}", g["g_iso"])
            for k, g in enumerate(data.get("g_matrices") or [], start=1)
            if not g.get("outdated")
        ],
        "nuclei": nuclei,
        "missing": {k: v for k, v in missing.items() if v},
        "label": "A(iso)",
        "source": f"A(iso) as printed by ORCA ({source.get('method') or 'SCF'}).",
    }


def _reasons(data, source, nuclei):
    if not nuclei:
        return [
            "This output has no isotropic hyperfine coupling to draw a spectrum from. "
            "ORCA calculates it with, for example, Nuclei = all H { aiso } in the "
            "%eprnmr block."
        ]
    reasons = []
    mult = source.get("multiplicity") or data.get("mult")
    if str(mult) != "2":
        reasons.append(
            f"The couplings belong to a state of multiplicity {mult}. The spectrum is "
            "that of one unpaired electron (S = 1/2)."
        )
    if data.get("zero_field_splitting"):
        reasons.append("The state has a zero-field splitting.")
    if data.get("exchange_coupling"):
        reasons.append(
            "A broken-symmetry calculation gives the couplings of one determinant, not "
            "of a spin state."
        )
    if source.get("reference") == "ROHF" and source.get("method", "SCF") == "SCF":
        reasons.append(
            "An ROHF density has no spin polarization, so that its isotropic couplings "
            "are not meaningful."
        )
    if source.get("outdated"):
        reasons.append(
            "The couplings were printed for an earlier structure than the last one."
        )
    return reasons
