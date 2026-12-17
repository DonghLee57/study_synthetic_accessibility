#!/usr/bin/env python3
"""MLIP registry: which interatomic potential produces the physics features, and where its results live.

Every file computed by one MLIP is stored under ``database/mlip/<tag>/`` with the same file names for
every tag, so a second MLIP is added by registering a tag in ``MODELS`` and re-running the ``run_*`` scripts with
the environment variable ``PRECURSOR_MLIP=<tag>``. Without it, every script (calculations, analyses,
HTML report) uses ``DEFAULT``.

    database/mlip/<tag>/element_refs.json            isolated-atom and standard-state energies (eV/atom)
    database/mlip/<tag>/features_phase2_55.json      per-molecule physics features (one file per molecule set)
    ...
    database/mlip/<tag>/derived/                     analyses built from these results (unified DB, model search,
                                                     uMLIP ensemble, ligand redistribution, ...); see derived_path

Usage:
    python scripts/benchmark/mlip.py refs --mlip 7net-omni_matpes_pbe     # compute element_refs.json
"""

from __future__ import annotations

import argparse
import json
import os
from typing import Any, Dict, Optional

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MLIP_ROOT = os.path.join(PROJECT_ROOT, "database", "mlip")

# tag -> SevenNetCalculator keyword arguments and a display label
MODELS: Dict[str, Dict[str, Any]] = {
    "7net-0": {"label": "SevenNet-0", "calc": {"model": "7net-0"}},
    "7net-omni_matpes_pbe": {
        "label": "SevenNet-Omni (MatPES-PBE)",
        "calc": {"model": "7net-omni", "modal": "matpes_pbe", "enable_flash": True},
    },
    # small model for plumbing tests only (CLAUDE.md); not used for physics results
    "sevennet-nano-5.5": {"label": "SevenNet-nano-5.5", "calc": {"model": "sevennet-nano-5.5", "enable_flash": True}},
}

# MLIP whose results the analyses and the report use: the physics model (CLAUDE.md), now that its dimer v2
# search (run_dimer_ensemble_v2.py) exists. PRECURSOR_MLIP=7net-0 reads the archived 7net-0 results.
DEFAULT = "7net-omni_matpes_pbe"
# The resolved-path NEB benchmark (stages 1-3) exists only for 7net-omni, so the NEB section reads it.
NEB_TAG = "7net-omni_matpes_pbe"
ACTIVE = os.environ.get("PRECURSOR_MLIP", DEFAULT)
if ACTIVE not in MODELS:
    raise ValueError(f"PRECURSOR_MLIP={ACTIVE!r} is not a tag in mlip.MODELS: {sorted(MODELS)}")


def label(tag: Optional[str] = None) -> str:
    return MODELS[tag or ACTIVE]["label"]


def prose_mismatch_banner() -> str:
    """Report banner (and a console warning) when ACTIVE is not DEFAULT: the report prose quotes DEFAULT numbers,
    while tables, figures and the explorer follow ACTIVE. Empty string for a DEFAULT build."""
    if ACTIVE == DEFAULT:
        return ""
    print(f"[warn] PRECURSOR_MLIP={ACTIVE}: report prose quotes {DEFAULT} numbers; a banner marks the mismatch.")
    return (
        '<div style="position:sticky; top:0; z-index:9999; background:#fef3c7; color:#92400e; '
        'border-bottom:2px solid #f59e0b; padding:8px 16px; font-size:0.85rem; font-weight:600;">'
        f"이 보고서는 PRECURSOR_MLIP={ACTIVE} 데이터로 생성되었습니다. 표·그림·탐색기는 {label()} 값이지만, "
        f"본문에 직접 쓴 수치는 기본 모델 {label(DEFAULT)} 기준이라 서로 맞지 않을 수 있습니다.</div>"
    )


def data_dir(tag: Optional[str] = None) -> str:
    return os.path.join(MLIP_ROOT, tag or ACTIVE)


def data_path(name: str, tag: Optional[str] = None) -> str:
    """Path of result file ``name`` for ``tag`` (default: ACTIVE)."""
    return os.path.join(data_dir(tag), name)


def derived_path(name: str, tag: Optional[str] = None) -> str:
    """Path of analysis output ``name`` built from ``tag``'s results (default: ACTIVE)."""
    return os.path.join(data_dir(tag), "derived", name)


def geometry_hash(obj: Any) -> str:
    """16-hex SHA-1 of a geometry payload (dicts and lists of symbols, positions, ...), every float rounded to
    4 decimals, so a structure hashes the same whichever process or file wrote it. A SevenNet feature record
    stores the hash of its start geometry, and a MACE/ORB BDE the hash of the SevenNet geometry it was taken
    on, so a result computed from another structure is recognised as stale."""
    import hashlib

    def norm(o: Any) -> Any:
        if hasattr(o, "tolist"):  # numpy array or scalar
            o = o.tolist()
        if isinstance(o, float):
            r = round(o, 4)
            return 0.0 if r == 0 else r  # -0.0 -> 0.0
        if isinstance(o, dict):
            return {str(k): norm(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [norm(v) for v in o]
        return o

    text = json.dumps(norm(obj), sort_keys=True, separators=(",", ":"))
    return hashlib.sha1(text.encode("utf-8")).hexdigest()[:16]


def make_calculator(tag: Optional[str] = None, device: Optional[str] = None):
    """SevenNet ASE calculator for ``tag``. Flash kernels need CUDA, so they are dropped on CPU."""
    import torch
    from sevenn.calculator import SevenNetCalculator

    kw = dict(MODELS[tag or ACTIVE]["calc"])
    if device is None:
        device = "cuda" if torch.cuda.is_available() else "cpu"
    if device == "cpu":
        kw.pop("enable_flash", None)
    return SevenNetCalculator(device=device, **kw)


_REFS_CACHE: Dict[str, Dict[str, Dict[str, float]]] = {}


def element_refs(tag: Optional[str] = None) -> Dict[str, Dict[str, float]]:
    """``{"isolated_atom_ev": {...}, "standard_state_ev": {...}}`` stored for ``tag``."""
    tag = tag or ACTIVE
    if tag not in _REFS_CACHE:
        with open(data_path("element_refs.json", tag), "r", encoding="utf-8") as fh:
            d = json.load(fh)
        _REFS_CACHE[tag] = {"isolated_atom_ev": d["isolated_atom_ev"], "standard_state_ev": d["standard_state_ev"]}
    return _REFS_CACHE[tag]


def compute_element_refs(calc, isolated_elements, standard_elements) -> Dict[str, Dict[str, float]]:
    """Isolated atoms in a 50 A open box, and standard states (bulk crystals, X2 / P4 gas molecules)."""
    import numpy as np
    from ase import Atoms
    from ase.build import bulk, molecule
    from ase.optimize import LBFGS

    iso: Dict[str, float] = {}
    for sym in isolated_elements:
        at = Atoms(sym, positions=[[0.0, 0.0, 0.0]], cell=[50.0, 50.0, 50.0], pbc=False)
        at.calc = calc
        iso[sym] = round(float(at.get_potential_energy()), 4)

    wanted = set(standard_elements)
    std: Dict[str, float] = {}
    for sym, formula in [("H", "H2"), ("N", "N2"), ("O", "O2"), ("F", "F2"), ("Cl", "Cl2"), ("S", "S2")]:
        if sym not in wanted:
            continue
        at = molecule(formula)
        at.set_cell([50.0, 50.0, 50.0])
        at.set_pbc(False)
        at.calc = calc
        LBFGS(at, logfile=None).run(fmax=0.02, steps=50)
        std[sym] = round(float(at.get_potential_energy()) / len(at), 6)
    for sym, bl in [("Br", 2.28), ("I", 2.67)]:
        if sym not in wanted:
            continue
        at = Atoms(sym + "2", positions=[[0.0, 0.0, 0.0], [0.0, 0.0, bl]], cell=[50.0, 50.0, 50.0], pbc=False)
        at.calc = calc
        LBFGS(at, logfile=None).run(fmax=0.02, steps=40)
        std[sym] = round(float(at.get_potential_energy()) / 2.0, 6)
    if "P" in wanted:
        d = 2.21 / np.sqrt(2.0)
        p4 = Atoms("P4", positions=[[d, d, d], [d, -d, -d], [-d, d, -d], [-d, -d, d]], cell=[50.0] * 3, pbc=False)
        p4.calc = calc
        LBFGS(p4, logfile=None).run(fmax=0.02, steps=40)
        std["P"] = round(float(p4.get_potential_energy()) / 4.0, 6)
    bulk_specs = {
        "C": ("diamond", {"a": 3.567}), "Si": ("diamond", {"a": 5.431}), "Al": ("fcc", {"a": 4.05}),
        "Cu": ("fcc", {"a": 3.615}), "Ir": ("fcc", {"a": 3.839}), "Rh": ("fcc", {"a": 3.803}),
        "W": ("bcc", {"a": 3.165}), "Mo": ("bcc", {"a": 3.147}), "Ta": ("bcc", {"a": 3.301}),
        "Cr": ("bcc", {"a": 2.885}), "Ti": ("hcp", {"a": 2.951, "covera": 1.587}),
        "Zr": ("hcp", {"a": 3.232, "covera": 1.593}), "Hf": ("hcp", {"a": 3.196, "covera": 1.581}),
        "Co": ("hcp", {"a": 2.507, "covera": 1.623}), "Ru": ("hcp", {"a": 2.706, "covera": 1.582}),
        "Sn": ("diamond", {"a": 6.489}), "Ga": ("orthorhombic", {"a": 4.519, "b": 7.657, "c": 4.526}),
    }
    for sym in standard_elements:
        if sym in std:
            continue
        if sym in bulk_specs:
            struct, kw = bulk_specs[sym]
            at = bulk(sym, struct, **kw)
        else:
            at = bulk(sym)  # ASE reference crystal structure and lattice constant
        at.calc = calc
        std[sym] = round(float(at.get_potential_energy()) / len(at), 6)
    return {"isolated_atom_ev": iso, "standard_state_ev": std}


def _cmd_refs(args: argparse.Namespace) -> None:
    import sevenn

    base = element_refs("7net-0")  # same element sets as the archived 7net-0 tables
    calc = make_calculator(args.mlip, args.device)
    refs = compute_element_refs(calc, sorted(base["isolated_atom_ev"]), sorted(base["standard_state_ev"]))
    out = {
        "mlip": args.mlip,
        "calculator": MODELS[args.mlip]["calc"],
        "sevenn_version": sevenn.__version__,
        "protocol": "isolated atoms: single point in a 50 A open box; standard states: X2/P4 gas molecules "
                    "(LBFGS fmax 0.02) and bulk crystals at fixed lattice constants (see mlip.compute_element_refs)",
        **refs,
    }
    os.makedirs(data_dir(args.mlip), exist_ok=True)
    with open(data_path("element_refs.json", args.mlip), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(f"wrote {data_path('element_refs.json', args.mlip)}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("refs", help="compute element_refs.json for an MLIP tag")
    p.add_argument("--mlip", default=ACTIVE, choices=sorted(MODELS), help="MLIP tag (default: %(default)s)")
    p.add_argument("--device", default=None, help="cpu or cuda (default: cuda if available)")
    args = ap.parse_args()
    if args.cmd == "refs":
        _cmd_refs(args)


if __name__ == "__main__":
    main()
