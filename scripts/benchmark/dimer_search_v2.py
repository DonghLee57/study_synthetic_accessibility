"""Bridge-aware dimerization search (Delta E_dimer v2) on one uMLIP calculator.

Why v2: the v1 ensemble evaluated MACE/ORB on two monomers shifted apart by (span + 3.2 A),
so 3 of 4 models returned ~0 by construction; and the v1 SevenNet-0 search used only
void-to-void head-on poses with 35 relaxation steps, which never reaches the edge-sharing
M2(mu-L)2 dimers of Al2Cl6 / Al2Me6 / [Me2AlH]2.

Protocol (per molecule):
  1. Relax the monomer (LBFGS, fmax 0.02 eV/A, <= 200 steps).
  2. Build three pose families on the relaxed monomer:
       void   - v1 void-vector poses (az 0/90/180 + mu2 slip), kept for continuity;
       bridge - one donor atom L of B placed in the open void of A's center (3 rotations);
       edge   - edge-sharing rhombus M_A-L-M_B-L', B = A inverted through the rhombus center (4 rotations).
     Donors are the closest atom of each element bonded to the center (hydrides included).
  3. Screen every pose (LBFGS 40 steps), refine the 2 lowest (<= 300 steps, fmax 0.03).
  4. Reject collapsed (d_min < 0.65 A), exploded (|dE| > 250 kcal/mol) or reactive dimers
     (an intra-monomer bond stretched > 1.5x).
     Fallback: when both refined poses fail only that bond check, it is repeated with the bonds that also
     exist in the SMILES-embedded start geometry. A contact that appears only while the lone monomer relaxes
     (Li...CH3 in LiN(SiMe3)2, Cu...H in Cu(amidinate)) is released when the partner's donor binds, which is
     the dimer we want, not a reaction. Records with a passing pose are unaffected.
  Delta E_dimer = E(dimer) - 2 E(monomer)  # units: kcal/mol
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from ase import Atoms
from ase.data import atomic_numbers, covalent_radii
from ase.optimize import FIRE, LBFGS

EV_TO_KCAL = 23.060548  # (kcal/mol) / eV


def relax(syms: List[str], pos: np.ndarray, calc: Any, steps: int, fmax: float) -> Optional[Tuple[float, np.ndarray, int, float]]:
    """LBFGS relaxation with a FIRE fallback; returns (E eV, pos, steps, fmax), or None if every run collapsed."""
    pos = np.asarray(pos, dtype=float)
    best = None
    for opt_cls in (LBFGS, FIRE):
        at = Atoms(symbols=syms, positions=pos - pos.mean(0), cell=[60.0] * 3, pbc=False)
        at.calc = calc
        e0 = float(at.get_potential_energy())
        opt = opt_cls(at, logfile=None) if opt_cls is LBFGS else opt_cls(at, maxstep=0.10, logfile=None)
        opt.run(fmax=fmax, steps=steps)
        e = float(at.get_potential_energy())
        fm = float(np.max(np.linalg.norm(at.get_forces(), axis=1)))
        cand = (e, at.get_positions().copy(), int(opt.nsteps), fm)
        if _collapsed(cand[1]):
            continue  # nuclear collapse (uMLIP failure): never keep it as a minimum
        if best is None or cand[0] < best[0]:
            best = cand
        if e <= e0 + 1e-3:
            break
    return best


def _collapsed(pos: np.ndarray) -> bool:
    dm = np.linalg.norm(pos[:, None] - pos[None], axis=-1)
    np.fill_diagonal(dm, 99.0)
    return bool(dm.min() < 0.65)


def _rot_axis(axis: np.ndarray, ang: float) -> np.ndarray:
    axis = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * K @ K


def _rot_a_to_b(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = np.asarray(a, dtype=float) / np.linalg.norm(a)
    b = np.asarray(b, dtype=float) / np.linalg.norm(b)
    v = np.cross(a, b)
    c = float(a @ b)
    if np.linalg.norm(v) < 1e-8:
        if c > 0:
            return np.eye(3)
        perp = np.cross(a, [1.0, 0.0, 0.0] if abs(a[0]) < 0.9 else [0.0, 1.0, 0.0])
        return _rot_axis(perp, np.pi)
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx * (1.0 / (1.0 + c))


def _bonds(syms: List[str], pos: np.ndarray, scale: float = 1.25) -> List[Tuple[int, int, float]]:
    out = []
    z = [atomic_numbers[s] for s in syms]
    for i in range(len(syms)):
        for j in range(i + 1, len(syms)):
            d = float(np.linalg.norm(pos[i] - pos[j]))
            if d < scale * (covalent_radii[z[i]] + covalent_radii[z[j]]):
                out.append((i, j, d))
    return out


def donors(syms: List[str], pos: np.ndarray, c: int) -> List[int]:
    """Closest bonded atom of each element around the center (hydrides included), at most 3."""
    zc = atomic_numbers[syms[c]]
    best: Dict[str, Tuple[float, int]] = {}
    for i, s in enumerate(syms):
        if i == c:
            continue
        d = float(np.linalg.norm(pos[i] - pos[c]))
        if d < 1.25 * (covalent_radii[zc] + covalent_radii[atomic_numbers[s]]):
            if s not in best or d < best[s][0]:
                best[s] = (d, i)
    return [i for _, i in sorted(best.values())][:3]


def void_vector(pos: np.ndarray, syms: List[str], c: int) -> np.ndarray:
    """Unit vector into the largest open cone around the center (200-point Fibonacci sphere)."""
    coords = pos - pos[c]
    vecs = [coords[i] / np.linalg.norm(coords[i]) for i in range(len(syms))
            if i != c and np.linalg.norm(coords[i]) > 0.3 and not (syms[i] == "H" and np.linalg.norm(coords[i]) < 1.85)]
    if not vecs:
        return np.array([0.0, 0.0, 1.0])
    k = np.arange(200)
    phi = np.arccos(1.0 - 2.0 * (k + 0.5) / 200.0)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * k
    dirs = np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)
    return dirs[int(np.argmin(np.max(dirs @ np.asarray(vecs).T, axis=1)))]


def _min_z_shift(p1: np.ndarray, p2: np.ndarray, gap: float) -> float:
    dx = p1[:, None, 0] - p2[None, :, 0]
    dy = p1[:, None, 1] - p2[None, :, 1]
    r2 = dx * dx + dy * dy
    mask = r2 < gap * gap
    if not np.any(mask):
        return float(np.max(p1[:, 2]) - np.min(p2[:, 2]) + gap)
    return float(np.max((p1[:, None, 2] - p2[None, :, 2])[mask] + np.sqrt(gap * gap - r2[mask])))


def build_poses(syms: List[str], pos: np.ndarray, c: int) -> List[Tuple[str, np.ndarray]]:
    A = pos - pos[c]
    v = void_vector(A, syms, c)
    zc = atomic_numbers[syms[c]]
    poses: List[Tuple[str, np.ndarray]] = []

    # void (v1 continuity)
    p1 = A @ _rot_a_to_b(v, np.array([0.0, 0.0, 1.0])).T
    p2b = p1 @ np.diag([1.0, -1.0, -1.0]).T
    for name, az, slip, gap in (("void_az0", 0, 0.0, 2.45), ("void_az90", 90, 0.0, 2.45),
                                ("void_az180", 180, 0.0, 2.45), ("void_mu2_slip", 180, 1.30, 2.35)):
        p2 = p2b @ _rot_axis(np.array([0.0, 0.0, 1.0]), np.deg2rad(az)).T
        p2[:, 0] += slip
        p2[:, 2] += _min_z_shift(p1, p2, gap)
        poses.append((name, np.vstack([p1, p2])))

    for L in donors(syms, A, c):
        zl = atomic_numbers[syms[L]]
        # bridge: L of B in A's void
        d = 1.15 * (covalent_radii[zc] + covalent_radii[zl])
        B = (A - A[L]) @ _rot_a_to_b(A[c] - A[L], v).T
        for k, ang in enumerate((0.0, 2.0944, 4.1888)):
            Bk = B @ _rot_axis(v, ang).T + v * d
            if np.min(np.linalg.norm(A[:, None] - Bk[None], axis=-1)) >= 1.05:
                poses.append((f"bridge_{syms[L]}_r{k}", np.vstack([A, Bk])))
        # edge-sharing rhombus
        r = 1.08 * float(np.linalg.norm(A[L]))
        half = np.deg2rad(50.0 if syms[L] == "H" else 42.5)
        a, b = r * np.sin(half), r * np.cos(half)
        target = np.array([a, b, 0.0]) / r
        A1 = A @ _rot_a_to_b(A[L], target).T
        for k, ang in enumerate((0.0, np.pi / 2, np.pi, 1.5 * np.pi)):
            Ak = A1 @ _rot_axis(target, ang).T - np.array([a, 0.0, 0.0])
            Bk = -Ak
            if np.min(np.linalg.norm(Ak[:, None] - Bk[None], axis=-1)) >= 0.95:
                poses.append((f"edge_{syms[L]}_r{k}", np.vstack([Ak, Bk])))
    return poses


def _valid(syms2: List[str], p: np.ndarray, mono_bonds: List[Tuple[int, int, float]], n: int, de: float) -> bool:
    dm = np.linalg.norm(p[:, None] - p[None], axis=-1)
    np.fill_diagonal(dm, 99.0)
    if dm.min() < 0.65 or not (-250.0 <= de <= 250.0):
        return False
    for off in (0, n):
        for i, j, d0 in mono_bonds:
            if np.linalg.norm(p[i + off] - p[j + off]) > 1.5 * d0:
                return False
    return True


def search_dimer(syms: List[str], pos0: np.ndarray, c: int, calc: Any) -> Dict[str, Any]:
    """Run the v2 protocol; returns monomer/dimer energies, geometries and the best pose."""
    mono = relax(syms, pos0, calc, steps=200, fmax=0.02)
    if mono is None or mono[3] > 1.0:
        return {"de_dimer": None, "best_pose": None, "dimer_pos": None, "mono_pos": None,
                "failure": "monomer_relaxation_collapsed" if mono is None else f"monomer_not_converged(fmax={mono[3]:.2f})"}
    e_m, pos_m, n_m, fm_m = mono
    pos_m = pos_m - pos_m[c]
    n = len(syms)
    mono_bonds = _bonds(syms, pos_m)
    syms2 = syms + syms
    screened = []
    for name, p in build_poses(syms, pos_m, c):
        r1 = relax(syms2, p, calc, steps=40, fmax=0.03)
        if r1 is None:
            continue
        e, p1, _, _ = r1
        de = (e - 2.0 * e_m) * EV_TO_KCAL
        if _valid(syms2, p1, mono_bonds, n, de):
            screened.append((de, name, p1))
    screened.sort(key=lambda x: x[0])
    best: Optional[Tuple[float, str, np.ndarray, int, float]] = None
    refined = []
    for _, name, p in screened[:2]:
        r2 = relax(syms2, p, calc, steps=300, fmax=0.03)
        if r2 is None:
            continue
        e, p2, ns, fm = r2
        de = (e - 2.0 * e_m) * EV_TO_KCAL
        refined.append((de, name, p2, ns, fm))
        if _valid(syms2, p2, mono_bonds, n, de) and (best is None or de < best[0]):
            best = (de, name, p2, ns, fm)
    guard_bonds = None
    if best is None and refined:
        start_pairs = {(i, j) for i, j, _ in _bonds(syms, np.asarray(pos0, dtype=float))}
        guard_bonds = [b for b in mono_bonds if (b[0], b[1]) in start_pairs]
        for cand in refined:
            if _valid(syms2, cand[2], guard_bonds, n, cand[0]) and (best is None or cand[0] < best[0]):
                best = cand
    out: Dict[str, Any] = {
        "e_mono_ev": e_m, "mono_fmax": round(fm_m, 4), "mono_pos": np.round(pos_m, 4).tolist(),
        "n_poses": len(screened),
    }
    if best is None:
        out.update({"de_dimer": None, "best_pose": None, "dimer_pos": None})
    else:
        out.update({"de_dimer": round(best[0], 3), "best_pose": best[1], "dimer_pos": np.round(best[2], 4).tolist(),
                    "dimer_steps": best[3], "dimer_fmax": round(best[4], 4)})
        if guard_bonds is not None:
            out.update({"bond_guard": "start_graph", "guard_bonds": [[i, j, round(d, 4)] for i, j, d in guard_bonds]})
    return out


def refine_reference(syms: List[str], res: Dict[str, Any], calc: Any) -> Dict[str, Any]:
    """Fix the monomer reference and finish an unconverged dimer (post-pass on a ``search_dimer`` result).

    Delta E_dimer = E(dimer) - 2 E(monomer) is only a binding energy when the monomer reference is at
    least as relaxed as the halves of the dimer. When the dimer relaxation lets a monomer reach a lower
    intramolecular minimum (or the dimer stops far from convergence), that relaxation gain is counted
    as binding. Here each half of the dimer is relaxed on its own and the lowest monomer energy found
    is used as the reference; dimers with fmax > 0.05 eV/A get another 300 steps first. Also returns the
    deformation energy ``e_def_kcal`` (halves frozen as in the dimer vs the reference monomer).
    """
    out = dict(res)
    if res.get("dimer_pos") is None or res.get("e_mono_ev") is None:
        return out
    n = len(syms)
    syms2 = syms + syms
    p_d = np.asarray(res["dimer_pos"], dtype=float)
    e_m = float(res["e_mono_ev"])
    e_d = e_m * 2.0 + float(res["de_dimer"]) / EV_TO_KCAL
    if res.get("guard_bonds") is not None:
        mono_bonds = [(int(i), int(j), float(d)) for i, j, d in res["guard_bonds"]]
    else:
        mono_bonds = _bonds(syms, np.asarray(res["mono_pos"], dtype=float))
    if (res.get("dimer_fmax") or 0.0) > 0.05:
        r = relax(syms2, p_d, calc, steps=300, fmax=0.03)
        if r is not None and _valid(syms2, r[1], mono_bonds, n, (r[0] - 2.0 * e_m) * EV_TO_KCAL) and r[0] <= e_d:
            e_d, p_d = r[0], r[1]
            out["dimer_steps"] = int(res.get("dimer_steps") or 0) + r[2]
            out["dimer_fmax"] = round(r[3], 4)
            out["dimer_pos"] = np.round(p_d, 4).tolist()
    best_m, best_pos = e_m, np.asarray(res["mono_pos"], dtype=float)
    for half in (p_d[:n], p_d[n:]):
        r = relax(syms, half - half.mean(axis=0) + best_pos.mean(axis=0), calc, steps=300, fmax=0.02)
        if r is not None and r[3] < 0.1 and r[0] < best_m - 1e-4:
            best_m, best_pos = r[0], r[1]
    # deformation energy of the two halves (frozen dimer geometry vs the monomer reference); the other
    # models reuse it so their value is interaction energy at this geometry + this deformation
    from ase import Atoms

    e_halves = 0.0
    for half in (p_d[:n], p_d[n:]):
        at = Atoms(symbols=syms, positions=half)
        at.calc = calc
        e_halves += float(at.get_potential_energy())
    out["e_def_kcal"] = round((e_halves - 2.0 * best_m) * EV_TO_KCAL, 3)
    out["e_mono_ev_v2search"] = e_m
    out["mono_ref_lowered_kcal"] = round((e_m - best_m) * EV_TO_KCAL, 3)
    out["e_mono_ev"] = best_m
    out["mono_pos"] = np.round(best_pos, 4).tolist()
    out["de_dimer_unref"] = res["de_dimer"]
    out["de_dimer"] = round((e_d - 2.0 * best_m) * EV_TO_KCAL, 3)
    return out
