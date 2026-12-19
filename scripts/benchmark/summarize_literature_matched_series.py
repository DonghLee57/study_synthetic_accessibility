"""Summary statistics of database/external/literature_matched_series_eval.json from its stored per-record values.

The per-record filter and physics values (lig_min, gate_reasons, filter_pass, bde_min_kcal_mol,
delta_e_dimer_kcal_mol) were computed on 2026-12-18 by scratch scripts; this script only recomputes
the summary from them, so a relabel of the outcomes does not need the GPU run again.

    python scripts/benchmark/summarize_literature_matched_series.py            # print, outcome_verified
    python scripts/benchmark/summarize_literature_matched_series.py --write    # also store it as metadata.summary
    python scripts/benchmark/summarize_literature_matched_series.py --check-first-pass

work = 0, fail = 1; cond and insufficient are left out of the pair counts. Pair concordance: over every
(fail, work) pair in the same series, the fraction where the descriptor points the right way (fail has
the higher pro-ligand score, lower BDE_min, more negative Delta E_dimer); ties count 0.5. The TGA residue
correlation uses every record with a residue, whatever its outcome. Flags: BDE_min < 25 and
Delta E_dimer < -25 kcal/mol (single model, the project thresholds).

--check-first-pass recomputes with the first-pass fields (outcome, tga_residue_pct) and compares the
result with metadata.summary_first_pass (exit 1 on a difference): the reproduction check of this script.
"""
import argparse
import json
import math
import os
import sys
from itertools import product

from scipy.stats import spearmanr

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PATH = os.path.join(ROOT, "database", "external", "literature_matched_series_eval.json")
LIG_MAX = 4.0  # Track 1: pro-ligand min(BR-SAScore, SAScore) <= 4 (filter_pass also needs the coord gate)
BDE_FLAG, DIMER_FLAG = 25.0, -25.0
OUTCOMES = ("work", "fail", "cond", "insufficient")


def rows_from(records, first_pass):
    rows = []
    for r in records:
        if first_pass:
            outcome, residue = r["outcome"], r["tga_residue_pct"]
        else:
            outcome = r["outcome_verified"]
            residue = r["tga_residue_pct_verified"] if "tga_residue_pct_verified" in r else r["tga_residue_pct"]
        rows.append({"series": r["series"], "name": r["name"], "outcome": outcome, "residue": residue,
                     "lig_min": r["lig_min"], "bde": r["bde_min_kcal_mol"], "dimer": r["delta_e_dimer_kcal_mol"],
                     "track1_pass": r["lig_min"] <= LIG_MAX, "gate_reasons": r["gate_reasons"]})
    return rows


def flags(r):
    f = []
    if r["bde"] is not None and r["bde"] < BDE_FLAG:
        f.append("lowBDE")
    if r["dimer"] is not None and r["dimer"] < DIMER_FLAG:
        f.append("dimer")
    return f


def concord(rows, key, sign):
    """sign=+1: lower value should mean fail."""
    tot = good = 0.0
    per = {}
    for s in sorted({r["series"] for r in rows}):
        F = [r for r in rows if r["series"] == s and r["outcome"] == "fail" and r[key] is not None]
        W = [r for r in rows if r["series"] == s and r["outcome"] == "work" and r[key] is not None]
        g = n = 0.0
        for f, w in product(F, W):
            n += 1
            d = (w[key] - f[key]) * sign
            g += 1.0 if d > 1e-9 else (0.5 if abs(d) <= 1e-9 else 0.0)
        if n:
            per[s] = [round(g / n, 2), int(n)]
        tot += n
        good += g
    return [[round(good / tot, 3) if tot else None, int(tot)], per]


def rho_or_none(x, nd):
    """Spearman rho is undefined (NaN) when one side is constant; stored as null."""
    return None if math.isnan(x) else round(float(x), nd)


def summarize(rows):
    out = {"n": len(rows), "by_outcome": {}}
    for o in OUTCOMES:
        R = [r for r in rows if r["outcome"] == o]
        if not R:
            continue
        out["by_outcome"][o] = {
            "n": len(R),
            "track1_pass": sum(r["track1_pass"] for r in R),
            "gate_reject": sum(bool(r["gate_reasons"]) for r in R),
            "lowBDE_flag": sum("lowBDE" in flags(r) for r in R),
            "dimer_flag": sum("dimer" in flags(r) for r in R),
            "any_phys_flag": sum(bool(flags(r)) for r in R),
            "gate_or_phys_flag": sum(bool(r["gate_reasons"] or flags(r)) for r in R),
            "fallback_or_error": sum(r["bde"] is None or r["dimer"] is None for r in R),
        }
    for key, sign in (("lig_min", -1), ("bde", 1), ("dimer", 1)):
        out[f"pair_concordance_{key}"] = concord(rows, key, sign)
    for key in ("lig_min", "bde", "dimer"):
        R = [r for r in rows if r["residue"] is not None and r[key] is not None]
        rho, pv = spearmanr([r["residue"] for r in R], [r[key] for r in R])
        res = {"n": len(R), "rho": rho_or_none(rho, 3), "p": rho_or_none(pv, 3), "per_series": {}}
        for s in sorted({r["series"] for r in R}):
            S = [r for r in R if r["series"] == s]
            if len(S) >= 4:
                rr, _ = spearmanr([r["residue"] for r in S], [r[key] for r in S])
                res["per_series"][s] = {"n": len(S), "rho": rho_or_none(rr, 2)}
        out[f"spearman_residue_vs_{key}"] = res
    return out


def nan_to_none(x):
    """The first-pass file stored undefined rho as NaN, which is not valid JSON."""
    if isinstance(x, float) and math.isnan(x):
        return None
    if isinstance(x, dict):
        return {k: nan_to_none(v) for k, v in x.items()}
    if isinstance(x, list):
        return [nan_to_none(v) for v in x]
    return x


def same(a, b):
    """Equality that reads a stored NaN (first-pass file) as null."""
    if isinstance(a, float) and math.isnan(a):
        a = None
    if isinstance(b, float) and math.isnan(b):
        b = None
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    return a == b


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--write", action="store_true", help="store the outcome_verified summary as metadata.summary")
    ap.add_argument("--check-first-pass", action="store_true",
                    help="recompute with the first-pass outcome/residue and compare with metadata.summary_first_pass")
    a = ap.parse_args()
    with open(PATH, encoding="utf-8") as f:
        data = json.load(f)
    md = data["metadata"]
    if a.check_first_pass:
        ref = md.get("summary_first_pass", md["summary"])
        got = summarize(rows_from(data["records"], first_pass=True))
        for o in got["by_outcome"].values():  # field added after the first pass
            o.pop("gate_or_phys_flag")
        ok = same(got, ref)
        print("first-pass summary reproduced:", ok)
        return 0 if ok else 1
    rows = rows_from(data["records"], first_pass=False)
    summ = summarize(rows)
    print(json.dumps(summ, indent=1))
    print()
    for r in rows:
        if r["outcome"] == "fail" or (r["outcome"] == "work" and (r["gate_reasons"] or flags(r))):
            print(f"{r['series']} {r['outcome']:4s} res={str(r['residue']):>5s} BDE={str(r['bde']):>7s} "
                  f"dEdim={str(r['dimer']):>7s} flags={','.join(flags(r)) or '-':12s} "
                  f"gate={','.join(r['gate_reasons']) or '-'} {r['name']}")
    if a.write:
        if "summary_first_pass" not in md:
            md["summary_first_pass"] = nan_to_none(md["summary"])
        md["summary"] = summ
        with open(PATH, "w", encoding="utf-8") as f:
            f.write(json.dumps(data, ensure_ascii=False, indent=1) + "\n")
        print("wrote metadata.summary in", os.path.relpath(PATH, ROOT))
    return 0


if __name__ == "__main__":
    sys.exit(main())
