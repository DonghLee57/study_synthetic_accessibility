"""Merge literature batches, validate, and evaluate composition-only models with per-source offsets.

Label: DSC-type decomposition onset (onset / extrapolated_onset); other value kinds are kept but not modelled.
Model: y = f(metal, ligands) + b_source. f is a random forest; b_source is a shrunken mean residual per source,
fitted by alternating updates. Metrics that do not depend on the offset: within-source pairwise ranking accuracy
and within-source Spearman, plus MAE on held-out compounds of known sources.
"""
import warnings
warnings.filterwarnings('ignore')
import itertools
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import GroupKFold

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import features as B  # noqa: E402

DATA = os.path.dirname(B.OUT)
HERE = B.OUT
from rdkit import Chem, RDLogger  # noqa: E402

RDLogger.DisableLog("rdApp.*")
DSC_KINDS = {"onset", "extrapolated_onset", "peak", "tga_decomp", "nmr_onset"}
ONLY_VERBATIM = os.environ.get("ONLY_VERBATIM") == "1"


def load():
    d = pd.read_csv(os.path.join(DATA, "records.csv"), dtype=str, keep_default_na=False)
    d["batch"] = d["family"]
    d["value_c"] = pd.to_numeric(d.value_c.str.replace(r"[^\d.\-]", "", regex=True), errors="coerce")
    d["metal"] = d.metal.str.strip()
    d["csmi"] = d.smiles.map(lambda s: B.canon(s) if s else None)
    d["smiles_ok"] = d.csmi.notna()
    d["metal_in_smiles"] = [bool(c) and m != "" and m in str(c) for c, m in zip(d.csmi, d.metal)]
    d["src"] = d.source_id.str.strip().str.upper().str.replace(" ", "")
    return d


def report(d):
    print("rows", len(d), "by batch", d.batch.value_counts().to_dict())
    print("value_kind", d.value_kind.value_counts().to_dict())
    print("read", d.read.value_counts().to_dict())
    print("smiles ok", int(d.smiles_ok.sum()), "metal in smiles", int(d.metal_in_smiles.sum()))
    print("sources", d.src.nunique(), "rows with value", int(d.value_c.notna().sum()))
    bad = d[d.value_c.notna() & ((d.value_c < 0) | (d.value_c > 700))]
    print("out-of-range values", len(bad))


def table(d):
    t = d[d.value_kind.isin(DSC_KINDS) & d.value_c.notna() & d.metal_in_smiles].copy()
    if ONLY_VERBATIM:
        t = t[t.read == "verbatim"]
    # one offset per (source, value kind): values of different kinds are never compared directly
    t["src"] = t.src + "|" + t.value_kind
    n0 = len(t)
    t = t.groupby(["src", "csmi", "metal"], as_index=False).agg(y=("value_c", "median"), compound=("compound", "first"),
                                                              read=("read", "first"), role=("role", "first"))
    feats = {}
    for s, m in t[["csmi", "metal"]].drop_duplicates().itertuples(index=False):
        f = B.featurize(s, m)
        if f is not None:
            feats[(s, m)] = f
    lost = t[[(s, m) not in feats for s, m in zip(t.csmi, t.metal)]]
    if len(lost):
        print("featurize failed:", len(lost), list(lost.compound)[:8])
    t = t[[(s, m) in feats for s, m in zip(t.csmi, t.metal)]].reset_index(drop=True)
    F = pd.DataFrame([feats[(s, m)] for s, m in zip(t.csmi, t.metal)])
    t = pd.concat([t, F], axis=1)
    t["key"] = t.csmi + "|" + t.metal
    fam = [c for c in F if c.startswith("fam_")]
    t["dom_fam"] = t[fam].idxmax(axis=1).str[4:]
    return t, [c for c in F.columns]


def anchors(t):
    """Compounds measured in 2+ sources: spread across sources (motivates the offset)."""
    out = []
    for k, g in t.groupby("key"):
        if g.src.nunique() >= 2:
            out.append({"compound": g.compound.iloc[0], "n_src": int(g.src.nunique()),
                        "values": dict(zip(g.src, g.y.round(0))), "spread": float(g.y.max() - g.y.min())})
    return sorted(out, key=lambda r: -r["n_src"])


class OffsetModel:
    def __init__(self, cols, kind="rf", shrink=2.0, iters=5):
        self.cols, self.kind, self.k, self.iters = cols, kind, shrink, iters

    def _f(self):
        if self.kind == "rf":
            return RandomForestRegressor(n_estimators=500, min_samples_leaf=2, max_features=0.4, random_state=0, n_jobs=-1)
        return RidgeCV(alphas=np.logspace(-2, 3, 20))

    def fit(self, X, y, src):
        X = X[self.cols].fillna(-1).values
        self.b = {}
        for _ in range(self.iters):
            off = np.array([self.b.get(s, 0.0) for s in src])
            self.m = self._f().fit(X, y - off)
            r = y - self.m.predict(X)
            self.b = {s: float(r[src == s].sum() / ((src == s).sum() + self.k)) for s in np.unique(src)}
        return self

    def predict(self, X, src=None):
        p = self.m.predict(X[self.cols].fillna(-1).values)
        if src is not None:
            p = p + np.array([self.b.get(s, 0.0) for s in src])
        return p


class MeanModel:
    """Baseline: per-source mean (known source) or global mean, optionally + metal mean residual."""

    def __init__(self, use_metal):
        self.use_metal = use_metal

    def fit(self, X, y, src):
        self.mu = float(np.mean(y))
        self.b = pd.Series(y).groupby(src).mean().to_dict()
        r = y - np.array([self.b[s] for s in src])
        self.mm = pd.Series(r).groupby(X.metal.values).mean().to_dict() if self.use_metal else {}
        return self

    def predict(self, X, src=None):
        base = np.array([self.b.get(s, self.mu) for s in src]) if src is not None else np.full(len(X), self.mu)
        return base + np.array([self.mm.get(m, 0.0) for m in X.metal])


def within_source_metrics(t, p):
    pairs = conc = 0
    rhos = []
    for s, g in t.assign(p=p).groupby("src"):
        if len(g) < 3:
            continue
        r = spearmanr(g.y, g.p)[0]
        if r == r:
            rhos.append((r, len(g)))
        for (a, b) in itertools.combinations(range(len(g)), 2):
            dy = g.y.iloc[a] - g.y.iloc[b]
            if abs(dy) < 5:
                continue
            pairs += 1
            dp = g.p.iloc[a] - g.p.iloc[b]
            conc += 0.5 if abs(dp) < 1e-9 else float(dp * dy > 0)
    w = sum(n for _, n in rhos)
    return {"pair_acc": conc / pairs if pairs else None, "pairs": pairs,
            "rho_w": sum(r * n for r, n in rhos) / w if w else None, "n_src_eval": len(rhos)}


def evaluate(t, cols):
    metal_cols = [c for c in cols if c.startswith("m_")]
    lig_cols = [c for c in cols if c not in metal_cols]
    models = {
        "출처 평균": lambda: MeanModel(False),
        "출처 평균 + 금속 보정": lambda: MeanModel(True),
        "RF 금속 특징 + 출처 오프셋": lambda: OffsetModel(metal_cols),
        "RF 리간드 특징 + 출처 오프셋": lambda: OffsetModel(lig_cols),
        "RF 금속+리간드 + 출처 오프셋": lambda: OffsetModel(cols),
        "Ridge 금속+리간드 + 출처 오프셋": lambda: OffsetModel(cols, "ridge"),
    }
    res = {}
    # (a) held-out compounds within known sources: group by compound key
    g = GroupKFold(n_splits=min(5, t.key.nunique()))
    for name, mk in models.items():
        p = np.zeros(len(t))
        for tr, te in g.split(t, groups=t.key):
            m = mk().fit(t.iloc[tr], t.y.values[tr], t.src.values[tr])
            p[te] = m.predict(t.iloc[te], t.src.values[te])
        res[name] = {"mae": float(np.mean(np.abs(t.y - p))), **within_source_metrics(t, p)}
    # (b) unseen source: ranking inside each held-out source (offset-free)
    g2 = GroupKFold(n_splits=min(5, t.src.nunique()))
    for name, mk in models.items():
        p = np.zeros(len(t))
        for tr, te in g2.split(t, groups=t.src):
            m = mk().fit(t.iloc[tr], t.y.values[tr], t.src.values[tr])
            p[te] = m.predict(t.iloc[te], None)
        res[name].update({"unseen_src_" + k: v for k, v in within_source_metrics(t, p).items()})
    return res


if __name__ == "__main__":
    d = load()
    report(d)
    t, cols = table(d)
    print("modelled rows", len(t), "compounds", t.key.nunique(), "sources", t.src.nunique(), "metals", t.metal.nunique())
    an = anchors(t)
    print("anchors (2+ sources):", len(an))
    for a in an[:12]:
        print("  ", a)
    if len(t) >= 30:
        res = evaluate(t, cols)
        for k, v in res.items():
            fm = lambda x: "  -  " if x is None else f"{x:.2f}"  # noqa: E731
            print(f"{k:32s} MAE {v['mae']:.0f}  pair {fm(v['pair_acc'])}  rho {fm(v['rho_w'])} | unseen-src pair {fm(v['unseen_src_pair_acc'])} rho {fm(v['unseen_src_rho_w'])}  (pairs {v['pairs']})")
        json.dump({"res": res, "anchors": an}, open(os.path.join(HERE, "literature_eval.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    t.drop(columns=[c for c in cols]).to_csv(os.path.join(HERE, "literature_table.csv"), index=False)
