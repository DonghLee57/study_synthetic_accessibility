"""Composition-only T_dec models on the Zenodo set (Kwak & Kang 2026): baselines, RF/XGB, ablations, random / leave-metal-out / leave-family-out CV,
external test on the curated set. Writes derived/zenodo_eval.json.
Run features.py first."""
import json
import os
import warnings

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import GroupKFold, RepeatedKFold
from xgboost import XGBRegressor

warnings.filterwarnings("ignore")
import features  # noqa: E402

HERE = features.OUT
if not os.path.exists(os.path.join(HERE, "zenodo_feats.csv")):
    raise SystemExit("run features.py first")
R = pd.read_csv(os.path.join(HERE, "zenodo_records.csv"))
F = pd.read_csv(os.path.join(HERE, "zenodo_feats.csv"))
FAM = [c for c in F if c.startswith("fam_")]
METAL_F = [c for c in F if c.startswith("m_")]
LIG_F = [c for c in F if c not in METAL_F + ["csmi", "metal"]]
ALL_F = METAL_F + LIG_F
F["dom_fam"] = F[FAM].idxmax(axis=1).str[4:]
F["key"] = F.csmi + "|" + F.metal
R["key"] = R.csmi.astype(str) + "|" + R.metal.astype(str)


def table(target, srcs):
    r = R[R.featurized & R[target].notna() & R.src.isin(srcs) & (R[target] > 0)]
    g = r.groupby("key")[target].agg(["median", "count", "std", "min", "max"]).reset_index()
    return g.merge(F, on="key")


def noise_floor(target, srcs):
    """MAE of predicting one record from another record of the same structure (label noise)."""
    r = R[R.featurized & R[target].notna() & R.src.isin(srcs)]
    d = []
    for _, g in r.groupby("key"):
        v = g[target].values
        if len(v) >= 2:
            d += [abs(a - b) for i, a in enumerate(v) for b in v[i + 1:]]
    return {"pairs": len(d), "mae": float(np.mean(d)) if d else None, "median": float(np.median(d)) if d else None}


def metrics(y, p):
    return {"mae": float(np.mean(np.abs(y - p))), "rmse": float(np.sqrt(np.mean((y - p) ** 2))),
            "r2": float(1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)), "rho": float(spearmanr(y, p)[0])}


class GroupMean:
    def __init__(self, col):
        self.col = col

    def fit(self, X, y):
        self.g = pd.Series(y).groupby(X[self.col].values).mean().to_dict()
        self.mu = float(np.median(y))
        return self

    def predict(self, X):
        return np.array([self.g.get(v, self.mu) for v in X[self.col]])


class Additive:
    """Ridge on one-hot metal + ligand family counts (metal effect + ligand effects)."""

    def fit(self, X, y):
        self.cols = sorted(set(X.metal))
        self.m = RidgeCV(alphas=np.logspace(-2, 3, 20)).fit(self._x(X), y)
        return self

    def _x(self, X):
        oh = np.array([[int(m == c) for c in self.cols] for m in X.metal])
        fam = X[FAM].values / np.maximum(X[FAM].values.sum(1, keepdims=True), 1)
        return np.hstack([oh, fam])

    def predict(self, X):
        return self.m.predict(self._x(X))


class Feat:
    def __init__(self, cols, kind="rf"):
        self.cols, self.kind = cols, kind

    def fit(self, X, y):
        if self.kind == "rf":
            self.m = RandomForestRegressor(n_estimators=400, min_samples_leaf=2, max_features=0.4, random_state=0, n_jobs=-1)
        else:
            self.m = XGBRegressor(n_estimators=400, max_depth=4, learning_rate=0.04, subsample=0.8, colsample_bytree=0.6,
                                  min_child_weight=2, random_state=0, n_jobs=4)
        self.m.fit(X[self.cols].fillna(-1).values, y)
        return self

    def predict(self, X):
        return self.m.predict(X[self.cols].fillna(-1).values)


MODELS = {
    "B0 전체 중앙값": lambda: GroupMean("__none__"),
    "B1 금속 평균": lambda: GroupMean("metal"),
    "B2 주 리간드 계열 평균": lambda: GroupMean("dom_fam"),
    "B3 금속+리간드 가산 (Ridge)": lambda: Additive(),
    "RF 금속 특징만": lambda: Feat(METAL_F),
    "RF 리간드 특징만": lambda: Feat(LIG_F),
    "RF 금속+리간드": lambda: Feat(ALL_F),
    "XGB 금속+리간드": lambda: Feat(ALL_F, "xgb"),
}


def cv(df, scheme, target_col="median"):
    df = df.reset_index(drop=True).copy()
    df["__none__"] = 0
    y = df[target_col].values
    if scheme == "random":
        splits = list(RepeatedKFold(n_splits=5, n_repeats=3, random_state=0).split(df))
    else:
        grp = df.metal if scheme == "metal" else df.dom_fam
        k = min(10, grp.nunique())
        splits = list(GroupKFold(n_splits=k).split(df, groups=grp))
    out = {}
    for name, mk in MODELS.items():
        preds = np.zeros((len(df),)); cnt = np.zeros(len(df))
        for tr, te in splits:
            m = mk().fit(df.iloc[tr], y[tr])
            preds[te] += m.predict(df.iloc[te]); cnt[te] += 1
        p = preds / np.maximum(cnt, 1)
        out[name] = metrics(y, p)
        if name == "RF 금속+리간드" and scheme == "random":
            df["oof"] = p
    return out, df


def external(train, test):
    train = train[~train.key.isin(set(test.key))].copy(); train["__none__"] = 0; test = test.copy(); test["__none__"] = 0
    res = {}
    for name, mk in MODELS.items():
        p = mk().fit(train, train["median"].values).predict(test)
        res[name] = metrics(test["median"].values, p)
        if name == "RF 금속+리간드":
            res["_pred"] = [{"key": k, "metal": m, "y": float(a), "p": float(b)}
                            for k, m, a, b in zip(test.key, test.metal, test["median"], p)]
    return res


if __name__ == "__main__":
    out = {"noise_tdec_Z": noise_floor("t_dec", ["Z"]), "noise_tdec_all": noise_floor("t_dec", ["Z", "C", "M"])}
    Z = table("t_dec", ["Z"])
    subsets = {"Z 전체": Z, "Z 비-Si": Z[Z.metal != "Si"], "Z 전이금속·란타넘족": Z[(Z.m_is_tm == 1) | (Z.m_is_ln == 1)]}
    for sname, df in subsets.items():
        out[sname] = {"n": len(df), "n_metal": int(df.metal.nunique()), "y_sd": float(df["median"].std()),
                      "y_mad": float(np.mean(np.abs(df["median"] - df["median"].median())))}
        for scheme in ("random", "metal", "family"):
            out[sname][scheme], dd = cv(df, scheme)
            if scheme == "random" and sname == "Z 비-Si":
                dd[["key", "metal", "dom_fam", "median", "oof"]].to_csv(os.path.join(HERE, "zenodo_oof_nonSi.csv"), index=False)
    # Labels filtered for plausibility: 80-550 C, literature rows only, onset not > decomp + 100, no outlier/conflict
    # flag; curated values merged in. Shows whether the failure above is label noise.
    R_all = R
    bad = (R.src == "Z") & ((R.t_dec < 80) | (R.t_dec > 550) | (R.src_type != "literature")
                            | (R.t_on.notna() & (R.t_on > R.t_dec + 100)) | R.flag.astype(bool))
    R = R[~bad].copy()
    out["noise_tdec_filtered"] = noise_floor("t_dec", ["Z", "C", "M"])
    ZC = table("t_dec", ["Z", "C"])
    for sname, df in {"정제 Z+C 전체": ZC, "정제 Z+C 비-Si": ZC[ZC.metal != "Si"]}.items():
        out[sname] = {"n": len(df), "n_metal": int(df.metal.nunique()), "y_sd": float(df["median"].std()),
                      "y_mad": float(np.mean(np.abs(df["median"] - df["median"].median())))}
        for scheme in ("random", "metal", "family"):
            out[sname][scheme], _ = cv(df, scheme)
    R = R_all
    On = table("t_on", ["Z"])
    out["onset Z 비-Si"] = {"n": int((On.metal != "Si").sum())}
    out["onset Z 비-Si"]["random"], _ = cv(On[On.metal != "Si"], "random")
    C = table("t_dec", ["C"]); M = table("t_dec", ["M"])
    out["external curated (Z로 학습)"] = {"n": len(C), **external(Z, C)}
    out["external master (Z로 학습)"] = {"n": len(M), **external(Z, M)}
    # feature importance on Z non-Si
    df = Z[Z.metal != "Si"]
    rf = Feat(ALL_F).fit(df, df["median"].values)
    imp = sorted(zip(ALL_F, rf.m.feature_importances_), key=lambda t: -t[1])[:15]
    out["importance nonSi"] = [(k, round(float(v), 3)) for k, v in imp]
    json.dump(out, open(os.path.join(HERE, "zenodo_eval.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    for k, v in out.items():
        if isinstance(v, dict) and "random" in v:
            print(f"\n== {k} n={v.get('n')} metals={v.get('n_metal')} sd={v.get('y_sd', 0):.0f} MAD={v.get('y_mad', 0):.0f}")
            for sch in ("random", "metal", "family"):
                if sch in v:
                    print(" ", sch, " | ".join(f"{n.split()[0]}{'' if n.split()[0][0]=='B' else '-'+n.split()[1][:3]} {m['mae']:.0f}/{m['rho']:.2f}" for n, m in v[sch].items()))
        elif isinstance(v, dict) and "n" in v:
            print(f"\n== {k} n={v['n']}"); print("  " + " | ".join(f"{n.split()[0]} {m['mae']:.0f}/{m['rho']:.2f}" for n, m in v.items() if isinstance(m, dict)))
        else:
            print("\n==", k, v)
