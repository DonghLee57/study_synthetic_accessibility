"""Group 4 (Ti/Zr/Hf) amide precursors: do pathway-aware features rank decomposition temperatures within a source?

Rows: literature table rows whose metal is Ti/Zr/Hf and that carry at least one M-N(amido) bond, DSC-type value
kinds. Learning target: for every pair of compounds measured in the same source (patent / paper, same value kind),
which one decomposes at the higher temperature. Pairwise logistic regression on feature differences, so source
offsets cancel. Validation: leave-one-source-out (pairs of the held-out source are never trained on) and, inside
the largest source, leave-one-compound-out.

Pathway-aware features (topology only, no MLIP): the amide beta-H that feed beta-H transfer / metallaziridine
formation, split by carbon type and by whether the N sits in a chelate ring; gamma-H that allow ethyl beta-H
elimination; Cp rings; pendant neutral donors that can bind the metal intramolecularly; dative / chelating donors;
other anionic ligands; metal size and electronegativity.
"""
import itertools
import os
import sys

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eval_literature as M  # noqa: E402

G4 = {"Ti": (0.605, 1.54), "Zr": (0.72, 1.33), "Hf": (0.71, 1.30)}  # Shannon r(M4+, CN6) / A, Pauling chi


def pathway_features(smi: str, metal: str) -> dict:
    mol = Chem.MolFromSmiles(smi)
    ri = mol.GetRingInfo()
    m = [a for a in mol.GetAtoms() if a.GetSymbol() == metal][0]
    bound = {n.GetIdx() for n in m.GetNeighbors()}
    f = dict.fromkeys(["amido", "amido_ring", "bH_CH3", "bH_CH2", "bH_CH", "bH_ring", "gH", "cp", "pendant_donor",
                       "dative_N", "alkoxide", "azolate", "amidinate", "other_anion"], 0)
    for i in bound:
        a = mol.GetAtomWithIdx(i)
        s = a.GetSymbol()
        heavy_nb = [n for n in a.GetNeighbors() if n.GetIdx() != m.GetIdx()]
        in_ring = ri.NumAtomRings(i) > 0 and any(m.GetIdx() in r and i in r for r in ri.AtomRings())
        if s == "N" and any(b.GetBondTypeAsDouble() == 2 for n in heavy_nb for b in n.GetBonds()
                            if b.GetOtherAtom(n).GetSymbol() == "N"):
            f["amidinate"] += 1  # N of an amidinate / guanidinate (N-C=N)
        elif s == "N" and not a.GetIsAromatic() and len(heavy_nb) == 2:  # anionic amido M-NR2
            f["amido"] += 1
            f["amido_ring"] += int(in_ring)
            for c in heavy_nb:
                if c.GetSymbol() != "C":
                    continue
                h = c.GetTotalNumHs()
                if in_ring and any(c.GetIdx() in r and m.GetIdx() in r for r in ri.AtomRings()):
                    f["bH_ring"] += h
                else:
                    f["bH_CH3" if h == 3 else "bH_CH2" if h == 2 else "bH_CH"] += h
                f["gH"] += sum(n.GetTotalNumHs() for n in c.GetNeighbors()
                               if n.GetSymbol() == "C" and n.GetIdx() != a.GetIdx())
        elif s == "N" and not a.GetIsAromatic() and len(heavy_nb) == 3:  # neutral amine bound datively
            f["dative_N"] += 1
        elif s == "N" and a.GetIsAromatic():
            f["azolate"] += 1
        elif s == "O":
            f["alkoxide"] += 1
        elif s == "C" and any(len(r) == 5 and i in r and all(mol.GetAtomWithIdx(j).GetSymbol() == "C" for j in r)
                              for r in ri.AtomRings()):
            f["cp"] += 1
        else:
            f["other_anion"] += 1
    # pendant neutral donors (sp3 N or ether O, not bound) 3-6 bonds from the metal: can close an intramolecular bond
    dist = Chem.GetDistanceMatrix(mol)[m.GetIdx()]
    for a in mol.GetAtoms():
        if a.GetIdx() in bound or a.GetIdx() == m.GetIdx() or a.GetIsAromatic():
            continue
        if (a.GetSymbol() == "N" and a.GetDegree() == 3 and a.GetTotalNumHs() == 0) or \
           (a.GetSymbol() == "O" and a.GetDegree() == 2 and all(n.GetSymbol() == "C" for n in a.GetNeighbors())
            and not any(b.GetBondTypeAsDouble() == 2 for n in a.GetNeighbors() for b in n.GetBonds())):
            if 3 <= dist[a.GetIdx()] <= 6:
                f["pendant_donor"] += 1
    r, chi = G4[metal]
    f.update({"g4_r": r, "g4_chi": chi,
              "donors": len(bound) + 2 * f["cp"] + f["pendant_donor"],  # crude coordination count (eta5 Cp ~ 3)
              "bH_total": f["bH_CH3"] + f["bH_CH2"] + f["bH_CH"]})
    return f


def build():
    d = M.load()
    t, cols = M.table(d)
    t = t[t.metal.isin(G4)].reset_index(drop=True)
    P = pd.DataFrame([pathway_features(s, m) for s, m in zip(t.csmi, t.metal)])
    t = pd.concat([t, P], axis=1)
    t = t[t.amido > 0].reset_index(drop=True)
    return t, cols, list(P.columns)


def pairs(t, idx=None):
    out = []
    for s, g in t.groupby("src"):
        ii = list(g.index)
        for a, b in itertools.combinations(ii, 2):
            if abs(t.y[a] - t.y[b]) < 5:
                continue
            out.append((s, a, b, int(t.y[a] > t.y[b])))
    return out


def fit_predict(t, feats, train_pairs, test_pairs, C=0.5):
    X = t[feats].fillna(0).values.astype(float)
    sc = StandardScaler().fit(X)
    Z = sc.transform(X)
    Xtr = np.array([Z[a] - Z[b] for _, a, b, _ in train_pairs] + [Z[b] - Z[a] for _, a, b, _ in train_pairs])
    ytr = np.array([y for *_, y in train_pairs] + [1 - y for *_, y in train_pairs])
    if len(set(ytr)) < 2:
        return [0.5] * len(test_pairs)
    clf = LogisticRegression(C=C, fit_intercept=False, max_iter=2000).fit(Xtr, ytr)
    return [float(clf.predict_proba((Z[a] - Z[b])[None])[0, 1] > 0.5) if abs(clf.decision_function((Z[a] - Z[b])[None])[0]) > 1e-9 else 0.5
            for _, a, b, _ in test_pairs], clf


def evaluate(t, feats):
    P = pairs(t)
    srcs = sorted({s for s, *_ in P})
    res = {}
    hits = []
    for s in srcs:  # leave one source out
        tr = [p for p in P if p[0] != s]
        te = [p for p in P if p[0] == s]
        pr, _ = fit_predict(t, feats, tr, te)
        h = [1.0 if pr_ == y else (0.5 if pr_ == 0.5 else 0.0) for pr_, (*_, y) in zip(pr, te)]
        res[s] = (np.mean(h), len(h))
        hits += h
    # leave one compound out inside the largest source
    big = max(srcs, key=lambda s: sum(p[0] == s for p in P))
    loco = []
    for i in t.index[t.src == big]:
        tr = [p for p in P if i not in (p[1], p[2])]
        te = [p for p in P if p[0] == big and i in (p[1], p[2])]
        pr, _ = fit_predict(t, feats, tr, te)
        loco += [1.0 if pr_ == y else (0.5 if pr_ == 0.5 else 0.0) for pr_, (*_, y) in zip(pr, te)]
    return np.mean(hits), len(hits), res, np.mean(loco), len(loco), big


if __name__ == "__main__":
    t, generic, path = build()
    print(f"rows {len(t)}  sources {t.src.nunique()}  pairs {len(pairs(t))}")
    print(t.groupby("src").size().to_dict())
    sets = {
        "금속만 (반지름·전기음성도)": ["g4_r", "g4_chi"],
        "기존 조성 특징 (금속+리간드 계열)": generic,
        "경로 특징": [c for c in path],
        "경로 특징 - 펜던트·배위수 제외": [c for c in path if c not in ("pendant_donor", "donors")],
    }
    rng = np.random.default_rng(0)
    for name, feats in sets.items():
        acc, n, per, loco, nl, big = evaluate(t, feats)
        print(f"\n{name}: 출처 제외 쌍 정확도 {acc:.2f} (n={n}) | {big.split('|')[0]} 안 화합물 제외 {loco:.2f} (n={nl})")
        print("   ", {k.split('|')[0][:14]: (round(v[0], 2), v[1]) for k, v in per.items()})
    # coefficients of the pathway model on all pairs
    P = pairs(t)
    _, clf = fit_predict(t, path, P, P[:1])
    print("\n계수 (표준화, +면 분해 온도를 올림):")
    for f, c in sorted(zip(path, clf.coef_[0]), key=lambda x: -abs(x[1])):
        print(f"   {f:14s} {c:+.2f}")
    # permutation null for the pathway model (shuffle y within source)
    null = []
    for _ in range(200):
        tt = t.copy()
        tt["y"] = tt.groupby("src").y.transform(lambda v: rng.permutation(v.values))
        null.append(evaluate(tt, path)[0])
    acc = evaluate(t, path)[0]
    print(f"\n경로 특징 출처 제외 정확도 {acc:.2f}, 순열 귀무분포 평균 {np.mean(null):.2f}, p = {np.mean(np.array(null) >= acc):.3f}")
