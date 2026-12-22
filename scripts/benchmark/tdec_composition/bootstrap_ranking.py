"""Source-bootstrap 95% CI of the unseen-source pairwise ranking accuracy."""
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eval_literature as M  # noqa: E402
from sklearn.model_selection import GroupKFold
d=M.load(); t,cols=M.table(d)
mc=[c for c in cols if c.startswith('m_')]; lc=[c for c in cols if c not in mc]
models={'금속 보정':lambda:M.MeanModel(True),'RF 리간드':lambda:M.OffsetModel(lc),'RF 금속+리간드':lambda:M.OffsetModel(cols)}
def pairs(p):
    out={}
    for s,g in t.assign(p=p).groupby('src'):
        c=[]
        for a,b in itertools.combinations(range(len(g)),2):
            dy=g.y.iloc[a]-g.y.iloc[b]
            if abs(dy)<5: continue
            dp=g.p.iloc[a]-g.p.iloc[b]; c.append(0.5 if abs(dp)<1e-9 else float(dp*dy>0))
        if c: out[s]=c
    return out
rng=np.random.default_rng(0)
for n,mk in models.items():
    p=np.zeros(len(t))
    for tr,te in GroupKFold(n_splits=5).split(t,groups=t.src):
        p[te]=mk().fit(t.iloc[tr],t.y.values[tr],t.src.values[tr]).predict(t.iloc[te],None)
    pr=pairs(p); S=list(pr); acc=[np.mean(sum((pr[s] for s in rng.choice(S,len(S))),[])) for _ in range(2000)]
    allv=sum(pr.values(),[])
    print(f"{n}: pair acc {np.mean(allv):.2f}  95% CI {np.percentile(acc,2.5):.2f}-{np.percentile(acc,97.5):.2f}  sources {len(S)} pairs {len(allv)}")
