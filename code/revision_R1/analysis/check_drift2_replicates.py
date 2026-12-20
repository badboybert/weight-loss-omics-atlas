"""DRIFT2 (GSE240184): are the four repeated column names technical replicates of the same person, and is each
participant's baseline/3-month pair one person? Uses the 2,000 most variable of the first 150,000 probes
(dominated by SNP-affected probes); correlation of centred beta between arrays."""
import numpy as np, pandas as pd
from build_meth_panels import M, read_header, dedup, pairs_drift2

pr, f = pairs_drift2()
h = dedup(read_header(f))
X = pd.read_csv(f, sep="\t", header=0, names=h, index_col=0, nrows=150000).dropna()
X = X.loc[X.var(axis=1).nlargest(2000).index]
C = np.corrcoef((X.sub(X.mean(axis=1), axis=0)).to_numpy().T); C = pd.DataFrame(C, index=X.columns, columns=X.columns)
print("arrays", X.shape[1])
for c in [c for c in h if "#" in c]:
    twin = c.split("#")[0]
    other = C[c].drop([c, twin]).max()
    print(f"replicate {c}: r with twin {C.loc[c, twin]:.3f}; best other array {other:.3f}")
within = []
for _, r in pr.iterrows():
    a, b = r["pre"].split(";")[0], r["post"].split(";")[0]
    best = C[a].drop(r["pre"].split(";")).idxmax()
    within.append((r["participant"], C.loc[a, b], best in r["post"].split(";")))
w = pd.DataFrame(within, columns=["participant", "r_pre_post", "post_is_best_match"])
print("pairs", len(w), "pre's best match is its own post:", int(w.post_is_best_match.sum()))
print(w[~w.post_is_best_match].to_string()); print("min r_pre_post", w.r_pre_post.min().round(3))
