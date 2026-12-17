#### This code has been developed by Jon Sanchez-Valle at BSC ####
"""Can the network of one age stratum predict the network of another? Network data only.

For each population, the directed network of every age stratum is a matrix of log shrunk relative risks
(0 where the pair is not significant). The network of a source stratum s is used as the score to rank all
ordered pairs of diseases, and the pairs significant in a target stratum t are the positives. The
candidates are the ordered pairs of diseases that have at least one significant link in both s and t.

Scores compared:
  layer     log RR of the source stratum
  pooled    mean log RR over all strata except the target (a pooled network that has not seen the target)
  degree    out-degree of a in s times in-degree of b in s (preferential attachment)
  layer_tb  as layer, but pairs that tie (mostly the many pairs without a significant link in s) are
            ordered by the degree score; this is the fair comparison with degree, because log RR of one
            layer is zero for most pairs and its AUC is penalised by the ties
Metrics: area under the ROC curve (ties get the average rank), average precision, and the Spearman
correlation of log RR between source and target among pairs significant in both.

Outputs (in --out):
  layer_prediction.csv      one row per population, target, source, score
  layer_prediction_gap.csv  mean over targets by age gap (source minus target, in strata)
  layer_prediction.png      one-step-ahead AUC by target stratum and AUC by gap

Usage: python 11_prediction/03_layer_to_layer_prediction.py --edges multilayer_modules/edges_0_5.csv.gz --out prediction_layers
"""

import argparse
import os

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr
from sklearn.metrics import average_precision_score

AGE_LEVELS = ["0-10", "10-20", "20-30", "30-40", "40-50", "50-60", "60-70", "70-80", "80-90", "90+"]
AGE_LAB = ["0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70-79", "80-89", "90+"]
POP_EN = {"total": "Combined", "mujeres": "Women", "hombres": "Men"}

ap = argparse.ArgumentParser()
ap.add_argument("--edges", default="multilayer_modules/edges_0_5.csv.gz")
ap.add_argument("--out", default="prediction_layers")
ap.add_argument("--pops", nargs="+", default=["total", "mujeres", "hombres"])
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)


def auc(score, y):
    r = rankdata(score)
    n1 = int(y.sum())
    n0 = len(y) - n1
    return (r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


edges = pd.read_csv(a.edges)
edges = edges[edges.age_band.isin(AGE_LEVELS)]
rows = []
for pop in a.pops:
    e = edges[edges.population == pop]
    if len(e) == 0:
        continue
    codes = np.array(sorted(set(e.disease_a) | set(e.disease_b)))
    idx = {c: i for i, c in enumerate(codes)}
    n = len(codes)
    W = np.zeros((len(AGE_LEVELS), n, n), dtype=np.float32)
    for k, band in enumerate(AGE_LEVELS):
        g = e[e.age_band == band]
        w = np.log(g.RR_shrunk.values)
        keep = w > 0
        W[k, g.disease_a.map(idx).values[keep], g.disease_b.map(idx).values[keep]] = w[keep]
    present = W > 0
    active = present.any(axis=2) | present.any(axis=1)
    eye = ~np.eye(n, dtype=bool)

    for t in range(len(AGE_LEVELS)):
        others = [k for k in range(len(AGE_LEVELS)) if k != t]
        pooled = W[others].mean(axis=0)
        for s in others:
            nodes = active[s] & active[t]
            if nodes.sum() < 10:
                continue
            cand = np.outer(nodes, nodes) & eye
            y = present[t][cand]
            if y.sum() < 20:
                continue
            out_deg = present[s].sum(axis=1).astype(np.float64)
            in_deg = present[s].sum(axis=0).astype(np.float64)
            deg_sc = (np.outer(out_deg, in_deg))[cand]
            tb = rankdata(deg_sc) / (len(deg_sc) + 1.0)
            scores = {"layer": W[s][cand], "degree": deg_sc,
                      "layer_tb": W[s][cand].astype(np.float64) + 1e-9 * tb}
            if s == t - 1:
                scores["pooled"] = pooled[cand]
            both = present[s] & present[t] & eye
            rho = spearmanr(W[s][both], W[t][both])[0] if both.sum() > 10 else np.nan
            for name, sc in scores.items():
                rows.append(dict(population=POP_EN[pop], target=AGE_LAB[t], source=AGE_LAB[s], gap=s - t,
                                 score=name, auc=auc(sc, y), ap=average_precision_score(y, sc),
                                 n_pos=int(y.sum()), n_cand=int(len(y)), prevalence=float(y.mean()),
                                 rho_logrr=rho if name == "layer" else np.nan))
        print(pop, AGE_LAB[t], "done", flush=True)

res = pd.DataFrame(rows)
res.to_csv(os.path.join(a.out, "layer_prediction.csv"), index=False)

gap = (res[res.score == "layer"].groupby(["population", "gap"])
       .agg(auc=("auc", "mean"), ap=("ap", "mean"), rho_logrr=("rho_logrr", "mean"), n_targets=("target", "nunique"))
       .reset_index())
gtb = (res[res.score == "layer_tb"].groupby(["population", "gap"])
       .agg(auc_tb=("auc", "mean"), ap_tb=("ap", "mean")).reset_index())
gdg = (res[res.score == "degree"].groupby(["population", "gap"])
       .agg(auc_degree=("auc", "mean"), ap_degree=("ap", "mean")).reset_index())
gap = gap.merge(gtb, on=["population", "gap"]).merge(gdg, on=["population", "gap"])
gap.to_csv(os.path.join(a.out, "layer_prediction_gap.csv"), index=False)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for pop, g in res[(res.gap == -1)].groupby("population"):
    for name, ls in (("layer", "-"), ("layer_tb", "-."), ("pooled", "--"), ("degree", ":")):
        h = g[g.score == name].set_index("target").reindex(AGE_LAB)
        ax[0].plot(range(len(AGE_LAB)), h.auc.values, ls, marker="o", ms=3, label=f"{pop}, {name}")
ax[0].set_xticks(range(len(AGE_LAB)))
ax[0].set_xticklabels(AGE_LAB, rotation=45)
ax[0].set_xlabel("Target stratum (source: previous stratum)")
ax[0].set_ylabel("AUC")
ax[0].legend(fontsize=6)
for pop, g in gap.groupby("population"):
    l, = ax[1].plot(g.gap, g.auc, marker="o", ms=3, label=f"{pop}, layer")
    ax[1].plot(g.gap, g.auc_tb, "-.", marker="o", ms=3, color=l.get_color(), label=f"{pop}, layer + degree tie-break")
    ax[1].plot(g.gap, g.auc_degree, ":", color=l.get_color(), label=f"{pop}, degree")
ax[1].set_xlabel("Age gap between source and target (strata)")
ax[1].set_ylabel("Mean AUC")
ax[1].legend(fontsize=5)
fig.tight_layout()
fig.savefig(os.path.join(a.out, "layer_prediction.png"), dpi=200)
print("written:", a.out)
