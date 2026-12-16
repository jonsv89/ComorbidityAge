#### This code has been developed by Jon Sanchez-Valle at BSC ####
"""Module co-member stability by disease and ICD-10 chapter.

For every disease present in a stable module at two consecutive ages, co-member stability is
the Jaccard overlap between the diseases it shares a module with at each age (1 = same
company, 0 = completely different company).

Outputs (in <dir>/chapter_stability/):
  transitions_{pop}_r{rate}.csv        one row per disease x consecutive-age transition
  disease_stability_{pop}_r{rate}.csv
  chapter_stability.csv                by population x rate x ICD-10 chapter
  chapter_by_age.csv                   by population x rate x chapter x transition
Printed: chapter ranking (raw and adjusted for network degree), Kruskal-Wallis test across
chapters, and women versus men by chapter.

Usage:
  python 07_multilayer_modules/04_comember_stability.py --dir multilayer_modules/ml_out \
      --edges multilayer_modules/edges_0_5.csv.gz --rates 0 0.15
"""
import argparse, os
import numpy as np
import pandas as pd

try:
    from scipy.stats import kruskal, mannwhitneyu
except ImportError:
    kruskal = mannwhitneyu = None

AGE = ["0-10", "10-20", "20-30", "30-40", "40-50", "50-60", "60-70", "70-80", "80-90", "90+"]
CHAPTERS = [
    ("A00", "B99", "I Infectious"), ("C00", "D48", "II Neoplasms"), ("D50", "D89", "III Blood/immune"),
    ("E00", "E90", "IV Endocrine/metabolic"), ("F00", "F99", "V Mental/behavioural"),
    ("G00", "G99", "VI Nervous"), ("H00", "H59", "VII Eye"), ("H60", "H95", "VIII Ear"),
    ("I00", "I99", "IX Circulatory"), ("J00", "J99", "X Respiratory"), ("K00", "K93", "XI Digestive"),
    ("L00", "L99", "XII Skin"), ("M00", "M99", "XIII Musculoskeletal"), ("N00", "N99", "XIV Genitourinary"),
    ("O00", "O99", "XV Pregnancy"), ("P00", "P96", "XVI Perinatal"), ("Q00", "Q99", "XVII Congenital"),
    ("R00", "R99", "XVIII Symptoms"), ("S00", "T98", "XIX Injury/poisoning"),
    ("V01", "Y98", "XX External causes"), ("Z00", "Z99", "XXI Health services")]

def chapter(code):
    for lo, hi, lab in CHAPTERS:
        if lo <= code[:3] <= hi:
            return lab
    return "Other"

def transitions(m):
    mates = {}
    for (mod, ai), g in m.groupby(["module", "age_i"]):
        s = set(g.disease)
        for d in s:
            mates[(d, ai)] = s - {d}
    rows = []
    for (d, ai), s in mates.items():
        if (d, ai + 1) in mates:
            t = mates[(d, ai + 1)]
            u = s | t
            if u:
                rows.append((d, AGE[ai], len(s & t) / len(u)))
    return pd.DataFrame(rows, columns=["disease", "from_age", "jaccard"])

ap = argparse.ArgumentParser()
ap.add_argument("--dir", default="multilayer_modules/ml_out")
ap.add_argument("--edges", default="multilayer_modules/edges_0_5.csv.gz")
ap.add_argument("--pops", nargs="+", default=["total", "mujeres", "hombres"])
ap.add_argument("--rates", nargs="+", default=["0", "0.15"])
ap.add_argument("--min-diseases", type=int, default=5, help="chapters with fewer diseases are not ranked")
a = ap.parse_args()
out = os.path.join(a.dir, "chapter_stability"); os.makedirs(out, exist_ok=True)

e = pd.read_csv(a.edges)
deg = pd.concat([e.rename(columns={"disease_a": "disease"})[["population", "age_band", "disease"]],
                 e.rename(columns={"disease_b": "disease"})[["population", "age_band", "disease"]]])
deg = deg.groupby(["population", "age_band", "disease"]).size().rename("degree").reset_index()

ch_rows, by_age, dis_all = [], [], {}
for pop in a.pops:
    for r in a.rates:
        rr = str(float(r))
        f = os.path.join(a.dir, "modules", f"modules_{pop}_r{rr}.csv")
        if not os.path.exists(f):
            print("missing", f); continue
        m = pd.read_csv(f)
        nd = m.groupby("module").disease.nunique()
        m = m[m.module.isin(nd[nd >= 2].index)]
        m["age_i"] = m.age_band.map({x: i for i, x in enumerate(AGE)})
        t = transitions(m)
        t["chapter"] = t.disease.map(chapter)
        t = t.merge(deg[deg.population == pop][["age_band", "disease", "degree"]],
                    left_on=["from_age", "disease"], right_on=["age_band", "disease"], how="left").drop(columns="age_band")
        t.to_csv(os.path.join(out, f"transitions_{pop}_r{rr}.csv"), index=False)

        d = t.groupby(["disease", "chapter"]).agg(stability=("jaccard", "mean"), n_trans=("jaccard", "size"),
                                                  degree=("degree", "mean")).reset_index()
        X = np.column_stack([np.ones(len(d)), np.log(d.degree.fillna(d.degree.median()))])
        beta = np.linalg.lstsq(X, d.stability.values, rcond=None)[0]
        d["adj_stability"] = d.stability - X @ beta + d.stability.mean()
        d.to_csv(os.path.join(out, f"disease_stability_{pop}_r{rr}.csv"), index=False)
        dis_all[(pop, rr)] = d

        for chap, g in d.groupby("chapter"):
            ch_rows.append(dict(population=pop, relax_rate=rr, chapter=chap, n_diseases=len(g),
                                n_transitions=int(g.n_trans.sum()), median_stability=g.stability.median(),
                                mean_stability=g.stability.mean(), mean_adj_stability=g.adj_stability.mean(),
                                share_reassigned=(t[t.chapter == chap].jaccard < 0.2).mean()))
        ba = t.groupby(["chapter", "from_age"]).jaccard.median().rename("median_jaccard").reset_index()
        ba["population"], ba["relax_rate"] = pop, rr
        by_age.append(ba)

        ok = d.groupby("chapter").filter(lambda g: len(g) >= a.min_diseases)
        kw = kruskal(*[g.adj_stability.values for _, g in ok.groupby("chapter")]) if kruskal else None
        print(f"\n===== {pop}, r = {rr}: {len(d)} diseases, {len(t)} transitions; "
              f"slope of stability on log degree = {beta[1]:+.3f}"
              + (f"; Kruskal-Wallis across chapters (degree-adjusted) p = {kw.pvalue:.2g}" if kw else ""))
        tab = (ok.groupby("chapter").agg(n=("disease", "size"), stability=("stability", "median"),
                                         adjusted=("adj_stability", "mean"))
               .sort_values("adjusted"))
        print(tab.round(2).to_string())

ch = pd.DataFrame(ch_rows); ch.to_csv(os.path.join(out, "chapter_stability.csv"), index=False)
pd.concat(by_age).to_csv(os.path.join(out, "chapter_by_age.csv"), index=False)

for r in a.rates:
    rr = str(float(r))
    if ("mujeres", rr) in dis_all and ("hombres", rr) in dis_all and mannwhitneyu:
        w, mn = dis_all[("mujeres", rr)], dis_all[("hombres", rr)]
        rows = []
        for chap in sorted(set(w.chapter) & set(mn.chapter)):
            x, y = w[w.chapter == chap].adj_stability, mn[mn.chapter == chap].adj_stability
            if len(x) >= a.min_diseases and len(y) >= a.min_diseases:
                rows.append(dict(chapter=chap, n_women=len(x), n_men=len(y), women=x.mean(), men=y.mean(),
                                 p=mannwhitneyu(x, y).pvalue))
        if rows:
            s = pd.DataFrame(rows)
            o = np.argsort(s.p.values); q = s.p.values[o] * len(s) / np.arange(1, len(s) + 1)
            q = np.minimum.accumulate(q[::-1])[::-1]; fdr = np.empty(len(s)); fdr[o] = np.minimum(q, 1)
            s["fdr"] = fdr
            s = s.sort_values("p")
            print(f"\n===== women vs men, r = {rr} (degree-adjusted mean stability; BH FDR) =====")
            print(s.round(3).to_string(index=False))
print(f"\nTables written to {out}")
