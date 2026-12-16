#### This code has been developed by Jon Sanchez-Valle at BSC ####
"""Describes the stable multilayer modules written by 02_multilayer_infomap.py.

For each relax rate it prints:
  1. the number of age layers spanned by each module;
  2. the largest modules, the ages they cover and their most persistent diseases;
  3. module co-member stability: for every disease present in a module at two consecutive
     ages, the Jaccard overlap of the diseases it shares a module with at each age. It does
     not depend on module labels, so it is comparable across relax rates (including r = 0);
  4. the module trajectory of selected diseases across age.

Usage:
  python 07_multilayer_modules/03_describe_modules.py --dir multilayer_modules/ml_out \
      --pop total --rates 0 0.05 0.15 0.3 --diseases M81 F32 F17 J44
"""
import argparse, os
import numpy as np
import pandas as pd

AGE = ["0-10", "10-20", "20-30", "30-40", "40-50", "50-60", "60-70", "70-80", "80-90", "90+"]

ap = argparse.ArgumentParser()
ap.add_argument("--dir", default="multilayer_modules/ml_out")
ap.add_argument("--pop", default="total")
ap.add_argument("--rates", nargs="+", default=["0", "0.05", "0.15", "0.3"])
ap.add_argument("--diseases", nargs="*", default=["M81"])
ap.add_argument("--top", type=int, default=12)
a = ap.parse_args()

summary = []
for r in a.rates:
    rr = str(float(r))
    f = os.path.join(a.dir, "modules", f"modules_{a.pop}_r{rr}.csv")
    if not os.path.exists(f):
        print(f"missing {f}"); continue
    m = pd.read_csv(f)
    m["age_i"] = m.age_band.map({x: i for i, x in enumerate(AGE)})
    print(f"\n==================== {a.pop}, relax rate {rr} ====================")

    span = m.groupby("module").age_i.agg(["nunique", "min", "max"])
    print("Modules by number of age layers spanned:")
    print(span["nunique"].value_counts().sort_index().to_string())

    print(f"\nLargest {a.top} modules:")
    for mod, g in sorted(m.groupby("module"), key=lambda kv: -len(kv[1]))[:a.top]:
        ages = sorted(g.age_i.unique())
        core = g.groupby("disease").size().sort_values(ascending=False)
        print(f"  module {mod}: {len(g)} state nodes, {g.disease.nunique()} diseases, "
              f"ages {AGE[ages[0]]} to {AGE[ages[-1]]} ({len(ages)} layers); "
              f"most persistent: {', '.join(f'{d}({n})' for d, n in core.head(8).items())}")

    mates = {}
    for (mod, ai), g in m.groupby(["module", "age_i"]):
        s = set(g.disease)
        for d in s:
            mates[(d, ai)] = s - {d}
    jac = []
    for (d, ai), s in mates.items():
        if (d, ai + 1) in mates:
            t = mates[(d, ai + 1)]
            u = s | t
            jac.append((d, AGE[ai], len(s & t) / len(u) if u else np.nan))
    jac = pd.DataFrame(jac, columns=["disease", "from_age", "jaccard_mates"])
    if len(jac):
        print(f"\nModule-mate stability between consecutive ages ({len(jac)} disease transitions): "
              f"median Jaccard {jac.jaccard_mates.median():.2f}; "
              f"{100 * (jac.jaccard_mates < 0.2).mean():.0f}% < 0.2 (reassigned), "
              f"{100 * (jac.jaccard_mates >= 0.5).mean():.0f}% >= 0.5 (stable)")
        print(jac.groupby("from_age").jaccard_mates.median().round(2).to_string())

    for d in a.diseases:
        g = m[m.disease == d].sort_values("age_i")
        if len(g) == 0:
            print(f"\n{d}: not in any stable module"); continue
        print(f"\n{d} across age:")
        for _, row in g.iterrows():
            mates_here = sorted(m[(m.module == row.module) & (m.age_i == row.age_i)].disease)
            mates_here = [x for x in mates_here if x != d]
            print(f"  {row.age_band:>6}  module {row.module:>4}  with {len(mates_here):>3}: "
                  f"{', '.join(mates_here[:12])}{' ...' if len(mates_here) > 12 else ''}")
    summary.append(dict(relax_rate=rr, n_modules=span.shape[0],
                        median_layers=span["nunique"].median(),
                        share_ge3_layers=(span["nunique"] >= 3).mean(),
                        median_mate_jaccard=jac.jaccard_mates.median() if len(jac) else np.nan,
                        transitions=len(jac)))

print("\n==================== summary ====================")
print(pd.DataFrame(summary).round(3).to_string(index=False))
