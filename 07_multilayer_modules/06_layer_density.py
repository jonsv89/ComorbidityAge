#### This code has been developed by Jon Sanchez-Valle at BSC ####
"""Effect of the density of the age layers on the multilayer modules (Supplementary Text S6).

Part A (uses the saved modules of the main analysis)
  A1. layer sizes: diseases, edges, density = edges / (n (n - 1));
  A2. co-member stability as a function of the age gap (1 to 4 strata apart);
  A3. Spearman correlation between the stability of each consecutive transition and the
      smaller of the two layers' edge counts.

Part B (multilayer Infomap rerun with equalised layers)
  Conditions applied to the base edge set (lfsr < 0.05, CI-low >= 1.01, >= 10 cases) before
  the threshold scan:
    base          all edges (main analysis; saved memberships are reused if found)
    top_median    every layer capped at the median number of edges (strongest edges kept)
    top_p25       every layer capped at the 25th percentile of edges per layer (also p10, p75)
    etop_p25 / erand_p25   the cap applied at every threshold of the scan (strongest or
                  random edges)
    top_min       every layer capped at the number of edges of the sparsest layer
    rand_median   as top_median, edges drawn at random (--seeds replicates)
    rand_min      as top_min, edges drawn at random (--seeds replicates)
  For each condition the stable modules are rebuilt with the same rules and compared with the
  base run: number of modules, share spanning more than one age, mean ages per module, median
  co-member Jaccard between consecutive strata, agreement with the base run (label-free
  co-member Jaccard and within-age adjusted Rand index) and correlation with layer size.

Usage (after 02_multilayer_infomap.py, base run with r = 0.15):
  python 07_multilayer_modules/06_layer_density.py --edges multilayer_modules/edges_0_5.csv.gz \
      --base-dir multilayer_modules/ml_out --out multilayer_modules/density_check \
      --pops total --rate 0.15 --trials 20 --seeds 3

Outputs (in --out): layer_sizes.csv, age_gap_stability.csv, condition_summary.csv,
transition_stability.csv, memberships/ and modules/ by condition.
"""
import argparse, importlib.util, itertools, os, sys, time, warnings
import numpy as np
import pandas as pd

_spec = importlib.util.spec_from_file_location(
    "multilayer_infomap", os.path.join(os.path.dirname(os.path.abspath(__file__)), "02_multilayer_infomap.py"))
mi = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mi)

warnings.filterwarnings("ignore")
AGE = mi.AGE_LEVELS
log = mi.log

def mates_dict(mod):
    """(disease, age index) -> set of diseases sharing its module at that age."""
    m = mod.copy()
    m["age_i"] = m.age_band.map({a: i for i, a in enumerate(AGE)})
    out = {}
    for (_, ai), g in m.groupby(["module", "age_i"]):
        s = set(g.disease)
        for d in s:
            out[(d, ai)] = s - {d}
    return out

def jaccard(s, t):
    u = s | t
    return len(s & t) / len(u) if u else np.nan

def stability_by_gap(mates, gaps=(1, 2, 3, 4)):
    rows = []
    for (d, ai), s in mates.items():
        for g in gaps:
            t = mates.get((d, ai + g))
            if t is not None:
                rows.append((d, ai, g, jaccard(s, t)))
    return pd.DataFrame(rows, columns=["disease", "from_i", "gap", "jaccard"])

def spearman(x, y):
    x, y = pd.Series(x), pd.Series(y)
    ok = x.notna() & y.notna()
    if ok.sum() < 4:
        return np.nan
    return x[ok].rank().corr(y[ok].rank())

def prepare_edges(path):
    e = pd.read_csv(path)
    e = e[e.age_band.isin(AGE)].copy()
    e["layer"] = e.age_band.map({a: i for i, a in enumerate(AGE)})
    codes = np.array(sorted(set(e.disease_a) | set(e.disease_b)))
    idx = {c: i for i, c in enumerate(codes)}
    e["a_id"] = e.disease_a.map(idx)
    e["b_id"] = e.disease_b.map(idx)
    e["w"] = np.log(e.RR_shrunk)
    e = e[e.w > 0].reset_index(drop=True)
    return e, codes

def layer_sizes(e):
    rows = []
    for (pop, L), g in e.groupby(["population", "layer"]):
        n = len(set(g.disease_a) | set(g.disease_b))
        rows.append(dict(population=pop, age_band=AGE[L], layer=L, n_diseases=n, n_edges=len(g),
                         density=len(g) / (n * (n - 1)) if n > 1 else np.nan,
                         mean_out_degree=len(g) / n if n else np.nan))
    return pd.DataFrame(rows)

def equalise(e, kind, k, seed):
    """cap every layer at k edges ('top' = highest CI lower bound, 'rand' = random)."""
    parts = []
    for L, g in e.groupby("layer"):
        if len(g) <= k:
            parts.append(g)
        elif kind == "top":
            parts.append(g.nlargest(k, "CI_low_RR_shrunk"))
        else:
            parts.append(g.sample(n=k, random_state=seed))
    return pd.concat(parts, ignore_index=True)

def run_condition(name, e, codes, pop, args, outdir, cap=None):
    """multilayer Infomap over the threshold grid + stable modules (same rules as main)."""
    mdir = os.path.join(outdir, "memberships")
    os.makedirs(mdir, exist_ok=True)
    mems = {}
    for th in args.thresholds:
        f = os.path.join(mdir, f"mem_{name}_{pop}_th{th}_r{args.rate}.csv.gz")
        el = e[e.CI_low_RR_shrunk >= th]
        if len(el) == 0:
            continue
        if cap is not None:
            cnt = el.groupby("layer").size()
            el = equalise(el, cap[0], int(cnt.quantile(cap[1])), cap[2])
        if os.path.exists(f) and not args.overwrite:
            m = pd.read_csv(f)
        else:
            t0 = time.time()
            m, _ = mi.run_infomap(el, args.rate, args.relax_limit, args.trials, args.seed)
            m["disease"] = codes[m.node.values]
            m["age_band"] = [AGE[i] for i in m.layer.values]
            m.to_csv(f, index=False)
            log(f"{name} {pop} th={th}: {len(el):,} links, {m.module.nunique()} modules ({time.time() - t0:.0f}s)")
        m["sn"] = m.disease + "|" + m.age_band
        mems[th] = m
    mod, frag = mi.stable_modules(mems, args.frag_cut, args.big_cut, args.min_shared)
    if mod is None:
        log(f"{name} {pop}: no stable modules")
        return None
    nd = mod.groupby("module").disease.nunique()
    mod = mod[mod.module.isin(nd[nd >= 2].index)].copy()
    os.makedirs(os.path.join(outdir, "modules"), exist_ok=True)
    mod.to_csv(os.path.join(outdir, "modules", f"modules_{name}_{pop}_r{args.rate}.csv"), index=False)
    return mod

def run_condition_from(base_dir, pop, args):
    mems = {}
    for th in args.thresholds:
        f = os.path.join(base_dir, "memberships", f"mem_{pop}_th{th}_r{args.rate}.csv.gz")
        if os.path.exists(f):
            m = pd.read_csv(f)
            m["sn"] = m.disease + "|" + m.age_band
            mems[th] = m
    if not mems:
        return None
    mod, _ = mi.stable_modules(mems, args.frag_cut, args.big_cut, args.min_shared)
    if mod is None:
        return None
    nd = mod.groupby("module").disease.nunique()
    return mod[mod.module.isin(nd[nd >= 2].index)].copy()

def summarise(name, rep, mod, sizes_pop, base_mates, base_mod):
    mates = mates_dict(mod)
    gap = stability_by_gap(mates, gaps=(1,))
    per = mod.groupby("module").agg(n_ages=("age_band", "nunique"), n_state=("sn", "size"))
    row = dict(condition=name, replicate=rep, n_modules=len(per), n_state_nodes=len(mod),
               share_multi_age=(per.n_ages > 1).mean(), mean_ages_per_module=per.n_ages.mean(),
               transitions=len(gap),
               median_comember_jaccard=gap.jaccard.median() if len(gap) else np.nan,
               share_reassigned_lt02=(gap.jaccard < 0.2).mean() if len(gap) else np.nan,
               share_stable_ge05=(gap.jaccard >= 0.5).mean() if len(gap) else np.nan)
    tr = gap.groupby("from_i").jaccard.median().rename("median_jaccard").reset_index()
    sz = sizes_pop.set_index("layer").n_edges
    tr["min_edges_pair"] = [min(sz.get(i, np.nan), sz.get(i + 1, np.nan)) for i in tr.from_i]
    row["spearman_stability_vs_layer_size"] = spearman(tr.min_edges_pair, tr.median_jaccard)
    if base_mates is not None and name != "base":
        common = [k for k in mates if k in base_mates]
        j = [jaccard(mates[k], base_mates[k]) for k in common]
        row["state_nodes_common_with_base"] = len(common)
        row["median_comember_jaccard_vs_base"] = float(np.nanmedian(j)) if j else np.nan
        b = base_mod.set_index("sn").module
        a = mod.set_index("sn").module
        cm = b.index.intersection(a.index)
        age = pd.Series(cm.str.split("|").str[1], index=cm)
        per_age = [mi.ari(b.loc[ix], a.loc[ix]) for _, ix in age.groupby(age).groups.items() if len(ix) > 2]
        row["ARI_within_age_vs_base"] = float(np.mean(per_age)) if per_age else np.nan
    tr["condition"] = name
    tr["replicate"] = rep
    return row, tr

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--edges", default="multilayer_modules/edges_0_5.csv.gz")
    ap.add_argument("--base-dir", default="multilayer_modules/ml_out",
                    help="output folder of 02_multilayer_infomap.py (main analysis)")
    ap.add_argument("--out", default="multilayer_modules/density_check")
    ap.add_argument("--pops", nargs="+", default=["total"])
    ap.add_argument("--rate", type=float, default=0.15)
    ap.add_argument("--conditions", nargs="+", default=["top_median", "top_p25", "rand_median", "rand_p25", "top_min"])
    ap.add_argument("--seeds", type=int, default=3, help="replicates for the random conditions")
    ap.add_argument("--thresholds", nargs="+", type=float, default=mi.THRESHOLDS)
    ap.add_argument("--relax-limit", type=int, default=1)
    ap.add_argument("--trials", type=int, default=20)
    ap.add_argument("--seed", type=int, default=123)
    ap.add_argument("--frag-cut", type=float, default=0.5)
    ap.add_argument("--big-cut", type=float, default=0.2)
    ap.add_argument("--min-shared", type=int, default=2)
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--only-part-a", action="store_true", help="skip the Infomap reruns")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    edges, codes = prepare_edges(args.edges)
    sizes = layer_sizes(edges)
    sizes.to_csv(os.path.join(args.out, "layer_sizes.csv"), index=False)
    log("layer sizes (edges at the base criterion):")
    print(sizes.pivot(index="age_band", columns="population", values="n_edges").reindex(AGE).to_string())

    all_rows, all_tr, gap_rows = [], [], []
    for pop in args.pops:
        e = edges[edges.population == pop].copy()
        sp = sizes[sizes.population == pop]
        base_mod = run_condition_from(args.base_dir, pop, args)
        if base_mod is None:
            log(f"{pop}: no base memberships in {args.base_dir}; base re-run here")
            base_mod = run_condition("base", e, codes, pop, args, args.out)
        if base_mod is None:
            continue
        base_mates = mates_dict(base_mod)

        g = stability_by_gap(base_mates, gaps=(1, 2, 3, 4))
        a2 = g.groupby("gap").jaccard.agg(["count", "median", "mean"]).reset_index()
        a2.insert(0, "population", pop)
        gap_rows.append(a2)
        log(f"{pop}: co-member Jaccard by age gap (main analysis)")
        print(a2.round(3).to_string(index=False))
        rows_t = []
        for th in args.thresholds:
            c = e[e.CI_low_RR_shrunk >= th].groupby("layer").size()
            for L in range(len(AGE)):
                rows_t.append(dict(population=pop, threshold=th, age_band=AGE[L], n_edges=int(c.get(L, 0))))
        st = pd.DataFrame(rows_t)
        st.to_csv(os.path.join(args.out, f"layer_sizes_by_threshold_{pop}.csv"), index=False)
        log(f"{pop}: edges per layer at each threshold")
        print(st.pivot(index="age_band", columns="threshold", values="n_edges").reindex(AGE).to_string())
        pm = stability_by_gap(mates_dict(base_mod), gaps=range(1, 10))
        pm["to_i"] = pm.from_i + pm.gap
        pp = pm.groupby(["from_i", "to_i"]).jaccard.median().reset_index()
        szs = sp.set_index("layer").n_edges
        pp["gap"] = pp.to_i - pp.from_i
        pp["log_min_edges"] = np.log10([min(szs[a], szs[b]) for a, b in zip(pp.from_i, pp.to_i)])
        pp["log_max_edges"] = np.log10([max(szs[a], szs[b]) for a, b in zip(pp.from_i, pp.to_i)])
        pp.to_csv(os.path.join(args.out, f"layer_pair_stability_{pop}.csv"), index=False)
        R = pp[["jaccard", "gap", "log_min_edges", "log_max_edges"]].rank()
        X = R[["gap", "log_min_edges", "log_max_edges"]]; X = (X - X.mean()) / X.std()
        yv = (R.jaccard - R.jaccard.mean()) / R.jaccard.std()
        beta = np.linalg.lstsq(np.column_stack([np.ones(len(X)), X.values]), yv.values, rcond=None)[0][1:]
        log(f"{pop}: layer pairs (n={len(pp)}): rank-based standardised coefficients for co-member Jaccard "
            f"-> age gap {beta[0]:.2f}, log size of smaller layer {beta[1]:.2f}, log size of larger layer {beta[2]:.2f}; "
            f"Spearman with gap {spearman(pp.gap, pp.jaccard):.2f}, with smaller layer size {spearman(pp.log_min_edges, pp.jaccard):.2f}")
        row, tr = summarise("base", 0, base_mod, sp, None, base_mod)
        row["population"] = pop; tr["population"] = pop
        all_rows.append(row); all_tr.append(tr)
        if args.only_part_a:
            continue

        k_med = int(sp.n_edges.median())
        k_min = int(sp.n_edges.min())
        log(f"{pop}: caps -> median {k_med:,} edges, minimum {k_min:,} edges per layer")
        for cond in args.conditions:
            kind, which = cond.split("_")
            at_th = kind.startswith("e")
            kind_ = kind[1:] if at_th else kind
            if which == "median":
                k = k_med; q = 0.5
            elif which == "min":
                k = k_min; q = 0.0
            else:
                q = int(which[1:]) / 100; k = int(sp.n_edges.quantile(q))
            reps = range(args.seeds) if kind_ == "rand" else [0]
            for rep in reps:
                name = f"{cond}" + (f"_s{rep}" if kind_ == "rand" else "")
                if at_th:
                    ec = e
                    mod = run_condition(name, ec, codes, pop, args, args.out, cap=(kind_, q, args.seed + rep))
                else:
                    ec = equalise(e, kind_, k, args.seed + rep)
                    mod = run_condition(name, ec, codes, pop, args, args.out)
                if mod is None:
                    continue
                row, tr = summarise(cond, rep, mod, layer_sizes(ec).query("population == @pop"),
                                    base_mates, base_mod)
                row["population"] = pop; row["cap_edges_per_layer"] = np.nan if at_th else k
                tr["population"] = pop
                all_rows.append(row); all_tr.append(tr)
                pd.DataFrame(all_rows).to_csv(os.path.join(args.out, "condition_summary.csv"), index=False)

    summ = pd.DataFrame(all_rows)
    summ.to_csv(os.path.join(args.out, "condition_summary.csv"), index=False)
    if all_tr:
        pd.concat(all_tr).to_csv(os.path.join(args.out, "transition_stability.csv"), index=False)
    if gap_rows:
        pd.concat(gap_rows).to_csv(os.path.join(args.out, "age_gap_stability.csv"), index=False)
    log("condition summary (random conditions: mean over replicates)")
    num = summ.drop(columns=["replicate"]).groupby(["population", "condition"], sort=False).mean(numeric_only=True)
    with pd.option_context("display.width", 220, "display.max_columns", 30):
        print(num.round(3).to_string())

if __name__ == "__main__":
    main()
