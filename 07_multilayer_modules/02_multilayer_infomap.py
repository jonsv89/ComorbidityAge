#### This code has been developed by Jon Sanchez-Valle at BSC ####
"""Multilayer comorbidity modules across age (Infomap with relax-rate coupling).

Layers are the ten age strata, one multilayer network per population. Intra-layer links are
the significant directed pairs A -> B of each stratum, weighted by log(shrunk RR). A random
walker on disease i in age layer a follows the links of its own layer with probability 1 - r
and, with probability r, relaxes to the links of i in the adjacent age layers (relax limit 1).
r = 0 corresponds to independent single-layer Infomap in each stratum.

The lower credible bound of the shrunk RR is scanned and modules are built from pairs of state
nodes (disease, age) that are co-clustered at every threshold of the fragmented zone, so a
module can span several ages and a disease can belong to different modules at different ages.

Stages
  scan    : Infomap on the grid population x threshold x relax rate; saves the state-node
            memberships and a summary (largest-module fraction, number of modules, modules
            spanning more than one age layer).
  modules : stable multilayer modules from the saved memberships.
  all     : both.

Usage:
  python 07_multilayer_modules/02_multilayer_infomap.py --stage all \
      --edges multilayer_modules/edges_0_5.csv.gz --out multilayer_modules/ml_out \
      --pops total mujeres hombres --rates 0 0.05 0.15 0.3 --trials 20
"""
import argparse, itertools, os, sys, time, warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
AGE_LEVELS = ["0-10", "10-20", "20-30", "30-40", "40-50", "50-60", "60-70", "70-80", "80-90", "90+"]
THRESHOLDS = [1.01, 1.2, 1.5, 2, 3, 5, 8]

def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)

def run_independent(e, trials, seed):
    """rate = 0: each age layer clustered on its own (= the current analysis).
    Not the same as a multilayer run with relax rate 0, in which modules can
    still span layers because state nodes of the same disease share a codeword."""
    import infomap
    out, cl, offset = [], 0.0, 0
    for L, el in e.groupby("layer"):
        im = infomap.Infomap(f"--directed --two-level --silent --num-trials {trials} --seed {seed}")
        for a, b, w in zip(el.a_id.values, el.b_id.values, el.w.values):
            im.add_link(int(a), int(b), float(w))
        im.run()
        m = pd.DataFrame([(L, n.node_id, n.module_id + offset, n.flow) for n in im.nodes],
                         columns=["layer", "node", "module", "flow"])
        offset = m.module.max() + 1
        out.append(m); cl += im.codelength
    return pd.concat(out, ignore_index=True), cl

def run_infomap(e, rate, limit, trials, seed):
    if rate == 0:
        return run_independent(e, trials, seed)
    import infomap
    flags = (f"--directed --two-level --silent --num-trials {trials} --seed {seed} "
             f"--multilayer-relax-rate {rate} --multilayer-relax-limit {limit}")
    im = infomap.Infomap(flags)
    for L, a, b, w in zip(e.layer.values, e.a_id.values, e.b_id.values, e.w.values):
        im.add_multilayer_intra_link(int(L), int(a), int(b), float(w))
    im.run()
    mem = pd.DataFrame([(n.layer_id, n.node_id, n.module_id, n.flow) for n in im.nodes],
                       columns=["layer", "node", "module", "flow"])
    return mem, im.codelength

def stage_scan(args, edges, codes):
    os.makedirs(os.path.join(args.out, "memberships"), exist_ok=True)
    rows = []
    for pop, th, rate in itertools.product(args.pops, args.thresholds, args.rates):
        f = os.path.join(args.out, "memberships", f"mem_{pop}_th{th}_r{rate}.csv.gz")
        e = edges[(edges.population == pop) & (edges.CI_low_RR_shrunk >= th)]
        if len(e) == 0:
            continue
        if os.path.exists(f) and not args.overwrite:
            mem = pd.read_csv(f); cl = np.nan
        else:
            t0 = time.time()
            mem, cl = run_infomap(e, rate, args.relax_limit, args.trials, args.seed)
            mem["disease"] = codes[mem.node.values]
            mem["age_band"] = [AGE_LEVELS[i] for i in mem.layer.values]
            mem.to_csv(f, index=False)
            log(f"{pop} th={th} r={rate}: {len(e):,} links, {len(mem):,} state nodes, "
                f"{mem.module.nunique()} modules ({time.time() - t0:.0f}s)")
        size = mem.groupby("module").size()
        span = mem.groupby("module").layer.nunique()
        by_lay = mem.groupby(["layer", "module"]).size()
        lay_largest = (by_lay.groupby(level=0).max() / mem.groupby("layer").size())
        big = size[size >= 3].index
        rows.append(dict(population=pop, threshold=th, relax_rate=rate, n_links=len(e),
                         n_state_nodes=len(mem), n_modules=mem.module.nunique(),
                         largest_frac=size.max() / len(mem),
                         largest_frac_within_age_max=lay_largest.max(),
                         largest_frac_within_age_median=lay_largest.median(), codelength=cl,
                         share_multi_age=(span.loc[big] > 1).mean() if len(big) else np.nan,
                         mean_ages_per_module=span.loc[big].mean() if len(big) else np.nan))
    s = pd.DataFrame(rows)
    s.to_csv(os.path.join(args.out, "scan_summary.csv"), index=False)
    log("scan summary written")
    with pd.option_context("display.width", 200, "display.max_rows", 500):
        print(s.round(3).to_string(index=False))
    return s

def components(pairs, nodes):
    parent = {n: n for n in nodes}
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for a, b in pairs:
        ra, rb = find(a), find(b)
        if ra != rb: parent[ra] = rb
    return {n: find(n) for n in nodes}

def stable_modules(mems, frag_cut, big_cut, min_shared):
    """mems: dict threshold -> membership DataFrame (columns sn, layer, module).

    Generalises the single-layer rules to state nodes, layer by layer, so that
    with independent layers (r = 0) it reproduces the current analysis:
      * a threshold is in the fragmented zone FOR A GIVEN AGE LAYER if the
        largest module covers < frag_cut of that layer's state nodes;
      * within a layer, the part of a module covering > big_cut of the layer's
        state nodes is excluded at that threshold;
      * two state nodes (same or different ages) form a stable pair if they are
        co-clustered at every threshold at which both are present and both of
        their layers are fragmented, and this happens at >= min_shared thresholds;
      * modules = connected components of stable pairs.
    """
    frag_by_layer, eligible, co = {}, {}, []
    for th, m in mems.items():
        lay_n = m.groupby("layer").size()
        share = m.groupby(["layer", "module"]).size() / lay_n.reindex(
            m.groupby(["layer", "module"]).size().index.get_level_values(0)).values
        largest = share.groupby(level=0).max()
        frag_layers = set(largest[largest < frag_cut].index)
        frag_by_layer[th] = frag_layers
        mm = m[m.layer.isin(frag_layers)]
        eligible[th] = set(mm.sn)
        ok = share[share <= big_cut].reset_index()[["layer", "module"]]
        mm = mm.merge(ok, on=["layer", "module"])
        sz = mm.groupby("module").size()
        mm = mm[mm.module.isin(sz[sz >= 2].index)][["sn", "module"]]
        if len(mm) == 0:
            continue
        p = mm.merge(mm, on="module")
        co.append(p[p.sn_x < p.sn_y][["sn_x", "sn_y"]])
    layers_frag = pd.Series({L: sum(L in v for v in frag_by_layer.values())
                             for L in sorted(set().union(*[set(m.layer) for m in mems.values()]))})
    if not co:
        return None, layers_frag
    co = pd.concat(co).value_counts().rename("n_co").reset_index()
    both = np.zeros(len(co), dtype=int)
    for th, s in eligible.items():
        both += (co.sn_x.isin(s) & co.sn_y.isin(s)).values
    co["n_both"] = both
    st = co[(co.n_co == co.n_both) & (co.n_both >= min_shared)]
    if len(st) == 0:
        return None, layers_frag
    nodes = pd.unique(st[["sn_x", "sn_y"]].values.ravel())
    comp = components(zip(st.sn_x, st.sn_y), nodes)
    mod = pd.DataFrame({"sn": list(comp.keys()), "root": list(comp.values())})
    mod["module"] = mod.root.astype("category").cat.codes + 1
    mod[["disease", "age_band"]] = mod.sn.str.split("|", expand=True)
    return mod.drop(columns="root"), layers_frag

def ari(x, y):
    ct = pd.crosstab(x, y).values
    comb = lambda v: v * (v - 1) / 2
    s_ij = comb(ct).sum(); s_a = comb(ct.sum(1)).sum(); s_b = comb(ct.sum(0)).sum()
    n = comb(ct.sum()); exp = s_a * s_b / n; mx = (s_a + s_b) / 2
    return (s_ij - exp) / (mx - exp) if mx != exp else 1.0

def stage_modules(args):
    os.makedirs(os.path.join(args.out, "modules"), exist_ok=True)
    summ, results = [], {}
    for pop, rate in itertools.product(args.pops, args.rates):
        mems = {}
        for th in args.thresholds:
            f = os.path.join(args.out, "memberships", f"mem_{pop}_th{th}_r{rate}.csv.gz")
            if os.path.exists(f):
                m = pd.read_csv(f)
                m["sn"] = m.disease + "|" + m.age_band
                mems[th] = m
        if not mems:
            continue
        mod, frag = stable_modules(mems, args.frag_cut, args.big_cut, args.min_shared)
        frag_txt = " ".join(f"{AGE_LEVELS[L]}:{n}" for L, n in frag.items())
        if mod is None:
            log(f"{pop} r={rate}: no stable modules (fragmented thresholds per age {frag_txt})")
            continue
        mod.to_csv(os.path.join(args.out, "modules", f"modules_{pop}_r{rate}.csv"), index=False)
        results[(pop, rate)] = mod
        order = {a: i for i, a in enumerate(AGE_LEVELS)}
        mod["age_i"] = mod.age_band.map(order)
        per = mod.groupby("module").agg(n_state_nodes=("sn", "size"), n_diseases=("disease", "nunique"),
                                        n_ages=("age_band", "nunique"),
                                        first_age=("age_i", "min"), last_age=("age_i", "max"))
        per["first_age"] = [AGE_LEVELS[i] for i in per.first_age]
        per["last_age"] = [AGE_LEVELS[i] for i in per.last_age]
        per.to_csv(os.path.join(args.out, "modules", f"module_summary_{pop}_r{rate}.csv"))
        dm = mod.groupby("disease").agg(n_ages=("age_band", "nunique"), n_modules=("module", "nunique"))
        dm = dm[dm.n_ages >= 2]
        summ.append(dict(population=pop, relax_rate=rate, n_fragmented_thresholds_per_age=frag_txt,
                         n_modules=len(per), n_modules_ge5=(per.n_state_nodes >= 5).sum(),
                         share_multi_age=(per.n_ages > 1).mean(),
                         mean_ages_per_module=per.n_ages.mean(),
                         diseases_in_2plus_ages=len(dm),
                         share_switching_module=((dm.n_modules > 1).mean() if len(dm) and rate > 0 else np.nan)))
        log(f"{pop} r={rate}: {len(per)} modules; {100 * (per.n_ages > 1).mean():.0f}% span >1 age")
    for pop in args.pops:
        if (pop, 0.0) not in results:
            continue
        base = results[(pop, 0.0)].set_index("sn").module
        for rate in args.rates:
            if rate == 0 or (pop, rate) not in results:
                continue
            alt = results[(pop, rate)].set_index("sn").module
            common = base.index.intersection(alt.index)
            age = pd.Series(common.str.split("|").str[1], index=common)
            per_age = [ari(base.loc[ix], alt.loc[ix]) for _, ix in age.groupby(age).groups.items()
                       if len(ix) > 2]
            for s in summ:
                if s["population"] == pop and s["relax_rate"] == rate:
                    s["ARI_within_age_vs_r0"] = np.mean(per_age) if per_age else np.nan
                    s["state_nodes_common_with_r0"] = len(common)
    s = pd.DataFrame(summ)
    s.to_csv(os.path.join(args.out, "modules_summary.csv"), index=False)
    with pd.option_context("display.width", 200):
        print(s.round(3).to_string(index=False))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["scan", "modules", "all"], default="all")
    ap.add_argument("--edges", default="edges_0_5.csv.gz")
    ap.add_argument("--out", default="ml_out")
    ap.add_argument("--pops", nargs="+", default=["total", "mujeres", "hombres"])
    ap.add_argument("--rates", nargs="+", type=float, default=[0.0, 0.05, 0.15, 0.3])
    ap.add_argument("--thresholds", nargs="+", type=float, default=THRESHOLDS)
    ap.add_argument("--relax-limit", type=int, default=1)
    ap.add_argument("--trials", type=int, default=20)
    ap.add_argument("--seed", type=int, default=123)
    ap.add_argument("--frag-cut", type=float, default=0.5)
    ap.add_argument("--big-cut", type=float, default=0.2)
    ap.add_argument("--min-shared", type=int, default=2)
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()

    if args.stage in ("scan", "all"):
        edges = pd.read_csv(args.edges)
        edges = edges[edges.age_band.isin(AGE_LEVELS)].copy()
        edges["layer"] = edges.age_band.map({a: i for i, a in enumerate(AGE_LEVELS)})
        codes = np.array(sorted(set(edges.disease_a) | set(edges.disease_b)))
        idx = {c: i for i, c in enumerate(codes)}
        edges["a_id"] = edges.disease_a.map(idx); edges["b_id"] = edges.disease_b.map(idx)
        edges["w"] = np.log(edges.RR_shrunk)
        edges = edges[edges.w > 0]
        log(f"{len(edges):,} significant links, {len(codes)} diseases")
        stage_scan(args, edges, codes)
    if args.stage in ("modules", "all"):
        stage_modules(args)

if __name__ == "__main__":
    main()
