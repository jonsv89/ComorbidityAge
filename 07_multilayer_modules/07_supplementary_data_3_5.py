#### This code has been developed by Jon Sanchez-Valle at BSC ####
"""Builds Supplementary Data 3-5 (multilayer modules) from the outputs of the module scripts.

  Data 3   module membership: population, coupling (relax rate), module, ICD-10 code, age stratum
  Data 4a  size and age span of every module (from module_summary_{pop}_r{rate}.csv)
  Data 4b  threshold-scan diagnostics (from scan_summary.csv)
  Data 5a  co-member stability of every diagnosis for each pair of consecutive strata
  Data 5b  diagnosis-level mean and degree-adjusted stability

Reads <dir>/modules/ (02_multilayer_infomap.py) and <dir>/chapter_stability/ (04_comember_stability.py,
run with all the relax rates that should appear in Data 5).

Usage: python 07_multilayer_modules/07_supplementary_data_3_5.py --dir multilayer_modules/ml_out --out SupplementaryData
"""

import argparse
import os

import pandas as pd

POP = {"total": "combined", "mujeres": "women", "hombres": "men"}
AGE = {"0-10": "0-9", "10-20": "10-19", "20-30": "20-29", "30-40": "30-39", "40-50": "40-49",
       "50-60": "50-59", "60-70": "60-69", "70-80": "70-79", "80-90": "80-89", "90+": "90+"}

ap = argparse.ArgumentParser()
ap.add_argument("--dir", default="multilayer_modules/ml_out")
ap.add_argument("--out", default="SupplementaryData")
ap.add_argument("--pops", nargs="+", default=["total", "mujeres", "hombres"])
ap.add_argument("--rates", nargs="+", default=["0", "0.05", "0.15", "0.3"])
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
stab = os.path.join(a.dir, "chapter_stability")


def read(path):
    if not os.path.exists(path):
        print("missing", path)
        return None
    return pd.read_csv(path)


def tag(d, pop, rr):
    d.insert(0, "coupling_r", float(rr))
    d.insert(0, "population", POP[pop])
    return d


mem, size, trans, dis = [], [], [], []
for pop in a.pops:
    for r in a.rates:
        rr = str(float(r))
        m = read(os.path.join(a.dir, "modules", f"modules_{pop}_r{rr}.csv"))
        if m is not None:
            m = m[["module", "disease", "age_band"]].rename(columns={"disease": "icd10_code", "age_band": "age_stratum"})
            m["age_stratum"] = m.age_stratum.map(AGE)
            mem.append(tag(m.sort_values(["module", "age_stratum", "icd10_code"]), pop, rr))
        s = read(os.path.join(a.dir, "modules", f"module_summary_{pop}_r{rr}.csv"))
        if s is not None:
            s["first_age"] = s.first_age.map(AGE)
            s["last_age"] = s.last_age.map(AGE)
            size.append(tag(s.rename(columns={"first_age": "first_stratum", "last_age": "last_stratum",
                                              "n_ages": "n_strata"}), pop, rr))
        t = read(os.path.join(stab, f"transitions_{pop}_r{rr}.csv"))
        if t is not None:
            t = t.sort_values("from_age", key=lambda x: x.map(list(AGE).index), kind="stable")
            t = t.sort_values("disease", kind="stable")
            t["from_age"] = t.from_age.map(AGE)
            trans.append(tag(t.rename(columns={"from_age": "from_stratum", "jaccard": "comember_jaccard"}), pop, rr))
        d = read(os.path.join(stab, f"disease_stability_{pop}_r{rr}.csv"))
        if d is not None:
            dis.append(tag(d.rename(columns={"stability": "mean_stability", "n_trans": "n_transitions",
                                             "degree": "mean_degree", "adj_stability": "degree_adjusted_stability"}),
                           pop, rr))

scan = read(os.path.join(a.dir, "scan_summary.csv"))
if scan is not None:
    scan["population"] = scan.population.map(POP)
    scan = scan.drop(columns=[c for c in ("codelength",) if c in scan.columns])
    scan = scan.rename(columns={"relax_rate": "coupling_r", "threshold": "ci_low_threshold"})


def write(name, parts):
    if parts is None or (isinstance(parts, list) and not parts):
        print("not written (no input):", name)
        return
    d = pd.concat(parts, ignore_index=True) if isinstance(parts, list) else parts
    d.to_csv(os.path.join(a.out, name), index=False)
    print(f"{name}: {len(d):,} rows")


write("Supplementary_Data_3_module_membership.csv", mem)
write("Supplementary_Data_4a_module_size_span.csv", size)
write("Supplementary_Data_4b_threshold_scan.csv", scan)
write("Supplementary_Data_5a_comember_transitions.csv", trans)
write("Supplementary_Data_5b_diagnosis_stability.csv", dis)
