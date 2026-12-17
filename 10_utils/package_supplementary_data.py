#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Prepares the Supplementary Data for public deposit: checks that no cell is based on fewer than 5 individuals,
# masks the intermediate-diagnosis tables (Data 6-8) where it is, writes age strata as 0-9, 10-19, ... and
# zips everything with a README.
#
# Input folder: one file per table, named Supplementary_Data_<n>[a|b]_*.csv (or .csv.gz), n = 1-8.
# For each row of Data 6-8 the number of individuals with the intermediate diagnosis D in a group is n x pct.
# If it is < 5 (also when recomputed from the percentage rounded to 4 decimals) the percentages and everything from which they could be recomputed are set to missing
# and small_count_masked is TRUE. The input files are not modified.
# Usage: python 10_utils/package_supplementary_data.py SupplementaryData SupplementaryData_shareable

import glob
import os
import re
import sys
import zipfile

import pandas as pd

src, dst = sys.argv[1], sys.argv[2]
os.makedirs(dst, exist_ok=True)
MIN_N = 5

AGE = {"0-10": "0-9", "10-20": "10-19", "20-30": "20-29", "30-40": "30-39", "40-50": "40-49",
       "50-60": "50-59", "60-70": "60-69", "70-80": "70-79", "80-90": "80-89"}
AGE_COLS = ["age_band", "age_stratum", "age_stratum_from", "age_stratum_to", "from_stratum",
            "first_stratum", "last_stratum", "Age stratum"]

MASK = {
    "6": (["g1", "g2"], ["pct_g1", "pct_g2", "specific_enrichment", "p_value", "fdr", "fdr_global"]),
    "7": (["g1", "g2"], ["pct_g1", "pct_g2", "specific_enrichment", "p_value", "fdr",
                         "excess_over_background_median"]),
}

def small_count(n, p):
    # also masks rows whose count would fall below the limit when recomputed from the rounded percentage
    return ((n * p).round() < MIN_N) | ((n * p.round(4)).round() < MIN_N)


report = []
for f in sorted(glob.glob(os.path.join(src, "Supplementary_Data_*"))):
    name = os.path.basename(f)
    m = re.match(r"Supplementary_Data_(\d)([ab]?)_", name)
    if not m or not name.endswith((".csv", ".csv.gz")):
        continue
    num = m.group(1)
    d = pd.read_csv(f)
    n_in = len(d)

    for c in AGE_COLS:
        if c in d.columns:
            d[c] = d[c].replace(AGE)

    masked = 0
    if num in MASK:
        groups, cols = MASK[num]
        small = pd.Series(False, index=d.index)
        for g in groups:
            small |= small_count(d[f"n_{g}"], d[f"pct_{g}"])
        cols = [c for c in cols if c in d.columns]
        d["small_count_masked"] = small
        d.loc[small, cols] = pd.NA
        for g in groups:
            d[f"pct_{g}"] = d[f"pct_{g}"].round(4)
        masked = int(small.sum())
    elif num == "8":
        small = pd.Series(False, index=d.index)
        for s in ("young", "old"):
            sm = small_count(d[f"n_{s}"], d[f"pct_{s}"])
            hide = [f"pct_{s}", f"fdr_{s}", f"enrich_{s}"]
            d.loc[sm, hide] = pd.NA
            small |= sm
        d.loc[small, [c for c in ("prop_test_p", "fdr_change", "rel_change") if c in d.columns]] = pd.NA
        d["small_count_masked"] = small
        for s in ("young", "old"):
            d[f"pct_{s}"] = d[f"pct_{s}"].round(4)
        masked = int(small.sum())

    out = os.path.join(dst, re.sub(r"\.csv\.gz$", ".csv", name))
    d.to_csv(out, index=False)
    report.append((os.path.basename(out), n_in, masked))

print(f"{'file':70s} {'rows':>10s} {'masked':>9s}")
for n, r, k in report:
    print(f"{n:70s} {r:>10,d} {k:>9,d}")
print("\nResidual check (counts < 5 in the written files):")

pat = re.compile(r"(^n_|_n$|^n$|case|event|count|exposed|patients|individuals)", re.I)
bad = 0
for f in sorted(glob.glob(os.path.join(dst, "*.csv"))):
    d = pd.read_csv(f)
    for c in d.columns:
        if pat.search(c) and pd.api.types.is_numeric_dtype(d[c]) and d[c].dtype != bool \
                and c != "small_count_masked" and "n_negative_controls" not in c \
                and not c.startswith(("n_modules", "n_state", "n_diseases", "n_strata", "n_transitions",
                                      "n_links", "n_women", "n_men")):
            k = int((d[c] < MIN_N).sum())
            if k:
                bad += 1
                print(f"  {os.path.basename(f)}: {c} has {k} rows < {MIN_N}")
    for g in ("g1", "g2", "young", "old"):
        n, p = f"n_{g}", f"pct_{g}"
        if n in d.columns and p in d.columns:
            x = (d[n] * d[p]).round()
            k = int((x < MIN_N).sum())
            if k:
                bad += 1
                print(f"  {os.path.basename(f)}: {n} x {p} has {k} rows < {MIN_N}")
print("  none" if bad == 0 else f"  {bad} column(s) to review")

readme = os.path.join(dst, "README.txt")
if os.path.exists(readme):
    zpath = os.path.normpath(dst) + ".zip"
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted(glob.glob(os.path.join(dst, "*"))):
            z.write(f, os.path.join("Supplementary_Data", os.path.basename(f)))
    print(f"\nwritten: {zpath}")
else:
    print(f"\nPut README.txt in {dst} and run again to create the zip.")
