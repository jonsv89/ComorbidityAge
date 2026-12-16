#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Checks a folder of tables (csv / csv.gz) for counts < 5 before sharing them.
# Looks for count-like columns (n_..., cases, events, count, exposed, patients, individuals) and for
# n_gX x pct_gX products, and reports the minimum and the number of rows < 5. Files are not modified.
# Usage: python 10_utils/check_small_cells.py "Supplementary Data"

import glob
import os
import re
import sys

import pandas as pd

root = sys.argv[1]
files = sorted(glob.glob(os.path.join(root, "*.csv")) + glob.glob(os.path.join(root, "*.csv.gz")))
pat = re.compile(r"(^n_|_n$|^n$|case|event|count|exposed|patients|individuals)", re.I)

for f in files:
    try:
        d = pd.read_csv(f)
    except Exception as e:
        print(f"{os.path.basename(f)}: could not be read ({e})")
        continue
    print(f"\n== {os.path.basename(f)}  ({len(d)} rows)")
    rows = []
    for c in d.columns:
        if pat.search(c) and pd.api.types.is_numeric_dtype(d[c]):
            rows.append((c, d[c].min(), int((d[c] < 5).sum())))
    for g in ("g1", "g2"):
        n, p = f"n_{g}", f"pct_{g}"
        if n in d.columns and p in d.columns:
            x = (d[n] * d[p]).round()
            rows.append((f"{n} x {p}", x.min(), int((x < 5).sum())))
    if not rows:
        print("  (no count columns found)")
    for c, m, k in rows:
        flag = "  <-- CHECK" if k > 0 else ""
        print(f"  {c:35s} min {m:>10}   rows < 5: {k}{flag}")
