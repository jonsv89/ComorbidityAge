#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Masks small cells in Supplementary Data 7 before sharing it.
# For each row, the number of individuals with the intermediate diagnosis D in each group is recovered
# as n_g x pct_g. If either is < 5, the columns from which that number could be recomputed are removed
# (pct_g1, pct_g2, specific_enrichment, p_value, fdr, excess_over_background_median) and
# small_count_masked is set to TRUE. Percentages are rounded to 4 decimals.
# Usage: python 08_intermediate_diagnoses/14_mask_small_cells.py Supplementary_Data_7.csv.gz Supplementary_Data_7_shareable.csv.gz

import sys
import pandas as pd

src, dst = sys.argv[1], sys.argv[2]
d = pd.read_csv(src)

x1 = (d.n_g1 * d.pct_g1).round()
x2 = (d.n_g2 * d.pct_g2).round()
small = (x1 < 5) | (x2 < 5)

mask_cols = [c for c in ["pct_g1", "pct_g2", "specific_enrichment", "p_value", "fdr",
                         "excess_over_background_median"] if c in d.columns]
d["small_count_masked"] = small
d.loc[small, mask_cols] = pd.NA
for c in ["pct_g1", "pct_g2"]:
    d[c] = d[c].round(4)

d.to_csv(dst, index=False)
print(f"rows: {len(d)} | masked (< 5 individuals in a group): {int(small.sum())} ({100*small.mean():.1f}%)")
print(f"group 1 < 5: {int((x1 < 5).sum())} | group 2 < 5: {int((x2 < 5).sum())}")
print(f"written: {dst}")
