#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Reduces all_rr_shrunk_by_age.csv.gz to the rows needed for the persistence measure
# (combined population, conditional windows 1-2 to 4-5), with a significance flag per row
# (lfsr < 0.05, shrunk RR lower bound >= 1.01 and >= 10 exposed cases).
# Rows with a missing or non-positive shrunk RR are dropped.
# Usage: python 06_attenuation_timing/01_prefilter_conditional.py

import csv
import gzip
import sys

IN = sys.argv[1] if len(sys.argv) > 1 else "results_by_age_rr/all_rr_shrunk_by_age.csv.gz"
OUT = sys.argv[2] if len(sys.argv) > 2 else "results_by_age_rr/clock_cond_sig_total.csv.gz"
WINDOWS = {"1_2", "2_3", "3_4", "4_5"}


def num(x):
    try:
        return float(x)
    except ValueError:
        return None


counts = {0: 0, 1: 0}
with gzip.open(IN, "rt", newline="") as fin, gzip.open(OUT, "wt", newline="") as fout:
    reader = csv.DictReader(fin)
    writer = csv.writer(fout, lineterminator="\n")
    writer.writerow(["disease_a", "disease_b", "age_band", "window", "sig"])
    for r in reader:
        if r["population"] != "total" or r["window"] not in WINDOWS:
            continue
        rr = num(r["RR_shrunk"])
        if rr is None or rr <= 0:
            continue
        lfsr, low, cases = num(r["lfsr"]), num(r["CI_low_RR_shrunk"]), num(r["cases_event"])
        s = int(lfsr is not None and low is not None and cases is not None
                and lfsr < 0.05 and low >= 1.01 and cases >= 10)
        counts[s] += 1
        writer.writerow([r["disease_a"], r["disease_b"], r["age_band"], r["window"], s])

print(f"Done: {OUT}  (sig=1: {counts[1]}, sig=0: {counts[0]})")
