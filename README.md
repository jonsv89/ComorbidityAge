# Age reshapes the structure of comorbidity networks in primary care

Code for the analyses of Sánchez-Valle J *et al.*, "Age reshapes the structure of comorbidity networks in primary care" (Barcelona Supercomputing Center).

The study builds directed comorbidity networks from the primary care electronic health records of about 5.8 million individuals in Catalonia (SIDIAP, 2008–2018) in ten strata of age at the first recorded index diagnosis, and analyses how age changes the overlap between women and men, the recorded order of disease pairs, the role of diseases as initiators or sinks, disease modules and the intermediate diagnoses between two conditions.

An interactive portal with the age-stratified networks is available at https://disease-perception.bsc.es/ComorbidityAge/.

## Relation to ComorbidityDynamics

The matched exposed–unexposed design, the cohort file (`CaseControlStudy/cohort.rds`) and the matched sets of every pair (`matched/matched_complete_A_B.rds`) are produced by the pipeline of our previous study on this cohort, "Temporal dynamics of comorbidity detection in primary care":

https://github.com/jonsv89/ComorbidityDynamics

Run the matching steps of that repository (`01_build_pool_A.R` and `02_analyze_AB.R`) first. The non-stratified results of that pipeline (`Results/shrinkage_rr_events/` and `ComorbidityNetworks/RR_net_both_0_5.txt`) are also used here as the pooled reference.

## Data availability

SIDIAP data are not publicly available because of data protection regulations. Researchers can request access through the SIDIAP Scientific Committee (https://www.sidiap.org). Only aggregated results are shared.

## Running the code

All scripts are run from the project folder, i.e. the folder that contains the input and result files (`matched/`, `CaseControlStudy/`, `results_by_age_rr/`, `icd10_3char_labels.csv`, ...), for example:

```
Rscript ComorbidityAge/01_networks/04_shrinkage_by_age.R --valid_file ./rr_ct_by_age_events.csv.gz --out_dir ./results_by_age_rr/ --min_cases_event 10
```

The first lines of every script describe what it does and how to call it. Folders follow the order of the manuscript and scripts are numbered in the order in which they are run. Scripts marked *per pair* are run once for each pair listed by the preceding script (we used a job array on MareNostrum 5); the rest are run once. Results are written to `results_by_age_rr/`, `age_manuscript_figures_tables/` and the folders named in each script.

| Folder | Content | Manuscript |
|---|---|---|
| `01_networks` | Age-stratified relative risks (*per pair*: `02_compute_rr_by_age.R`), consolidation and adaptive shrinkage | Methods; all results |
| `02_sex_comparison` | Similarity of women's and men's networks, sex-exclusive diagnoses, Wald tests, segmented regression | Figure 1; Text S1; Fig S1; Tables S1–S3 |
| `03_cooccurrence_cmh` | Non-directional co-occurrence networks (Cochran–Mantel–Haenszel), overlap with the directional networks, degree-preserving null models | Text S2; Figs S2–S4; Tables S4–S6 |
| `04_order_reversals` | Candidate reversals, validation at three minimum-case thresholds, power grid, chapter enrichment, two-year washout | Figure 2; Text S3; Figs S5–S6; Tables S7–S11 |
| `05_initiators_sinks` | Weighted out-degree, PageRank and initiator/sink classification in the 30 networks | Figure 3; Table S12 |
| `06_attenuation_timing` | Attenuation and persistence by age, robustness, confounder models, follow-up windows; earlier recorded diagnosis (*per pair*: `12_timing_pair.R`, `25_timing_calibrated_pair.R`) | Texts S4–S5; Figs S7–S12; Tables S13–S21; Data 1–2 |
| `07_multilayer_modules` | Multilayer Infomap with relax-rate coupling, threshold scan, co-member stability, layer density | Figure 4; Text S6; Fig S13; Tables S22–S23; Data 3–5 |
| `08_intermediate_diagnoses` | Pooled and age-specific screens of intermediate diagnoses, negative controls, family size, Supplementary Data 7 | Figure 5; Text S7; Tables S24–S27; Data 6–8 |
| `09_figures` | Main figures and Supplementary Figures S5, S7 and S8 | Figures 1–5 |
| `10_utils` | Check of small cells (< 5 individuals) before sharing tables | — |

## Requirements

R (≥ 4.3) with `data.table`, `ashr`, `ggplot2`, `patchwork`, `ggrepel`, `scales`, `igraph`, `Matrix`, `cluster`, `segmented`, `changepoint`, `openxlsx`, `writexl` and `png`.

Python (≥ 3.9) with `pandas`, `numpy`, `scipy` and `infomap`.

## Citation

See `CITATION.cff`.

## License

GPL-3.0 (see `LICENSE`).

## Contact

Jon Sánchez-Valle, Barcelona Supercomputing Center.
