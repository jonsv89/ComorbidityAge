# 11_prediction: does age help to predict what comes next?

Two complementary exercises. The first uses patient-level records and is evaluated out of sample. The second uses only the networks.

## A. Next diagnosis, held-out individuals (scripts 01, 02 and 04)

**Question.** After a diagnosis A recorded at a given age, is the next diagnosis better predicted by a network estimated for that age than by a network pooled over all ages?

**Design.**
- Individuals are split at random into a training and a test half (`--train_frac 0.5`, `--seed 123`). Everything that is estimated uses the training half only.
- *Index points*: every first recorded diagnosis A of an individual, if it was recorded at least 5 years before the end of the study (no censoring of the 5-year follow-up). The age stratum k is the age at A, in ten-year strata.
- *Targets*: diagnoses first recorded in the 5 years after A. *Candidates*: the diagnoses not yet recorded on the date of A. The *next* diagnosis is the first one recorded after A.
- *Vocabulary*: diagnoses present in at least `--min_patients` training individuals.
- *Models* (probability of a new B in 5 years after A):

| | model |
|---|---|
| M0 | baseline probability of B, all ages |
| M1 | baseline probability of B in stratum k |
| M2 | pooled network, P(B given A) over all ages |
| M3 | pooled network scaled by the baseline of stratum k |
| M4 | age-specific network, P(B given A, k), shrunk towards M3 |
| M5 | diagnostic only, not a model: in-sample frequency of each diagnosis as a target among the scored test points of the stratum (it must be close to M1) |

  M4 against M2 asks whether conditioning on age helps. M4 against M3 asks whether it helps beyond the change of the baseline incidence with age, which is the stricter test. The shrinkage (`--shrink 20` pseudo-counts) makes M4 depart from M3 only where the stratum has evidence of its own.
- *Metrics* per index point: AUC of the targets against the other candidates; for the next diagnosis, hit at 10 and reciprocal rank. Summaries per stratum and overall, with a bootstrap over individuals (`--n_boot`) for the means and for the paired differences M4 − M2 and M4 − M3.

**Why not the published networks?** They were estimated with all individuals, including the test ones. Each age-specific edge rests on fewer individuals than the pooled one, so the leak would favour the age-specific model. Here both are estimated on the training half with the same estimator, so the only difference is the conditioning on age.

**Run (MareNostrum, from the project folder).**

```
Rscript 11_prediction/01_next_diagnosis_counts.R --cohort CaseControlStudy/cohort.rds --birth pop_birthdates.rds --out prediction_next_dx
Rscript 11_prediction/02_next_diagnosis_evaluation.R --out prediction_next_dx
```

Script 01 holds the events of one chunk of individuals (`--chunk`, 100,000 by default) and their pairs in memory; reduce `--chunk` if memory is short. Script 02 scores up to `--max_points` index points per stratum (20,000 by default) in a single R process.

**Test without data.** `00_make_synthetic_cohort.R` writes a small synthetic cohort with the same structure; `--links` and `--strength` control how many associations change with age and how strongly.

**Outputs.** `next_dx_results.csv` (stratum, kind, metric, model, mean and 95% interval), `next_dx_auc_models.png`, `next_dx_auc_differences.png`. Script 02 stops with an error if an aggregated metric leaves [0, 1], and prints checks (brute-force AUC on random points, a few example points without identifiers).

`04_plot_next_dx.R` draws hit at 10 by model and the differences in hit at 10 and MRR from `next_dx_results.csv` alone (aggregated results, it can be run on any computer):

```
Rscript 11_prediction/04_plot_next_dx.R --results next_dx_results.csv --out next_dx_figure.png
```

The files `test_events.rds`, `split.rds` and `train_counts.rds` written by script 01 contain individual-level events or identifiers and must stay on the computer where the data live.

**Limits.**
- First recorded diagnoses in 2008-2018 include prevalent diseases; the date is the first record, not the onset.
- Follow-up is not censored for individuals who leave the database or die during the 5 years.
- The index diagnosis is the only predictor; the full history, sex and medications are not used.
- The estimator is a count-based probability, not the matched exposed-unexposed relative risk of the networks. It is used for both the age-specific and the pooled model.

## B. Layer to layer, networks only (script 03_layer_to_layer_prediction.py)

**Question.** Can the network of one age stratum predict the network of another, and how fast does that predictability fall with the age gap?

**Design.** For each population, the directed network of a stratum is a matrix of log shrunk relative risks (0 where the pair is not significant). The network of a source stratum is the score used to rank all ordered pairs of diseases that have at least one significant link in both the source and the target stratum; the positives are the pairs significant in the target.
- `layer`: log RR in the source stratum.
- `pooled`: mean log RR over all strata except the target (a pooled network that has not seen the target), for the stratum immediately before the target.
- `degree`: out-degree of a times in-degree of b in the source (preferential attachment).
- `layer_tb`: the `layer` score with the pairs that tie (most pairs have log RR 0 in the source) ordered by the `degree` score. `layer` is penalised by its ties, so `layer_tb` is the fair comparison with `degree`: it asks whether the edges of the source stratum add anything to the degrees.
- Metrics: AUC, average precision, and the Spearman correlation of log RR between source and target among pairs significant in both.
- By gap: mean over targets of the AUC of the layer score (and of `layer_tb` and `degree`), for source minus target from −9 to +9 strata. Different gaps are averaged over different sets of targets; the file by transition has the unaveraged values.

**Run.**

```
python 11_prediction/03_layer_to_layer_prediction.py --edges multilayer_modules/edges_0_5.csv.gz --out prediction_layers
```

**Limits.** A pair absent from a stratum is either not associated or not detectable there; strata with fewer individuals have fewer significant pairs, so part of the predictability reflects detection power (`n_pos` and `prevalence` are in the output). Only the window up to five years is used.
