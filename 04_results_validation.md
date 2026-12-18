# Stages 4–5: Biodegradation results and validation

**Project:** Degradation kinetics of radical ring-opening polyesters (AGRIPOLYS, project 3)
**Author:** Sena Çakıcı
**Status:**
- Biodegradation part complete.
- Chemical hydrolysis and the comparison of the two tests are in `05_hydrolysis_and_comparison.md`.
- Stages 6–8 wait for approval.

**Where the numbers come from.**

| Script | Writes |
|---|---|
| `run_biodegradation.py` | b1–b5 tables |
| `run_replicate_checks.py` | c1–c5 tables |
| `run_biodegradation_s15.py` | s15 tables |
| `tests/check_fitting.py` and `tests/check_series_correlation.py` | `results/validation/` |

All tables except the validation files are written to `results/biodegradation/`. The method and its decision rules were written before any fit (`03_method.md`). Changes made after seeing the data are listed in its last section, "Deviations from this plan".

**Every rate constant in this file is apparent.** It describes the shape of a CO₂ (oxygen-demand) curve. It is not a rate constant of enzymatic ester cleavage.

**Data check against the PDF.**
- All 47 mean ± SD pairs of Table 2 match the typeset PDF (`data/digitised/table2_pdf_check.csv`).
- The PCL row of Table 1 is confirmed as Mn 22 kg mol⁻¹, Đ 1.5.

## 1. Time to reach 60 % (model-free)

Results per biological replicate. The first value in each cell uses Table 2 only. The value in brackets also uses the Fig. S15 readings at days 7, 14, 21 and 42, and at days 112 and 140 where Table 2 has no value (`b1_time_to_60.csv`, `s15_onset_t60_concavity.csv`).

| Inoculum | PCL | PMDO-DB 10 % | PMDO-DB 18 % | PMe-MDO |
|---|---|---|---|---|
| River water, rep. 1 | 28–56 d* (42–56) | ≤ 28 d* (21–28) | 28–56 d (28–42) | not reached by 196 d (50 %) |
| River water, rep. 2 | 28–56 d* (42–56) | 28–56 d (42–56) | 84–112 d* | 84–140 d* |
| Activated sludge, rep. 1 | 28–56 d (42–56) | 28–56 d* (42–56) | 56–84 d* | not reached by 196 d (53 %) |
| Activated sludge, rep. 2 | 56–84 d* | 56–84 d* | 84–112 d* | not reached by 84 d (32 %) |

\* The mean is at or above 60 %, but the mean minus the bottle SD is below 60 %. These crossings are uncertain.

- **Where the level was not reached, no time is estimated.** In three of four PMe-MDO series the 60 % level was not reached by the last measurement.
- **One borderline series.** PMe-MDO river replicate 2 reached exactly 60 % (± 8) only at day 140.
- **Only one series passes within 28 days.** PMDO-DB 10 % in river water, replicate 1 (60 % between days 21 and 28).
- **Fig. S15 narrows the intervals but does not move any series past 60 % earlier than day 21.**

## 2. Differences between biological replicates

Per-day summary (`b2_replicate_by_day.csv`):

| Day | Pairs | Median difference (points) | Largest | Pooled between-replicate SD | Median bottle SD |
|---|---|---|---|---|---|
| 28 | 8 | 16.0 | 35 | 12.7 | 9.0 |
| 56 | 8 | 5.5 | 32 | 9.0 | 7.5 |
| 84 | 3 | 4.0 | 4 | 2.3 | 9.0 |

- **Biological replicates differ more than bottles.** At day 28 the two biological replicates are further apart than the bottles within one replicate.
- **The spread depends on the polymer** (`c5_between_replicate_sd_by_polymer.csv`). Between-replicate SD over the four inoculum × day pairs:

  | Polymer | Between-replicate SD (points) |
  |---|---|
  | PCL | 7.0 |
  | PMDO-DB 10 % | 9.3 |
  | PMDO-DB 18 % | 18.6 |
  | PMe-MDO | 1.7 |

  Any single pooled SD is therefore too wide for PMe-MDO and too narrow for PMDO-DB 18 %.

## 3. Structure contrasts (model-free)

Days 28 and 56 have both replicates for all eight groups.
- **Intervals:** 95 %, using the between-replicate SD pooled over those groups (df = 8).
- **Multiplicity:** Holm adjustment over all 16 contrasts (`b3_structure_contrasts.csv`).
- **Independence:** Section 8 checks how much these results depend on treating replicates as independent.

| Day | Inoculum | PMe-MDO − PCL | PMDO-DB 10 % − PCL | PMDO-DB 18 % − PCL | DB 18 % − DB 10 % |
|---|---|---|---|---|---|
| 28 | River | −25.5 [−54.9, 3.9] | +26.0 [−3.4, 55.4] | +12.0 [−17.4, 41.4] | −14.0 [−43.4, 15.4] |
| 28 | Sludge | −21.0 [−50.4, 8.4] | +2.5 [−26.9, 31.9] | −2.0 [−31.4, 27.4] | −4.5 [−33.9, 24.9] |
| 56 | River | **−51.0 [−71.6, −30.4]**, Holm p = 0.007 | +3.5 [−17.1, 24.1] | −10.5 [−31.1, 10.1] | −14.0 [−34.6, 6.6] |
| 56 | Sludge | **−37.5 [−58.1, −16.9]**, Holm p = 0.046 | −0.5 [−21.1, 20.1] | −11.5 [−32.1, 9.1] | −11.0 [−31.6, 9.6] |

- **Side group.** By day 56, PMe-MDO had biodegraded 38–51 percentage points less than PCL in both inocula. This is the only contrast that survives the multiplicity correction.
- **Branching.** No branching contrast can be told apart from replicate scatter. The intervals span about ±21 points at day 56 and ±29 at day 28. Effects smaller than roughly 20 points cannot be detected with two replicates.

## 4. Is the shared-plateau first-order model supported?

The rules were set in advance (`b4_support_tests.csv`, `b4_lack_of_fit.csv`, `b4_plateau_approached.csv`):

| Test | River water | Activated sludge |
|---|---|---|
| S1: plateau D_max and its 95 % profile interval | 67.3 % [54.3, 96.6]: **pass** | 87.8 % [65.1, 165.3]: **fail** |
| S2: lack-of-fit F test (pure error from replicates) | F = 0.94, p = 0.53: pass | F = 0.82, p = 0.62: pass |
| S3: every polymer reaches within 10 points of D_max | 4 of 4: pass | 0 of 4: fail |

**Decision.**
- **Joint model: fails S1** because of the sludge plateau. The fitted sludge plateau lies above every measured sludge value (maximum 64 %), and its upper limit exceeds 100 %.
- **Sludge: no rate constants reported.**
- **River water: reported as an exploratory (post hoc) analysis.** Taken alone, the river-water part meets S1–S3. This per-inoculum reading of the rule was decided after seeing the data. The user approved reporting it as exploratory.

**What the residuals show** (`figures/validation/figS1_biodegradation_fit_diagnostics.png`):
- **Sludge: slow start.** At day 28 the residuals are negative for all four polymers (−2.6 to −6.9 points as group means) and positive at day 56. A first-order curve cannot follow a slow start. This is the likely reason the fitted sludge plateau runs away. Fig. S15 confirms the slow start directly (Section 10).
- **River PMe-MDO: late acceleration.** Replicate 2 sits 21 points above the curve at day 140 (60 % against 39 %). The curve speeds up after day 84.
- **Low test power.** The lack-of-fit test flags neither pattern. With a pure-error SD of 8–12 points, its power is low. Its p-value also assumes independent points, which Section 8 questions.

## 5. River-water apparent rate constants (first-order, exploratory)

Parameters and ratios (`b5_river_parameters.csv`, `b5_river_rate_constants.csv`):

| Parameter | Estimate | 95 % profile interval |
|---|---|---|
| D_max (% ThOD) | 67.3 | 54.3–96.6 |
| apparent k, PCL (day⁻¹) | 0.027 | 0.014–0.057 |
| apparent k ratio, PMDO-DB 10 % / PCL | 2.1 | 0.94 to unbounded |
| apparent k ratio, PMDO-DB 18 % / PCL | 0.98 | 0.48–2.4 |
| apparent k ratio, PMe-MDO / PCL | **0.22** | **0.11–0.43** (too narrow: see Section 8) |

- **Half-time of the approach to the plateau (ln 2 / k):** PCL 26 d, PMDO-DB 10 % 12 d, PMDO-DB 18 % 26 d, PMe-MDO 114 d.
- **No upper limit for PMDO-DB 10 %.** Both of its sampled days are already near the plateau, so the data give only a lower bound on how fast it is.

**Sensitivity of the ratios** (`b5_river_sensitivity.csv`):

| Variant | PMDO-DB 10 % / PCL | PMDO-DB 18 % / PCL | PMe-MDO / PCL |
|---|---|---|---|
| Primary (unweighted) | 2.15 | 0.98 | 0.22 |
| Weighted, 1/max(SD, 3)² | 1.48 | 1.44 | 0.14 |
| Leave one replicate out (8 refits), range | 1.55–3.18 | 0.58–2.36 | 0.19–0.26 |
| D_max fixed at 60 / 70 / 80 / 100 % | 2.73 / 2.01 / 1.66 / 1.35 | 1.09 / 0.94 / 0.86 / 0.78 | 0.21 / 0.23 / 0.24 / 0.25 |

**Apparent k fitted per replicate,** with D_max fixed at 67.3 % (`b5_river_per_replicate_k.csv`):

| Polymer | Replicate 1 (day⁻¹) | Replicate 2 (day⁻¹) | Ratio |
|---|---|---|---|
| PCL | 0.0272 | 0.0272 | 1.0 |
| PMDO-DB 10 % | 0.090 | 0.044 | 2.1 |
| PMDO-DB 18 % | 0.071 | 0.016 | 4.4 |
| PMe-MDO | 0.0053 | 0.0070 | 1.3 |

**Reading.**
- **Side group: robust.** Every variant puts PMe-MDO at 0.14–0.26 times the PCL rate, i.e. 4- to 7-fold slower biodegradation in river water. Its curve starts slowly and speeds up after day 84, so this k is an average over a curve whose shape is not first-order.
- **Branching: cannot be resolved.** The PMDO ratios change by a factor of 2 to 4 depending on which replicate is left out. For PMDO-DB 18 % alone, the two replicates differ 4.4-fold in k, more than any branching effect these data could show.

**Activated sludge, conditional only** (`b5_sludge_conditional_on_assumed_plateau.csv`). This is not a result, because the data do not fix the sludge plateau. If a plateau between 60 and 100 % is assumed:
- the PMe-MDO/PCL ratio lies between 0.27 and 0.32;
- the PMDO ratios lie between 0.78 and 1.05.

The side-group direction therefore does not depend on the unmeasured plateau. No sludge rate or plateau is claimed.

## 6. Validation

**Code checks on simulated curves** with known parameters and the Table 2 sampling design (`code_checks.json`). These test the code, not the data.
- **Noise-free recovery.** Largest relative error in k: 7 × 10⁻¹⁶. Largest error in D_max: 7 × 10⁻¹⁵ points.
- **Coverage of the 95 % profile interval** for the PMe-MDO/PCL ratio, with independent noise of SD 10 points (200 simulations): 0.96 against the nominal 0.95.
- **False-positive rate of the lack-of-fit test** under the true model (200 simulations): 0.075 against the nominal 0.05 (Monte Carlo SE ≈ 0.015). The test is slightly liberal, so a pass is not over-generous.
- **Hydrolysis fits** recover known k′ (relative error 3 × 10⁻⁹) and the plateau parameters exactly.
- **The time-to-level function** gives the expected interval on a hand-made series.

**Coverage when the points of one replicate series are correlated** (`series_correlation_coverage.json`; method in Section 8). Each simulated replicate series gets its own random shift in log k (between-series SD σ_b). Point noise SD is 6, with 200 simulations per setting.

| σ_b (log k) | Coverage of the nominal 95 % interval |
|---|---|
| 0 | 0.93 |
| 0.3 | 0.79 |
| 0.6 | 0.67 |

**Digitisation checks.**
- Fig. 6 and Fig. S15: Section 10 here and `05_hydrolysis_and_comparison.md`, Section 1.
- Overlay of the points found on the original figures: `figures/validation/figS2_digitisation_check.png`.

**Reproducibility.** None of the analysis scripts uses random numbers; the simulation checks use fixed seeds. The whole pipeline was re-run from the raw CSVs and PDFs in a clean copy of the project. Every result table matched byte for byte (see `README.md` for the order).

## 7. Comparison with Mousa et al. 2023

| Statement in the paper | This analysis |
|---|---|
| The methyl side group (PMe-MDO) significantly reduces biodegradability | **Agrees, and quantified.** 38–51 points less than PCL at day 56. Every PMe-MDO replicate lies below every PCL replicate at every shared day (Section 8). River apparent-k ratio 0.22: pooled-fit interval 0.11–0.43, replicate-level interval 0.12–0.41 or 0.04–1.16 (Section 8). 60 % not reached by day 196 in one replicate per inoculum. |
| Branching has less obvious effects | **Agrees.** No branching contrast can be told apart from replicate scatter. The river k ratios for PMDO-DB 10 % and 18 % include 1. |
| River water: both PMDO samples reach 60 % at "around 28 days"; the second river replicates reach it after 56 (DB 10 %) and 112 days (DB 18 %). Sludge: 60 % at day 56 (DB 10 %) and day 84 (DB 18 %). PCL exceeds 60 % at day 56–84 | **Agrees.** With Fig. S15: river PMDO-DB 10 % rep. 1 21–28 d and rep. 2 42–56 d; PMDO-DB 18 % rep. 1 28–42 d and rep. 2 84–112 d; sludge DB 10 % rep. 1 42–56 d, DB 18 % rep. 1 56–84 d; PCL 42–56 d. The Fig. S15 readings narrow the intervals the paper gives (Section 1). |
| PMDO-DB 18 % in sludge: last day 112 (Table 2) against 84 (text) | **Resolved.** The text's day 84 refers to replicate 1 (Fig. S15). |
| Chemical hydrolysis | See `05_hydrolysis_and_comparison.md`. |

## 8. Are the biological replicates independent, and are the tests appropriate?

**What the paper says.** Two biological replicates, each run in three bottles. Fig. S15 draws replicate 1 as a solid line and replicate 2 as a dashed line. The paper does not say whether the two replicates were separate runs, separate inoculum batches, or both.

**Units of replication in this analysis.**

| Unit | Treated as | Why |
|---|---|---|
| Biological replicate | Unit of replication | Each has its own inoculum batch |
| Bottles within a replicate | Technical repeats | They share the inoculum; their SD is the bottle SD in Table 2 |
| Time points within one series | Not independent | Repeated readings of the same bottles and the same inoculum batch |

**Is there a run effect?** If replicate 1 of every polymer came from one run and replicate 2 from another, a run effect would show up as a consistent sign of rep. 1 − rep. 2. Two-way ANOVA (polymer × replicate) per inoculum and day (`c1_run_effect_anova.csv`):
- p for the run effect is 0.27–0.80;
- the signs of rep. 1 − rep. 2 are mixed (river day 28: −1, +15, +35, −2).

No consistent run effect is visible. With two replicates, this check has little power.

**The contrasts, if replicates are treated as paired runs** (blocked by replicate, df 12, SD 10.9; `c2_contrasts_if_replicates_are_runs.csv`):

| Contrast at day 56 | Holm p |
|---|---|
| PMe-MDO − PCL, river water | 0.009 |
| PMe-MDO − PCL, activated sludge | 0.075 (borderline) |

No branching contrast comes near significance in either analysis.

**Replicate-level check that does not pool time points** (`c4_sign_consistency_PMeMDO_vs_PCL.csv`). At every shared day in both inocula, both PMe-MDO replicates lie below both PCL replicates. The smallest gap is 11–50 points. This uses no distributional assumption. Its weakness is that with two replicates per polymer it rests on only four series.

**Replicate-level ratio** (`c3_replicate_level_ratio_PMeMDO_PCL.csv`). The PMe-MDO/PCL ratio of apparent k is computed from per-replicate fits, then on the log scale with a t interval:

| Variance used | Ratio | 95 % interval | p |
|---|---|---|---|
| Pooled over 4 polymers (df 4) | 0.22 | 0.04–1.16 | 0.065 |
| PCL and PMe-MDO only (df 2) | 0.22 | 0.12–0.41 | 0.009 |

The two variances differ because PMDO-DB 18 % replicates disagree strongly while PCL and PMe-MDO replicates agree closely (Section 2).

**What this means for the pooled fit.**
- **The intervals are approximate.** The profile intervals of Section 5 and the lack-of-fit test treat all points as independent, but points of one series share an inoculum batch.
- **How much too narrow they may be.** From the per-replicate fits, the spread of log k between replicates is about 0.14 (PCL, PMe-MDO) to 0.59 (pooled over all four polymers). The simulation in Section 6 shows that at σ_b of 0.3–0.6 the nominal 95 % interval covers the true ratio only 67–79 % of the time.
- **Conclusion.** The pooled-fit interval for PMe-MDO/PCL (0.11–0.43) is probably too narrow. The replicate-level interval is the more defensible statement of uncertainty: 0.12–0.41 if PCL and PMe-MDO replicates are as consistent as they look, 0.04–1.16 if they are as variable as the PMDOs. The direction (PMe-MDO slower) is supported by every analysis. Its size is uncertain by about a factor of 3.

## 9. Fig. S15: digitisation

- **Source.** Fig. S15 (ESI) is a bitmap with two panels: A, river water; B, activated sludge.
- **Calibration.** On the axis ticks. Residuals below 0.18 day and 0.12 %.
- **Curve identification.** Curves were found by colour masks for each polymer and assigned to replicates by line style. The assignment is written down in `data/digitised/s15_curve_identification.csv`.
- **Sampling days.** Days 7, 14, 21, 28, 42, 56, 84, 112, 140 and 196 were inferred from the curve vertices.
- **Check against Table 2.** At the 43 points that Table 2 also reports, the median absolute difference is 0.3 points (`s15_readout_vs_table2.csv`). The four large differences (20.4, 6.3, 4.9 and 4.0 points) are places where one curve hides another or a dash gap falls on the point, so the reading belongs to another curve. Those readings are not used.
- **Overlapping curves.** Where the two PCL river-water curves lie on top of each other (days 7–42), one reading serves both replicates.
- **Points not in Table 2.** Fig. S15 shows a river-water PCL replicate continuing past day 56, to about 68 % near day 84, where Table 2 gives "n.a.". This is noted and not used in any fit.

## 10. Early shape of the curves (Fig. S15, model-free)

`s15_onset_t60_concavity.csv` and `s15_river_early_residuals.csv`.

**The test.** A curve that rises like first-order kinetics (concave, through the origin) has D(t)/t that never increases. So:
- D14/D28 below 0.5 means the curve sped up between day 14 and day 28;
- an increase of D/t between two sampling days, beyond the reading error, flags acceleration.

The test counts an increase only if it exceeds 2 points for S15 readings, or max(2, SD/√3) for Table 2 values.

**Flagged series.**

| Series | Days 0–28 | Acceleration flagged |
|---|---|---|
| PCL, river water, both replicates | 4 %, 7 %, 28–29 % at days 7, 14, 28 (D14/D28 = 0.23–0.24) | days 14 → 21 |
| PCL, sludge, rep. 1 | D14/D28 = 0.28 | days 14 → 21 |
| PCL, sludge, rep. 2 | D14/D28 = 0.14 | days 28 → 42 |
| PMDO-DB 18 %, river water, rep. 2 | D14/D28 = 0.18 | — |
| PMe-MDO, sludge | 1–6 % until day 28 | days 28 → 56 (rep. 2); rep. 1 D14/D28 = 0.22 |
| PMDO-DB 10 % sludge rep. 2, PMDO-DB 18 % sludge rep. 1 | — | days 28 → 42 |

**Series without a lag.** In river water, PMDO-DB 10 % rep. 2 reaches 15 % by day 7 and PMDO-DB 18 % rep. 1 reaches 38 % by day 14. PMDO-DB 10 % rep. 1 has no readable point before day 21, because another curve hides it, but it already stands at 54 % on day 21.

**The river-water first-order fit misses the start.** The PCL residuals are −8 to −15 points at days 7–21 and +5 at day 42. For PMe-MDO they are −1 to −9 points.

**Reading.**
- **PCL starts slowly in every series.** It has a lag of about two weeks, which first-order kinetics cannot describe.
- **PMe-MDO stays near 1–6 % for about a month in both inocula** before it starts to rise.
- **The early behaviour of the PMDOs varies between replicates.**

**Limits.**
- No lag time is estimated, and no lag model is fitted. The brief asks for no new complex models, and two replicates with 6–10 points each would not determine a lag model.
- The apparent k of Section 5 therefore averages over a slow start and a faster middle phase.

## 11. Claims this analysis does not make

- No sludge rate constants or plateaus.
- No time to 60 % for series that did not reach it.
- No branching effect.
- No lag-phase estimate or lag model.
- No rate constant for enzymatic ester cleavage: every k is apparent.
- No link between the biodegradation rate and the chemical hydrolysis rate beyond a qualitative comparison of rankings (`05_hydrolysis_and_comparison.md`).
- No soil or field lifetime.
- No release or diffusion behaviour.
