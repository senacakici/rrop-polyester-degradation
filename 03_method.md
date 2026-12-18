# Stage 3: Method

**Project:** Degradation kinetics of radical ring-opening polyesters (AGRIPOLYS, project 3)
**Author:** Sena Çakıcı
**Status:** written before any model was fitted. The decision rules below were fixed in advance and are applied as stated in Stages 4–5.

## Principles

- **Two separate processes.** Chemical hydrolysis and biodegradation are analysed separately and never put into one model.
  - The hydrolysis test is base-catalysed ester cleavage of dissolved polymer in THF/methanol, over minutes to hours.
  - The OECD 301D test measures microbial oxygen consumption by a solid polymer dispersed in water, over weeks to months.
  - Their rate constants have different units and different meanings, so the two tests are compared only by the order in which they rank the polymers.
- **No diffusion, release or machine-learning component.** The data do not support any (Stage 2).
- **Model-free results come first.** A kinetic model is reported only if it passes the support tests below.
- **No exact figure for anything unmeasured.**
  - A level that was not reached is reported as "not reached by day X".
  - A plateau that was not observed is not reported as a result.

## Data

- **Biodegradation:** Table 2 of Mousa et al. 2023. This covers 4 polymers × 2 inocula × 2 biological replicates, giving 16 series and 47 points. Each point is the mean ± SD of 3 bottles.
  - Day 0 is fixed at 0 % by the model (start of test) and is not a data point.
  - The values must still be checked against the PDF.
- **Hydrolysis:** degree of hydrolysis at 10 min, 30 min and 5 h from Fig. 6. This needs the PDF and is not yet available.
- **Optional:** the full biodegradation curves (ESI Fig. S15), as a check on Table 2 and for extra time points. This also needs the PDF.

## Biodegradation

**B1. Time to 60 % (model-free, primary).**
- **If the level is reached:** for each replicate series the time is reported as an interval, from the last sampling day below 60 % to the first day at or above 60 %.
- **If it is not reached:** the result is "not reached by day X", with the last value. No interpolation or extrapolation is used.
- **Flag:** where a mean is at or above 60 % but the mean minus the bottle SD is below 60 %, the crossing is flagged as uncertain.

**B2. Replicate variability.**
- At every day measured in both biological replicates, the absolute difference between the two replicates is reported.
- A pooled between-replicate SD is calculated per day as s² = mean of (difference² / 2). It is compared with the typical within-replicate (bottle) SD.

**B3. Structure contrasts (model-free).** These are computed at days 28 and 56, the only days measured in both replicates of all eight polymer × inoculum groups.

- **Contrasts per inoculum and day** (mean of the two replicates):
  - PMe-MDO − PCL (side group)
  - PMDO-DB 10 % − PCL (branched PMDO against linear PCL)
  - PMDO-DB 18 % − PCL
  - PMDO-DB 18 % − PMDO-DB 10 % (more branching)
- **95 % CI:** difference ± t(0.975, df) × s_day, where:
  - s_day is the between-replicate SD pooled over the 8 groups (df = 8);
  - for a difference of two 2-replicate means, the standard error equals s_day.
- **Multiplicity:** Holm adjustment over all 16 contrasts.
- **Caveat:** variance is pooled across polymers. PMe-MDO replicates agree more closely than the others, so its intervals are conservative.

**B4. First-order model and its support tests.**

The model is D(t) = D_max,i (1 − e^(−k_g t)). It has one plateau D_max per inoculum i (2 parameters) and one rate constant k_g per polymer × inoculum group (8 parameters). Both replicates share k_g. It is fitted by unweighted least squares to all 47 points.

The model is called **supported** only if all three of these hold:

- **S1. Plateau determined by the data.** The 95 % profile-likelihood interval of each D_max is finite and lies between 40 % and 100 %.
- **S2. No lack of fit beyond replicate noise.** Apply the classical lack-of-fit F test: residual variation is split into pure error (replicates at the same group and day; 19 df) and lack of fit (cell means around the model; 18 df). The test requires p > 0.05. A significant result would mean that the first-order shape, or the shared plateau, does not describe the curves, for example because of a lag phase.
- **S3. Plateau observed.** A group's rate constant is interpreted only if its data reach the plateau region, meaning at least one point within 10 points of the fitted D_max.
  - Groups that never approach the plateau (expected: PMe-MDO) are still fitted.
  - Their k is reported only together with a sensitivity range for D_max fixed at 60, 70, 80 and 100 %.
  - Their plateau is not claimed.

If S1 or S2 fails, no rate constants are reported and B1–B3 stand alone.

**B5. Uncertainty (only if the model is supported).**
- **Profile-likelihood 95 % intervals** for every parameter. The threshold is SS ≤ SS_min (1 + F(0.95; 1, n − p)/(n − p)).
- **Ratios against PCL.** The model is re-parameterised so that each polymer's k is a ratio r_g = k_g / k_PCL within its inoculum, and each log r_g is profiled directly.
- **An unbounded upper limit is reported as a lower bound only.** This is expected where both sampled days are already near the plateau.
- **Replicate variability of k.** Fitted separately for each replicate series, with D_max fixed at the pooled estimate.
- **Sensitivity checks:**
  - weighted fit with weights 1/max(SD, 3)², where the floor stops SDs of 1 point from dominating;
  - leave-one-replicate-out refits;
  - D_max per inoculum against one shared D_max.

## Chemical hydrolysis

**H1. Digitising.**
- If Fig. 6 is vector graphics in the PDF, the marker positions are read from the drawing commands. This is exact up to rounding.
- Otherwise they are read from the bitmap after calibrating each axis on two tick labels.
- Either way the figure is digitised twice, the difference is reported as digitising error, and the results are checked against any values quoted in the text.

**H2. Pseudo-first-order fit.** X(t) = 1 − e^(−k′t), with one apparent rate constant k′ per polymer (min⁻¹). It is fitted by least squares on the three points. The interval for k′ comes from profile likelihood and is widened for digitising error.

**H3. Plateau variant, as a sensitivity check only.** X(t) = X_eq(1 − e^(−k′t)) has 1 degree of freedom. It is reported only if X_eq is clearly below 1, as a sign of equilibrium or incomplete reaction.

**H4. Chemistry check.** Do the degrees of hydrolysis exceed the about 10 % that saponification alone could reach (KOH per ester ≈ 0.10)? If yes, methanolysis dominates, as the methyl ester signal suggests.

**H5. Structure contrasts.**
- k′ ratios against PCL for PMe-MDO and for each PMDO sample.
- The relation of k′ to degree of branching is described, with no regression, because only a few samples exist and they are confounded with Mn, Đ and crystallinity.

## Comparison with the paper

The results are set against the authors' own statements in Mousa et al. 2023:

- the methyl side group markedly slows both hydrolysis and biodegradation;
- branching has a smaller effect;
- the individual pass and fail outcomes at the 60 % level.

Any difference is reported, not reconciled.

## Validation of the code

- The fitting functions are run on simulated curves with known parameters, and must recover them.
- These simulations test the code only and are never reported as results.
- The script runs from a clean folder and gives identical numbers.

## Deviations from this plan (added after the analysis, 18 Dec 2026)

Everything above was written before any fit. The changes below were made afterwards. Each is listed with its reason, so that a reader can judge which results are confirmatory and which are exploratory.

1. **River water reported on its own (exploratory).**
   - *Plan:* the joint model is accepted or rejected as a whole by S1–S3.
   - *What happened:* the sludge plateau failed S1, so the joint model failed.
   - *Change:* the river-water part, which passes S1–S3 on its own, is reported as an exploratory analysis. This was approved by the user. No sludge rate constants are reported.
2. **Fig. S15 digitised as well as Fig. 6.**
   - *What was added:* readings at days 7, 14, 21 and 42, which Table 2 lacks.
   - *How they are used:* to narrow the time-to-60 % intervals and to test the early curve shape. They are not used in any fit.
   - *Curve identification:* written down in `data/digitised/s15_curve_identification.csv` before the readings were compared with Table 2.
3. **Early-shape test** (`run_biodegradation_s15.py`).
   - *What it does:* a model-free check that D(t)/t does not increase, which must hold for any concave curve through the origin.
   - *Why it was added:* the sludge residuals at day 28 suggested a slow start. No lag model is fitted.
4. **Replicate-independence checks** (`run_replicate_checks.py`, `tests/check_series_correlation.py`), added at the user's request.
   - a two-way ANOVA for a run effect;
   - contrasts blocked by replicate;
   - a replicate-level ratio with a t interval;
   - a sign-consistency check;
   - between-replicate SD by polymer;
   - a coverage simulation with correlated series.
5. **Degree-of-hydrolysis definition checked against the raw NMR spectra** (`run_nmr_check.py`, `src/degkin/jcamp.py`).
   - *Why:* the ESI deposits the JCAMP-DX spectra behind Fig. S13 and S14.
   - *What it showed:* the deposited spectra reproduce Fig. 6 only when the 3.6 ppm signal is counted as HOCH₂ + OCH₃ (5 H per cleaved ester).
   - *Consequence:* the PMe-MDO/PCL ratio from both readings of the formula is reported as a sensitivity range.
6. **Point-wise apparent hydrolysis rate constants added** (k′(t) = −ln(1 − X)/t).
   - *Why:* the single-k′ model (H2) misfits in a systematic way.
   - *What is used:* the ratios to PCL at 10–30 min, where they do not depend on time, rather than the H2 ratios alone.
7. **H3 not used.** It has one degree of freedom and its X_eq simply follows the 5-h point.
8. **Ranking comparison between the two tests added** (Kendall τ, descriptive only), at the user's request.
9. **Wording.** Every rate constant is called *apparent*. None is presented as an ester-cleavage rate constant.
