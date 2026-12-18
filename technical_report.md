---
title: "Quantitative Modeling of Chemical Hydrolysis and Biodegradation in Radical Ring-Opening Polymerized Polyesters"
---

Sena Çakıcı · computational project for the AGRIPOLYS doctoral position, KTH · December 2026 ·
[github.com/senacakici/rrop-polyester-degradation](https://github.com/senacakici/rrop-polyester-degradation)

## Summary

Mousa, Malmström and co-workers [1] made branched polyesters from MDO and a methyl-substituted analogue (Me-MDO) by
radical ring-opening polymerization (rROP). They compared them with PCL in two tests: base-catalysed hydrolysis in
solution and an OECD 301D closed-bottle biodegradation test. This project re-analyses their published data
quantitatively, in Python only, with no new experiments. Sources:
- the article's tables;
- two digitised figures (Fig. 6 and Fig. S15);
- the raw ¹H NMR spectra deposited with the article's supplementary information (ESI).

**The methyl side group slows both processes.** In hydrolysis, the apparent rate of PMe-MDO is 0.26–0.27 times that
of PCL (0.31–0.36 from the raw spectra). In river-water biodegradation it is about 0.22 times. Every PMe-MDO
replicate lies below every PCL replicate at every shared day.

**Branching has a small effect in solution only.** Hydrolysis is 26–45 % slower for the two branched PMDOs than for
PCL. In biodegradation, branching effects cannot be told apart from replicate scatter.

**All rate constants are apparent.** They describe measured curves; they are not ester-cleavage rate constants.

**The uncertainty is large and stated explicitly:**
- a single first-order constant does not fit the hydrolysis data;
- the hydrolysis test has no reported repeats;
- biodegradation rests on two biological replicates;
- the sludge plateau cannot be identified;
- the pooled confidence interval for the side-group ratio is probably too narrow.

## 1. Question and data

**Question.** How do backbone branching and a methyl side group change the rate of (i) chemical ester hydrolysis and (ii) aerobic biodegradation of rROP polyesters, and do the two tests rank the polymers in the same way?

**Polymers [1].**
- **PCL:** commercial reference, linear, 52 % crystalline.
- **PMDO-DB 10 % and PMDO-DB 18 %:** poly(2-methylene-1,3-dioxepane) with degree of branching 10 % and 18 % (26 % crystalline and amorphous). Branching comes from back-biting and rose with conversion.
- **PMe-MDO:** poly(2-methylene-4-methyl-1,3-dioxepane), amorphous. 85 % of its units came from the secondary propagating radical.

PMDO-DB 8 % and 15 % were not tested for degradation.

**Hydrolysis test** [1].
- 100 mg polymer in 8 mL THF with 1.25 mL of 0.5 wt % KOH in methanol, at room temperature.
- Degree of hydrolysis (DH) by ¹H NMR at 10 min, 30 min and 5 h, shown in Fig. 6 without repeats or error bars.
- From the stated amounts, each ester group meets about 0.10 KOH and 35 methanol molecules (0.11 and 39 for PMe-MDO).

**Biodegradation test** [1, 2].
- OECD 301D closed bottle, 2.5 mg L⁻¹ polymer cast as a film, in river water or activated sludge.
- Two biological replicates, each in three bottles, at 22–24 °C, for 28–196 days.
- Table 2 gives mean ± SD at days 28–196. Fig. S15 shows the curves with earlier points.

**What was taken from the source, and how it was checked.**

| Source | Treatment | Check |
|---|---|---|
| Table 2 (47 mean ± SD pairs) | Transcribed | All 47 match the typeset PDF |
| Fig. 6 | Digitised by colour segmentation, two passes | Largest axis-calibration residual 0.12 points; the two passes differ by at most 0.44 points |
| Fig. S15 | Days 7, 14, 21 and 42 read for every curve | At the 43 points that Table 2 also reports, median difference 0.3 points |
| Six ¹H spectra (Fig. S13, S14) | Decoded with a JCAMP-DX reader written for the project | All 65,536 points per spectrum recovered |

## 2. Methods

### 2.1 Chemical hydrolysis

**Pseudo-first-order model.** With methanol and base in excess, the simplest description of the converted fraction
X(t) is

$$X(t) = 1 - e^{-k' t}, \qquad k' \text{ in min}^{-1}.$$

It was fitted by least squares to the three points of each polymer. The 95 % interval comes from profile likelihood.

**Point-wise apparent constant.** This avoids forcing one constant on the whole curve:

$$k'(t) = -\ln\!\left(1 - X(t)\right)/t .$$

Under a true first-order law, k′(t) would not change with time. The polymers are compared by the ratio
$k'_g(t)/k'_{\mathrm{PCL}}(t)$ at the same time.

**Raw-spectrum check.** On the ESI spectra (referenced to CHCl₃ at 7.26 ppm), two regions were integrated:
- 3.98–4.16 ppm: ester OCH₂, 2 H per intact ester;
- 3.60–3.72 ppm: new HOCH₂, 2 H per cleaved ester, plus the methyl ester OCH₃, 3 H per cleaved ester, if methanol makes the cut.

Two readings follow:

$$\mathrm{DH}_{2H} = \frac{I_{3.6}}{I_{3.6} + I_{4.1}}, \qquad \mathrm{DH}_{5H} = \frac{I_{3.6}/5}{I_{3.6}/5 + I_{4.1}/2}.$$

### 2.2 Biodegradation

**Model-free measures.**
- *Time to 60 %:* the interval between the last sampling day below 60 % and the first at or above it. No time is given for a series that did not reach 60 %.
- *Differences between polymers at days 28 and 56:* t intervals on the between-replicate SD, with Holm adjustment over 16 contrasts [3].
- *A lag test:* a concave curve through the origin has D(t)/t that never increases. A rise in D(t)/t beyond the reading error therefore marks acceleration.

**First-order model, with rules fixed before fitting.** For each inoculum:

$$D(t) = D_{\max}\left(1 - e^{-k_g t}\right), \qquad k_g = k_{\mathrm{PCL}}\, r_g .$$

All polymers share one plateau $D_{\max}$; $r_g$ is the rate of polymer g relative to PCL. Intervals come from profile
likelihood with an F-based threshold [4]. Rate constants were to be reported only if all three support tests passed:
- S1: the plateau interval is finite and lies within 40–100 %;
- S2: the lack-of-fit F test, with pure error from replicates, gives p > 0.05;
- S3: every polymer comes within 10 points of the plateau.

**Replicate independence.** The biological replicate is the unit of replication. Bottles are technical repeats. The
time points of one series share an inoculum batch, so they are not independent. Four checks were added:
- a two-way ANOVA for a run effect;
- contrasts blocked by replicate;
- a replicate-level ratio from per-replicate fits with a t interval;
- a simulation of the coverage of the pooled-fit interval when each replicate series has its own random shift in log k.

### 2.3 Comparison and reproducibility

**Ranking.** The polymers are ranked by each measure. Kendall τ against hydrolysis is reported as a description
only: with four polymers no p-value is meaningful.

**Reproducibility.** Eight scripts recompute everything from the PDFs, the spectra and one hand-made file that names
the Fig. S15 curves. A re-run in a clean copy reproduced every result table byte for byte.

## 3. Results

### 3.1 Chemical hydrolysis

**Table 1.** Chemical hydrolysis (Fig. 6, mean of two digitisation passes). k′ is the single-constant fit with its
95 % profile interval; the ratios are point-wise.

| Polymer | DH at 10 / 30 / 300 min (%) | k′ (min⁻¹) | k′(t) relative to PCL at 10 / 30 min |
|---|---|---|---|
| PCL | 34.9 / 66.0 / 98.0 | 0.038 [0.028, 0.051] | 1 / 1 |
| PMDO-DB 10 % | 26.9 / 55.0 / 94.0 | 0.028 [0.016, 0.044] | 0.73 / 0.74 |
| PMDO-DB 18 % | 21.2 / 51.2 / 91.1 | 0.024 [0.010, 0.044] | 0.55 / 0.67 |
| PMe-MDO | 10.8 / 24.8 / 84.8 | 0.0075 [0.0037, 0.018] | 0.27 / 0.26 |

**The single-constant model is mis-specified** (Fig. 1a):
- at 5 h it predicts 89–100 % conversion where 85–98 % was measured (residuals −2.0 to −8.8 points);
- the point-wise k′(t) falls with time for every polymer, by a factor of 3.3 for PCL and 1.8 for PMe-MDO.

**The ratios to PCL are nearly constant at 10–30 min** (Fig. 1b). They change by at most 0.11, and by 0.01 or less
except for PMDO-DB 18 %. This early window is therefore used for the comparison. Digitising error changes k′ by
less than 0.001 min⁻¹.

**The raw spectra reproduce Fig. 6 when each cleaved ester is counted as 5 H** (Fig. 1c; spectra in the Appendix, Fig. 7):
- PMe-MDO at 10 min: 10.4 % against 10.8 %; at 5 h: 87.4 % against 84.8 %;
- PCL at 5 h: 98.3 % against 98.0 %;
- PCL at 10 min differs by 5.2 points;
- counted as 2 H, the 10-min values are 12–16 points higher.

**Methanolysis dominates.** Each cut gives a methyl ester. Base alone (0.10 KOH per ester) could not explain
conversions of 85–98 %.

**The side-group ratio depends on how DH is defined.** The PMe-MDO/PCL ratio at 10 min is 0.27 from Fig. 6, and 0.31
(5 H) or 0.36 (2 H) from the spectra.

![Chemical hydrolysis. (a) Degree of hydrolysis from Fig. 6 of [1] (points) with the single-constant pseudo-first-order fit (dashes). (b) Point-wise apparent rate constant k′(t) = −ln(1 − X)/t relative to PCL at the same time; the grey band marks the window used for comparison. (c) Degree of hydrolysis from Fig. 6 (bars) and from the deposited ¹H spectra, with the 3.6 ppm signal counted as 5 H (HOCH₂ + OCH₃, filled) or 2 H (HOCH₂ only, open) per cleaved ester. One experiment per polymer; no repeats are reported.](../figures/fig1_hydrolysis.png){width=100%}

### 3.2 Biodegradation

**Curves.** Fig. 2 shows every series with the Fig. S15 readings.

**Time to 60 %, including the Fig. S15 readings.**

| Polymer | River water | Activated sludge |
|---|---|---|
| PCL | 42–56 d | 42–56 d (rep. 1), 56–84 d (rep. 2) |
| PMDO-DB 10 % | 21–28 d (rep. 1), 42–56 d (rep. 2) | 42–56 d (rep. 1), 56–84 d (rep. 2) |
| PMDO-DB 18 % | 28–42 d (rep. 1), 84–112 d (rep. 2) | 56–84 d (rep. 1), 84–112 d (rep. 2) |
| PMe-MDO | not reached by day 196 (50 %) in rep. 1; 84–140 d in rep. 2 | not reached in either replicate (53 % at day 196; 32 % at day 84, the last measurement) |

Ten of the thirteen crossings in Table 2 lie within one bottle SD of 60 %.

**Differences at day 56.**
- PMe-MDO lies 51 points below PCL in river water (95 % CI −72 to −30; Holm p = 0.007) and 37.5 points below in sludge (−58 to −17; Holm p = 0.046).
- No branching contrast survives the multiplicity correction. The intervals span about ±21 points, so differences smaller than about 20 points cannot be detected with two replicates. The power of the present design for a 20-point difference is 0.16–0.26.

**Lag.**
- PCL rises slowly for about two weeks in every series: in river water, 4 % at day 7 and 7 % at day 14 against 28 % at day 28.
- PMe-MDO stays at 1–3 % up to day 21 in both inocula.
- The early behaviour of the PMDOs differs between replicates.

![Biodegradation in the OECD 301D closed-bottle test [1]. Filled markers: Table 2 means (three bottles each); open markers: values read from Fig. S15. Solid and dashed lines: the two biological replicates. Dashed horizontal line: 60 % pass level; dotted vertical line: day 28.](../figures/fig2_biodegradation.png){width=100%}

### 3.3 Model support and apparent biodegradation rates

**The shared-plateau model fails its own rule in activated sludge.**
- The plateau is 87.8 % [65.1, 165.3], above every measured sludge value (maximum 64 %).
- No polymer approaches it (S1 and S3 fail).
- No sludge rate constant is reported.

**River water, reported as exploratory.** The river-water data pass S1–S3 on their own: plateau 67.3 % [54.3, 96.6],
lack-of-fit p = 0.53. Because this per-inoculum reading was decided after the fit, the river-water rates are reported
as exploratory.

| Quantity | Estimate | 95 % interval |
|---|---|---|
| Apparent k, PCL | 0.027 day⁻¹ | 0.014–0.057 |
| Ratio, PMDO-DB 10 % / PCL | 2.1 | 0.94 to unbounded |
| Ratio, PMDO-DB 18 % / PCL | 0.98 | 0.48–2.4 |
| Ratio, PMe-MDO / PCL | 0.22 | 0.11–0.43 (too narrow; see below) |

**The PMe-MDO ratio is stable across sensitivity variants.** It stays at 0.14–0.26 when weighting, leaving out one
replicate, or fixing the plateau at 60–100 %. If a sludge plateau of 60–100 % is simply assumed, the sludge ratio
would be 0.27–0.32. This is shown for orientation only.

**How large the uncertainty really is** (Fig. 4):
- **Replicate scatter depends on the polymer.** Between-replicate SD is 1.7 points for PMe-MDO, 7.0 for PCL, 9.3 for PMDO-DB 10 % and 18.6 for PMDO-DB 18 %.
- **No consistent run effect.** ANOVA p = 0.27–0.80, with mixed signs.
- **The pooled interval is too narrow.** When the replicate series differ in log k by the 0.14–0.59 seen in the data, the pooled 95 % interval covers the true ratio in only 67–79 % of simulations (93 % without such differences).
- **Replicate-level interval for PMe-MDO/PCL:** 0.12–0.41 (variance from PCL and PMe-MDO, df 2) or 0.04–1.16 (variance pooled over all four polymers, df 4).

**What remains secure.** The direction of the side-group effect is supported by every analysis. Its size is
uncertain by about a factor of three.

### 3.4 Do the two tests agree?

![Structure effects in both tests. (a) Apparent rate relative to PCL (log scale). Hydrolysis: range of the point-wise ratio at 10–30 min (Fig. 6) and, for PMe-MDO, from the raw spectra (5 H to 2 H). Biodegradation: river-water pooled first-order fit with 95 % profile interval; for PMe-MDO also replicate-level 95 % t intervals; sludge values only under an assumed plateau of 60–100 % (not a result). The arrow marks an unbounded upper limit. (b) Rank of each polymer by each measure (1 = fastest).](../figures/fig3_structure_effects.png){width=100%}

**What both tests agree on.**
- PMe-MDO is the slowest polymer in every measure.
- PMDO-DB 18 % is always slower than PMDO-DB 10 %.

**What they disagree on.** PCL is fastest in solution but ranks first to third in biodegradation. Kendall τ against
hydrolysis is 0.33–1.0. These biodegradation differences lie within replicate scatter (Fig. 3).

![How certain the biodegradation results are. (a) Absolute difference between the two biological replicates at days 28–84 in both inocula (points) and the between-replicate SD per polymer (bars). (b) River-water replicate 1 of PCL and PMe-MDO (Table 2 and Fig. S15) against the exploratory first-order fit (dashes). (c) Coverage of the nominal 95 % pooled-fit interval for the PMe-MDO/PCL ratio when replicate series differ by a random shift in log k, 200 simulations per point; grey band: the range of that shift estimated from the data.](../figures/fig4_uncertainty.png){width=100%}

## 4. Findings consistent with Mousa et al. 2023

| Statement in [1] | This analysis |
|---|---|
| Hydrolysis is slightly slower with more branching than for PCL, attributed to steric hindrance around the ester bonds | Same direction. Apparent rate 0.73–0.74 (DB 10 %) and 0.55–0.67 (DB 18 %) of PCL at 10–30 min |
| PMe-MDO hydrolyses significantly more slowly, attributed to the methyl substituent | Same direction. 0.26–0.27 of PCL (0.31–0.36 from the raw spectra), at every time point |
| PMe-MDO biodegrades much more slowly; 10 % and 20 % at day 56; plateau not reached | Same. 51 and 37.5 points below PCL at day 56 (Holm p ≤ 0.046); river apparent rate about 0.22 of PCL; no sludge plateau identifiable |
| Both PMDOs reach 60 % in river water around day 28; the second river replicates after 56 and 112 days; sludge 56 and 84 days | Same. The Fig. S15 readings narrow these intervals (Section 3.2) |
| Branching has less obvious effects on biodegradation | Same. No branching contrast exceeds replicate scatter |

## 5. Computational contributions of this work

1. **Hydrolysis rate constants and their limits.** Apparent k′ values, profile intervals and point-wise ratios for the Fig. 6 data. The analysis also shows that one first-order constant cannot describe the curves.
2. **Re-analysis of the deposited spectra.** It identifies the counting of the 3.6 ppm signal that reproduces Fig. 6, supports methanolysis as the main reaction, and turns the definition of DH into a stated sensitivity range.
3. **Model-free biodegradation measures with multiplicity control.** These include time-to-60 % intervals narrowed by Fig. S15, and a lag test that needs no lag model.
4. **A first-order model with decision rules fixed in advance.** The rules showed that the sludge plateau is not identifiable, and limited rate constants to river water, reported as exploratory.
5. **A quantified uncertainty for two replicates.** It covers replicate independence, per-polymer scatter, a coverage simulation and replicate-level intervals. Together they show that the side-group effect is robust in direction, uncertain in size, and that branching effects below about 20 points cannot be detected.
6. **A cross-test ranking comparison** that separates what the two tests share from what they do not.
7. **An open, reproducible pipeline**, from the PDF and spectra to every number, re-run byte for byte.

## 6. Physical interpretation

**The two tests probe different processes.**
- *Chemical hydrolysis:* transesterification and saponification of dissolved chains. Crystallinity plays no role.
- *Biodegradation:* microbial and enzymatic attack on a cast film, followed by mineralisation measured as oxygen uptake.

Only the qualitative agreement between the tests is interpreted.

**Side group.** The methyl group slows ester cleavage even in solution, which points to a local, steric or electronic
effect at the ester. PMe-MDO is amorphous, which would normally favour biodegradation, yet it is the slowest there
too. Morphology therefore does not explain its slowness. Poorer access for, or recognition by, microbial esterases
is a plausible reason, but these data cannot test it.

**Branching.** In solution, more branching gives a small, monotonic slowing, consistent with crowding near the ester
groups. In the solid film, branching also lowers crystallinity (52 % → 26 % → amorphous), which should help enzymes
reach the chain. The two effects may cancel. This is a hypothesis: molar mass, dispersity and crystallinity change
together with branching in this sample set.

**Shape of the curves.**
- *Hydrolysis slows down before completion.* Possible causes are base consumed by saponification, approach to a transesterification equilibrium, or saturation of the NMR measure. Three time points cannot separate these.
- *Biodegradation starts with a lag of about two weeks for PCL, and longer for PMe-MDO.* This is typical of microbial colonisation and enzyme induction, and a first-order curve cannot represent it.

## 7. Limitations

- **Apparent constants.** k′ depends on the base and methanol concentrations, which change during the test, and on the DH definition. The biodegradation k describes oxygen-demand curves with a lag. Neither is an ester-cleavage rate constant.
- **Single-constant model.** It is mis-specified for hydrolysis and for early biodegradation. The comparisons therefore rely on ratios at fixed times and on model-free measures.
- **Replicates.**
  - The hydrolysis test has no reported repeats, so its differences are effect sizes without significance tests.
  - Biodegradation has two biological replicates, which gives low power for differences below about 20 points and makes interval widths depend on how the variance is pooled.
- **Biodegradation uncertainty.**
  - No sludge plateau or rate is identifiable.
  - The river-water rates are exploratory and their pooled interval is too narrow.
  - Ten of thirteen crossings of 60 % are within one bottle SD.
- **Digitisation.** Values read from figures carry about ±0.5 points of error. Some Fig. S15 points could not be read where curves overlap; one reading serves both PCL river curves at days 7–42.
- **Confounding.** Branching is confounded with molar mass, dispersity and crystallinity, so no regression on the degree of branching was attempted.
- **NMR windows.** For PMe-MDO, the 3.98–4.16 ppm window counts the OCH₂ esters formed by the main ring-opening path (85 % of units). The minority units are not counted.
- **Points in the source that could not be resolved from the published material.** These are noted, not treated as errors:
  - Table 1 gives Mn 22 kg mol⁻¹ for PCL, while the Materials section gives 80 000 and 140 000. This may refer to another measurement or product grade.
  - The DSC text gives 17 % branching for the sample labelled DB 15 % in Table 1.
  - Fig. S15 shows river-water PCL points after day 56, where Table 2 gives "n.a.".
  - The DH formula in the ESI, read literally, gives values different from Fig. 6. The formula may be written in abbreviated form.

  None of these changes a result here.

## 8. Outlook for AGRIPOLYS

**Design lever.** The data suggest that a side group is a stronger and more transferable lever on degradation rate
than backbone branching: it acts on the ester itself and is visible in both tests.

**Next step.** A designed series is needed to turn this into a design rule:
- polymers that vary side group and branching independently at matched molar mass and morphology;
- an aqueous hydrolysis test with repeats;
- biodegradation with five to eight independent inoculum batches.

This is set out in the accompanying research proposal (`reports/research_proposal.pdf`).

<small>

**References.** [1] M. Mousa, M. Jonsson, O. Wilson, R. Geerts, H. Bergenudd, C. Bengtsson, A. Larsson Kron, E. Malmström, *Polym. Chem.* 2023, 14, 5154–5165, doi:10.1039/d3py00630a (CC BY; data used: Tables 1–2, Fig. 6, ESI Fig. S13–S15 and spectra).
[2] OECD, *Test No. 301: Ready Biodegradability*, OECD Guidelines for the Testing of Chemicals, 1992, doi:10.1787/9789264070349-en.
[3] S. Holm, *Scand. J. Stat.* 1979, 6, 65–70.
[4] D. M. Bates, D. G. Watts, *Nonlinear Regression Analysis and Its Applications*, Wiley, 1988.

</small>

## Appendix: validation figures

![Residuals of the shared-plateau first-order fit (joint model, both inocula). Filled: replicate 1; open: replicate 2. Negative residuals at day 28 for all four polymers in sludge mark the slow start.](../figures/validation/figS1_fit_diagnostics.png){width=90%}

![Digitisation check: (a) marker centres found in Fig. 6 of [1]; (b, c) values read from Fig. S15 at days 7–42, drawn over the original image.](../figures/validation/figS2_digitisation_check.png){width=75%}

![PMe-MDO ¹H NMR spectra from the ESI of [1] (pristine, 10 min, 5 h), with the two integration windows. The methyl ester singlet at 3.66 ppm grows as the ester OCH₂ signal near 4.05 ppm falls.](../figures/validation/figS3_nmr_windows.png){width=45%}
