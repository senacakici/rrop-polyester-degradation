# Controlling Degradation Rate through Polymer Architecture and Side Groups: a Proposed Experimental Study for AGRIPOLYS

Sena Çakıcı · December 2026 · follows from the computational analysis in this repository

## Motivation

Re-analysis of the data of Mousa et al. [1] gives three results that a new study should build on:
- **Side group.** A methyl group on the repeat unit (PMe-MDO) slows both base-catalysed hydrolysis and biodegradation, to about one quarter of the PCL rate.
- **Branching.** It slows hydrolysis in solution slightly. Its effect on biodegradation could not be resolved.
- **Why branching stays unresolved.** Three causes:
  - branching changed together with molar mass, dispersity and crystallinity;
  - the hydrolysis test had no repeats;
  - biodegradation had two biological replicates, so differences under about 20 percentage points were undetectable (power 0.16–0.26 for 20 points).

The doctoral project aims to tailor architecture, functionality and degradation of polymers made by radical
polymerization and to process them into particles that release fertilisers. It therefore needs rules that link
structure to degradation rate.

## Aim and hypotheses

**Aim:** separate the effects of side groups and branching on (i) chemical ester hydrolysis and (ii) biodegradation.

| Hypothesis | Prediction | Test |
|---|---|---|
| **H1.** Side groups slow ester cleavage locally, so the effect appears both in solution and in the solid state, and scales with the size or number of substituents. | Rate relative to PCL falls with substituent content in all assays. | Copolymer series with increasing substituent content, hydrolysed in solution and as amorphous films. |
| **H2.** Branching acts on biodegradation mainly through crystallinity, not through ester reactivity. | At matched crystallinity, branching has little effect on biodegradation. Without matching, more branching speeds it up. | Same polymers tested as amorphous (melt-quenched) and annealed films. |
| **H3.** A short chemical-hydrolysis screen predicts the side-group effect on biodegradation but not the branching effect. | Rank agreement between assays for the side-group series, not for the branching series. | Ranking comparison with pre-registered metrics. |

## Materials

**Series A: side group.**
- Statistical copolymers of MDO and Me-MDO by rROP (bulk, AIBN, 65 °C as in [1]), with Me-MDO content 0, 25, 50, 75 and 100 mol %.
- If the substituted diols are available, one or two analogues with a larger alkyl group, made by the same cyclic-ketene-acetal route.

**Series B: branching.**
- PMDO at three degrees of branching, set through conversion as in [1].
- Chains are fractionated or the reaction is adjusted so that Mn is matched within ±20 %.

**Reference.** PCL of matched Mn in every assay and every run.

**Characterisation of every batch:** SEC (Mn, Đ); ¹H/¹³C NMR (composition, degree of branching, end groups); DSC
(crystallinity of the film as tested, not only of the powder).

## Assays and design

1. **Chemical hydrolysis.**
   - *Solution:* in a defined medium with the base concentration held or measured, with 8–10 sampling times including the first 10 minutes.
   - *Films:* in buffer.
   - *Readouts:* SEC (Mn; random versus end-group scission), NMR and mass loss.
   - *Repeats:* three independent repeats per polymer.
   - *Definition of degree of hydrolysis:* stated in advance, accounting for methyl ester formation when methanol is present.
2. **Enzymatic hydrolysis.** Films with a lipase or cutinase. Readouts: mass loss and released acid by titration. Three repeats.
3. **Biodegradation.**
   - *Test:* OECD 301F or 301D [2], and a soil test where relevant to agriculture.
   - *Replicates:* 5–8 independent inoculum batches per polymer, each in triplicate bottles. With the between-replicate SD of 9–13 points seen in [1], this is the number needed to detect a 20-point difference with 80 % power; a 15-point difference would need 7–13.
   - *Reference:* PCL in every batch.
   - *Sampling:* days 0, 3, 7, 10, 14, 21 and 28, then every two weeks until a plateau is reached.

## Analysis plan, fixed before the data

**Primary outcomes.**
- *Hydrolysis:* the apparent rate relative to PCL in a fixed early window.
- *Biodegradation:* time to 60 % and the difference from PCL at day 28 and day 56.

**Models.** Mixed models with the inoculum batch as a random effect. Lag time is estimated model-free first; a lag
model is used only if pre-set support criteria are met, as in this project.

**Reporting.** Holm adjustment within each family of comparisons; all rate constants called apparent; data, code and
raw spectra deposited openly.

## Expected outcome and relevance

**Expected outcome.** A quantitative map of how side groups and branching set degradation rate, with the
contributions of ester reactivity and morphology separated. This gives a design rule for rROP polyesters: choose
substituent content for the degradation rate, and branching for processability and crystallinity.

**Link to fertiliser release.** The next step is to test whether the same ranking holds when the polymers are made
into particles that release a fertiliser. Release would be measured together with polymer degradation.

**Scope.** About 12–18 months of laboratory work in three phases: synthesis and characterisation; hydrolysis and
enzymatic assays; biodegradation and analysis.

<small>
[1] M. Mousa, M. Jonsson, O. Wilson, R. Geerts, H. Bergenudd, C. Bengtsson, A. Larsson Kron, E. Malmström,
*Polym. Chem.* 2023, 14, 5154–5165, doi:10.1039/d3py00630a.
[2] OECD, *Test No. 301: Ready Biodegradability*, 1992, doi:10.1787/9789264070349-en.
Replicate numbers: `run_power.py`, `results/power_replicates.csv` (two-sided t-test, α = 0.05, power 0.80).
</small>
