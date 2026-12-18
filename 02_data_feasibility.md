# Stage 2: Data availability and feasibility

**Project:** Degradation kinetics of radical ring-opening polyesters (AGRIPOLYS, project 3)
**Author:** Sena Çakıcı
**Status:** Stage 2 of 8. No model has been fitted. Stage 3 waits for approval.

All numbers below were computed by `run_inspection.py` from the two tables transcribed in `data/raw/`. The script writes its outputs to `data/inspection/`.

## Data

### Source and licence

- **Paper:** Mousa, Jonsson, Wilson, Geerts, Bergenudd, Bengtsson, Larsson Kron and Malmström, *Polym. Chem.* 2023, 14, 5154–5165, [doi:10.1039/d3py00630a](https://doi.org/10.1039/d3py00630a).
- **Licence:** open access under CC BY 3.0, so reuse with attribution is allowed.
- **How the values were obtained:** they were taken from the article's HTML full text through a fetch tool. Two independent fetches of Table 2 agreed on every value. The table values have not yet been checked against the PDF.

### Inventory

| Data | Where | Form | Usable now? |
|---|---|---|---|
| Polymer properties (conversion, Mn, Đ, Tg, Tm, degree of branching, crystallinity) for 6 polymers | Table 1, ESI Table S2 | Numbers | Yes (`mousa2023_table1_polymers.csv`). The PCL row's Mn and Đ are unclear in the extracted text. |
| Biodegradation, OECD 301D: 4 polymers × 2 inocula × 2 biological replicates = 16 series, 47 points | Table 2 | Mean ± SD (n = 3 bottles) at days 28, 56, 84 and at the stop day | Yes (`mousa2023_table2_biodegradation.csv`) |
| Degree of hydrolysis at 10 min, 30 min and 5 h | Fig. 6 | Plot only | No. Needs digitising from the figure image. |
| SEC traces of hydrolysed PCL, PMDO-DB 10 %, PMDO-DB 18 % and PMe-MDO | ESI Fig. S12 | Chromatograms, no numbers | Qualitative only, after access |
| Full biodegradation curves | ESI Fig. S15 | Plot only | Would add time points, after digitising |
| Molar mass over time in water, mass loss, release of an active compound | none | none | Not available from any Malmström-group source found |

Three quality issues were found in the transcribed values:

- **PCL molar mass.** The Materials section gives two SEC values (80 and 140 kg mol⁻¹). The extracted Table 1 row shows 22 kg mol⁻¹ with no explanation. This must be resolved from the PDF.
- **Stop day for PMDO-DB 18 % in sludge.** The table gives day 112 for replicate 2, while the text mentions day 84.
- **SEC calibration.** All Mn values come from SEC calibrated with polystyrene. They are relative values, and they underestimate the true molar mass of branched chains, whose coils are smaller than linear chains of the same mass.

### Hydrolysis test chemistry

The test mixes 100 mg of polymer with 1.25 mL of 0.5 wt % KOH in methanol (`hydrolysis_stoichiometry.csv`; methanol density used for the solution):

| | PCL and PMDO | PMe-MDO |
|---|---|---|
| Ester groups (mmol) | 0.876 | 0.780 |
| KOH (mmol) | 0.088 | 0.088 |
| KOH per ester | 0.10 | 0.11 |
| Methanol per ester | 35 | 39 |

Saponification uses up one hydroxide per ester cleaved, so on its own it could cleave at most about 10 % of the esters. Methanol, however, is in 35-fold excess. Base-catalysed methanolysis, whose methyl ester products the authors see by NMR, regenerates methoxide and is not limited in the same way.

This leads to a testable expectation. If Fig. 6 shows degrees of hydrolysis well above 10 %, most of the cleavage must be methanolysis. In that case a pseudo-first-order rate law, with roughly constant base and a large methanol excess, is a reasonable first model. A further caveat comes from the ESI: other products can overlap the 3.6 ppm peak used for the degree of hydrolysis, so values from the figure carry an unknown systematic error.

Two physical points shape what this test can show:

- **No morphology effect.** The polymer is in solution, so crystallinity cannot slow the reaction here. Differences between polymers should reflect the reactivity of the ester groups themselves.
- **Molar mass falls very early.** Random-scission arithmetic (`random_scission_mn.csv`; Mn(X) = 1/(1/Mn₀ + X/M₀)) shows how sensitive SEC is at low conversion:

| Fraction of esters cleaved | PMDO-DB 8 % | PMDO-DB 18 % | PMe-MDO |
|---|---|---|---|
| 0 | 21,000 | 41,000 | 10,000 |
| 0.01 | 7,395 | 8,928 | 5,617 |
| 0.05 | 2,059 | 2,162 | 2,040 |
| 0.10 | 1,083 | 1,110 | 1,136 |

After 1 % of the esters are cleaved, Mn has already dropped to 22–35 % of its starting value for the PMDO samples. After about 5 %, all the polymers sit near 2 kg mol⁻¹ whatever their starting Mn. The SEC traces in Fig. S12 can therefore show whether a polymer started to degrade. They cannot rank polymers that are past a few per cent cleavage. The NMR degree of hydrolysis carries the kinetic information.

### Biodegradation information content

Each series has 2 to 4 points (`biodegradation_series.csv`). Only the PMe-MDO and the slower PMDO-DB 18 % series reach beyond day 84. The first point is always at day 28, so any lag phase is invisible.

Differences between the two biological replicates (`biodegradation_replicate_gap.csv`) are large early on:

| Day | Pairs | Median gap (percentage points) | Largest gap |
|---|---|---|---|
| 28 | 8 | 16 | 35 (PMDO-DB 18 %, river) |
| 56 | 8 | 5.5 | 32 (PMDO-DB 18 %, river) |
| 84 | 3 | 4 | 4 |

At day 28 the gap between replicates of the same polymer, typically 15–20 points, is as large as the gap between PCL and the PMDO samples. Only PMe-MDO, at 2–6 % on day 28, is clearly apart from the rest.

Time to reach the 60 % level, read directly from the table as an interval between sampling days:

| Inoculum | PCL | PMDO-DB 10 % | PMDO-DB 18 % | PMe-MDO |
|---|---|---|---|---|
| River water, rep. 1 / rep. 2 | 28–56 / 28–56 d | ≤ 28 / 28–56 d | 28–56 / 84–112 d | not reached by 196 (50 %) / 84–140 d |
| Activated sludge, rep. 1 / rep. 2 | 28–56 / 56–84 d | 28–56 / 56–84 d | 56–84 / 84–112 d | not reached by 196 (53 %) / not reached by 84 (32 %) |

Most curves level off at 60–66 % of ThOD. This is expected in a closed-bottle test, where part of the carbon is built into biomass rather than respired.

## Models

### Candidate models and identifiability

| Model | Parameters | Data per unit | Verdict |
|---|---|---|---|
| **Hydrolysis:** pseudo-first-order, X(t) = 1 − e^(−k′t) | 1 per polymer | 3 points | **Feasible** once Fig. 6 is digitised (2 degrees of freedom per polymer). |
| Hydrolysis with a plateau, X(t) = X_eq(1 − e^(−k′t)) | 2 per polymer | 3 points | Only as a sensitivity check (1 degree of freedom). |
| Random-scission Mn(X) | 0 (arithmetic) | n/a | **Feasible** as a qualitative check against Fig. S12. |
| Pitt–Gu Mn(t) forms | 1–2 per polymer | no Mn values | Not feasible: no numeric Mn(t). |
| **Biodegradation:** model-free time to 60 % | 0 | 2–4 points | **Feasible now.** |
| **Biodegradation:** first-order, one k per polymer × inoculum, one shared D_max per inoculum | 8 + 2 = 10 | 47 points | **Feasible now.** k is poorly constrained for fast series, which are near their plateau at both sampled days. This must be reported as such. |
| First-order with a separate D_max per series | 32 | 47 points | Not identifiable: 0 degrees of freedom for 2-point series. |
| Modified Gompertz (plateau, rate, lag) | 3 per series | 2–4 points | Not identifiable. There are no points before day 28 to fix a lag. |
| Erosion number, reaction–diffusion or release models | 4 or more, plus geometry | no release or Mn(t) data | Not supported. Coupling would rest on assumed parameters. |

## Proposed study

### Question and method

**Title:** Side group versus branching: degradation kinetics of radical ring-opening polyesters from the Malmström group's own data.

**Research question:** In Mousa et al. 2023, how much do (a) a methyl side group (PMe-MDO) and (b) backbone branching (PMDO, DB 8–18 %) change the rate of ester cleavage in solution and the rate of aerobic biodegradation in water, relative to linear PCL? Each rate is described by the simplest first-order model that the number of data points can support.

**Method (to be carried out in Stages 3–5 only after approval):**

1. **Biodegradation (data in hand).**
   - Report time-to-60 % intervals (model-free).
   - Fit a first-order model with one rate constant per polymer and inoculum and a shared plateau per inoculum, weighted by the reported SDs.
   - Report k ratios relative to PCL with profile-likelihood or bootstrap intervals.
   - Check stability by refitting with each biological replicate left out in turn, and with the plateau fixed at 60 % and at 70 %.
2. **Hydrolysis (needs the Fig. 6 image).**
   - Digitise Fig. 6 twice and use the spread as digitising error.
   - Fit one pseudo-first-order k′ per polymer and report k′ ratios relative to PCL.
   - Test the "well above 10 %" expectation from the hydrolysis chemistry section.
   - Fit the plateau model only as a sensitivity check.
3. **Molar mass (qualitative).** Compare the random-scission table with the direction and size of the SEC peak shifts in Fig. S12.
4. **Two tests, one ranking.** Compare the order of the four polymers common to both tests (PCL, PMDO-DB 10 %, PMDO-DB 18 %, PMe-MDO) in the chemical and the biological test. This comparison is descriptive.

Degradation is not coupled to diffusion or release, because no release or Mn(t) data exist for these polymers.

### Expected results

- A rate constant or time-to-60 % interval for each polymer in each test, with an honest uncertainty, including the statement that fast series are poorly constrained.
- A quantitative answer to whether the methyl side group slows biodegradation, and by roughly how much relative to PCL. With 2–6 % at day 28 against 13–62 % for the others, this effect is large enough to survive the replicate scatter.
- A check whether the small branching effect is distinguishable from replicate scatter. With replicate gaps of 15–20 points at day 28, the likely answer is no, which agrees with the authors' own reading.
- Once Fig. 6 is available, hydrolysis rate ratios. The physical point is that the side group's effect appears even in solution, where crystallinity plays no role, so it points to a local chemical effect at the ester.

### Claims we cannot make

- No hydrolysis rate in water or buffer, no mass loss, no erosion mode (surface or bulk), and no Mn(t) under use conditions. The solution test is a fast screening test in THF/methanol with KOH, not a model of real conditions.
- No lifetime in soil or in the field. Both tests are aquatic, at 22–24 °C, at one low polymer dose.
- No separation of the branching effect from Mn, dispersity and crystallinity. In Table 1, DB 8 → 18 % comes with Mn 21 → 41 kg mol⁻¹, Đ 2.8 → 11.5 and crystallinity 34 % → amorphous, all at once.
- No trend or regression on degree of branching. Only two branched samples were biodegradation-tested, and at most four appear in the hydrolysis figure.
- No prediction of controlled release, and no diffusion coefficient.
- No generalisation beyond one batch per polymer from one laboratory.
- No lag-phase estimate, because there are no data before day 28.
- No statistical test across the six polymers as if they were independent random samples.

## Before Stage 3

1. **The article PDF and ESI.** The user can upload them (open access, CC BY 3.0), or network access to `pubs.rsc.org` and `www.rsc.org` can be enabled. They are needed to check Tables 1–2 against the typeset text, to resolve the PCL Mn and the day-84/112 discrepancy, and to digitise Fig. 6 and Fig. S15.
2. **Approval of the proposed study design.**

Without the PDF, the biodegradation analysis (method step 1) can still run on Table 2. The hydrolysis analysis (step 2) cannot.
