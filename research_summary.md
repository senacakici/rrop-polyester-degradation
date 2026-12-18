# Quantitative Modeling of Chemical Hydrolysis and Biodegradation in Radical Ring-Opening Polymerized Polyesters

Sena Çakıcı · for Prof. Eva Malmström (AGRIPOLYS, KTH) · December 2026 · senacakici26@gmail.com ·
[github.com/senacakici/rrop-polyester-degradation](https://github.com/senacakici/rrop-polyester-degradation)

**Why.** Mousa et al. [1] made branched PMDO and methyl-substituted PMe-MDO by radical ring-opening polymerization
and showed that a side group slows both chemical hydrolysis and biodegradation. I asked how large these effects
are, how certain they are, and whether the two tests rank the polymers in the same way.

**What I did.** No new experiments; Python only. From the published tables, digitised figures (Fig. 6, S15) and
the raw ¹H NMR spectra in the ESI, I fitted apparent hydrolysis rate constants, checked the degree-of-hydrolysis
definition against the spectra, analysed biodegradation with and without a first-order model (acceptance rules fixed
before fitting), and quantified what two biological replicates can show. All rate constants are apparent, not
ester-cleavage constants.

**Consistent with the original study [1].**
1. The methyl side group slows hydrolysis strongly: PMe-MDO reacts at 0.26–0.27 of the PCL rate (0.31–0.36 from the raw spectra).
2. It also slows biodegradation: 37.5–51 points below PCL at day 56 (Holm p ≤ 0.046); river-water rate about 0.22 of PCL.
3. Branching slows hydrolysis slightly: 0.55–0.74 of PCL. In biodegradation its effect is within replicate scatter.

**New from this analysis.**
1. **One first-order constant does not describe the hydrolysis curves.** The reaction slows before completion. The ratios to PCL are stable at 10–30 min, so that window is the fair comparison.
2. **The spectra reproduce Fig. 6 when each cleaved ester is counted as HOCH₂ + OCH₃ (5 H).** So methanolysis, not saponification, does most of the cutting.
3. **The sludge plateau is not identifiable; river-water rates are exploratory.** PCL shows a two-week lag that first-order kinetics misses.
4. **The uncertainty is larger than a pooled fit suggests.** Replicate scatter differs by polymer (SD 1.7 to 18.6 points). The pooled interval is too narrow: in simulation it covers the true ratio in 67–79 % of runs instead of 95 %. With two replicates, branching effects under about 20 points cannot be detected.
5. **PMe-MDO is the slowest in every measure of both tests.** The other ranks vary.

![](../figures/fig_summary.png){width=100%}

**Figure.** (a) Fig. 6 degree of hydrolysis with single-constant fits (dashes). (b) River-water biodegradation, both
replicates (solid, dashed). (c) Apparent rate relative to PCL: hydrolysis range at 10–30 min; river-water
biodegradation with 95 % intervals (pooled fit for the PMDOs; replicate level, df 2 and df 4, for PMe-MDO).

**Relevance to AGRIPOLYS.** The side group is the stronger, more consistent lever on degradation rate; the effect of
branching on biodegradation remains open. A designed series (side group and branching varied independently at
matched molar mass and crystallinity, aqueous hydrolysis with repeats, five to eight inoculum batches) would turn this
into a rule for fertiliser-releasing particles; a short proposal is in the repository.

<small>
[1] M. Mousa, M. Jonsson, O. Wilson, R. Geerts, H. Bergenudd, C. Bengtsson, A. Larsson Kron, E. Malmström,
*Polym. Chem.* 2023, 14, 5154–5165, doi:10.1039/d3py00630a.
</small>
