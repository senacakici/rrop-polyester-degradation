# Stage 1: Literature review

**Project:** Degradation kinetics of radical ring-opening polyesters (AGRIPOLYS, project 3)
**Author:** Sena Çakıcı
**Status:** Stage 1 of 8. No model has been fitted.

## Search

The aim was to find experimental data on the degradation of biodegradable polymers made by the Malmström group, and to find the simplest published models that can describe those data. The search covered seven topics: radical ring-opening polymerization (rROP), biodegradable polyesters, the effect of polymer architecture on degradation, hydrolysis kinetics, molar mass over time, mass loss, and diffusion and controlled release.

Sources searched:

- Eva Malmström's KTH publication list for 2018–2026 (64 items).
- Crossref (author and title searches).
- PubMed.
- Web search for each topic combined with "Malmström" or "KTH".
- Mousa's 2024 KTH doctoral thesis record.

Papers from her group come first below. Background on rROP comes next, then the degradation and release models.

## Malmström-group papers

### The core paper: Mousa 2023

**One paper holds degradation data.** [Mousa 2023](https://doi.org/10.1039/d3py00630a) is the only paper from the group with quantitative degradation data for polyesters. It is open access under CC BY 3.0. The authors made three kinds of polymer:

- PMDO (poly(2-methylene-1,3-dioxepane)) at four degrees of branching (DB 8, 10, 15 and 18 %). The branching comes from intramolecular hydrogen transfer during rROP and rises with conversion.
- PMe-MDO, a new monomer with a methyl side group.
- Commercial PCL as a linear reference.

Branching changed the bulk properties step by step. Crystallinity fell from 34 % at DB 8 % to 17 % at DB 15 %, and the DB 18 % sample had no melting point. PMe-MDO was fully amorphous. All PMDO samples had a Tg near −63 °C.

The paper reports two degradation tests:

1. **Chemical hydrolysis in solution.**
   - 100 mg of polymer in 8 mL THF, plus 1.25 mL of 0.5 wt % KOH in methanol, at room temperature.
   - Samples taken at 10 min, 30 min and 5 h, then analysed by ¹H NMR and SEC.
   - The degree of hydrolysis is the HOCH₂ integral divided by the sum of the HOCH₂ and OCH₂ integrals (ESI).
   - NMR also shows methyl ester end groups, so methanolysis takes place alongside hydrolysis.
2. **OECD 301D closed-bottle test.**
   - 2.5 mg L⁻¹ polymer, with river water or activated sludge as the source of microbes.
   - Two biological replicates per polymer, each run in three bottles.
   - Up to 196 days. The pass level for ready biodegradability is 60 % of the theoretical oxygen demand (ThOD) within 28 days.

**What the paper found.** PMe-MDO was markedly slower in both tests. Branching had a smaller and less consistent effect. PMDO hydrolysed slightly more slowly than PCL in Fig. 6, and PMDO-DB 10 % passed the 28-day level in one river-water replicate.

**Where the numbers are.**

- Table 1 (polymer properties) and Table 2 (biodegradation at days 28, 56 and 84 and at the end of the test) give numbers in the text.
- The hydrolysis curves (Fig. 6), the SEC traces of hydrolysed samples (ESI Fig. S12) and the full biodegradation curves (ESI Fig. S15) are figures only.

### Other group papers

The other papers from the group give context but no degradation kinetics:

- [Mousa 2021](https://doi.org/10.1021/acs.macromol.1c00543) (not read in full) studies free-radical polymerization of bio-based lactone monomers. It has no degradation data.
- [Mousa 2024](https://doi.org/10.1002/app.55368) (not read in full) studies thermally expandable microspheres. Its own abstract was not read. The thesis abstract (below) says that incorporation of the cyclic ketene acetal (CKA) into the microcapsules could not be confirmed.
- [Porsch 2015](https://doi.org/10.1021/acs.biomac.5b00809) (not read in full) made micelles that degrade by disulfide cleavage. The molar mass fell up to sevenfold under reducing conditions, and a dye was released almost at once. The degradation is reductive, not hydrolytic, and the abstract gives no time course that could be modelled.
- [Engström 2020](https://doi.org/10.1002/macp.201900443) (not read in full) reports encapsulating Nile red or doxorubicin during RAFT-mediated polymerization. The full text could not be reached.
- [Jerlhagen 2024](https://doi.org/10.1021/acsmacrolett.4c00112) (not read in full) studies hydrolysis of a RAFT agent, not of a polymer backbone.
- [Mousa's 2024 doctoral thesis](https://urn.kb.se/resolve?urn=urn:nbn:se:kth:diva-343578) (not read in full; abstract only) combines the three Mousa papers above. Its abstract mentions no further degradation data sets.

No Malmström-group source found here reports any of the following for these polyesters: molar mass over time in water or buffer, mass loss of solid samples, or release of an active compound from a degrading CKA polyester.

## Background literature

### rROP and branching

Bailey's early work established the radical ring-opening of cyclic ketene acetals as a way to put ester groups into a vinyl-type backbone; [Bailey 1982](https://doi.org/10.1021/ma00231a006) (not read in full) applied it to a dimethyl-substituted 2-methylene-1,3-dioxepane. [Jin & Gonsalves 1997](https://doi.org/10.1021/ma961590h) (not read in full) proposed 1,4- and 1,7-hydrogen transfer as the source of branches in PMDO. A review by [Agarwal 2010](https://doi.org/10.1039/c0py00040j) summarises that work:

- About 20 % of units were branched at 50 °C.
- Branched PMDO is amorphous.
- Blends of linear and branched PCL degrade faster as crystallinity falls.

[Tardy 2017](https://doi.org/10.1021/acs.chemrev.6b00319) (not read in full) reviews the whole field of radical ring-opening polymerization. [Bossion 2022](https://doi.org/10.1038/s41467-022-30220-y) (not read in full) notes that CKA-containing vinyl copolymers usually take months to about a year, under physiological conditions, to lose half of their molar mass. Their thionolactone copolymers degraded faster.

Two consequences for this project follow. First, in the solid state, branching changes degradation mainly through crystallinity, because water and enzymes reach amorphous regions first. Second, in the THF solution test of Mousa 2023 the polymer is dissolved, so crystallinity cannot act there. Rate differences in that test should therefore come from how reactive each ester group is, for example steric hindrance by a side group, not from morphology.

### Hydrolysis and molar mass

Two limiting rate laws are standard for polyester chain scission: 1/Mn rises linearly with time for uncatalysed random scission, and ln Mn falls linearly with time when the acid end groups catalyse the reaction. [Pitt & Gu 1987](https://doi.org/10.1016/0168-3659%2887%2990020-4) (not read in full; title only) studied chain-cleavage rates of PCL and related polyesters in the solid state.

Random-scission arithmetic needs no fitted parameter. Each cleaved backbone ester adds one molecule, whether the chain is linear or branched (tree-like), so Mn(X) = 1 / (1/Mn₀ + X/M₀), where X is the fraction of esters cleaved and M₀ is the repeat-unit molar mass.

[Göpferich 1996](https://doi.org/10.1016/0142-9612%2896%2985755-3) (not read in full) reviews how hydrolysis, water uptake and erosion combine in degradable polymers.

None of these forms can be tested on Malmström data in water, because no Mn(t) values in water are reported. The solution test gives a degree of cleavage at three times, which supports at most a one-parameter pseudo-first-order fit per polymer.

### Degradation–diffusion coupling

The established models are:

- **Erosion number** ([von Burkersroda 2002](https://doi.org/10.1016/s0142-9612%2802%2900170-9), not read in full). It compares how fast water diffuses into a device with how fast bonds hydrolyse. Above a critical size, which the abstract puts near 0.1 m for poly(α-hydroxy esters) and near 0.1 mm for polyanhydrides, erosion turns from bulk to surface.
- **Reaction–diffusion models** of hydrolysis and release ([Siepmann & Göpferich 2001](https://doi.org/10.1016/s0169-409x%2801%2900116-8); [Wang 2008](https://doi.org/10.1016/j.biomaterials.2008.04.042); [Siepmann & Siepmann 2012](https://doi.org/10.1016/j.jconrel.2011.10.006); all not read in full).

Each of these needs at least two kinds of data on the same material: molar mass or mass loss over time, and release over time, measured on samples of known geometry. The Malmström data found here have neither for the CKA polyesters, so a coupled model would rest entirely on assumed parameters.

### Biodegradation tests and models

**The test.** The OECD 301 guideline ([OECD 1992](https://doi.org/10.1787/9789264070349-en), not read in full; its 301D conditions are taken from Mousa 2023) measures oxygen use in closed bottles. Because part of the carbon becomes microbial biomass, curves usually level off below 100 % of ThOD. This is why the 60 % pass level exists.

**Curve models.**

- First-order: D(t) = D_max(1 − e^(−kt)).
- Modified Gompertz ([Zwietering 1990](https://doi.org/10.1128/aem.56.6.1875-1881.1990), not read in full), with a plateau, a maximum rate and a lag. The authors found it statistically adequate and easy to use for bacterial growth curves.

The Gompertz form has three parameters, so it needs well-sampled curves. [Wang 2024](https://doi.org/10.1039/d3gc04489k) (not read in full) reviews how polyester structure affects biodegradability.

## Implications for the project

Mousa 2023 alone lets the project link polymer structure (branching, a side group, crystallinity) to degradation rate with the Malmström group's own measurements. It does so in two separate tests, one chemical and one biological. The literature supplies simple, established kinetic forms for both. It does not supply data that could tie these polyesters' degradation to diffusion or release, so the project should model degradation kinetics alone (see `02_data_feasibility.md`).

## Coverage

Except for the full HTML text and ESI of Mousa 2023, every paper above was read only as an abstract or title. For Mousa 2023, the methods and the table values came as a fetch tool's automatic summary of the full text, not the text itself, so each number must be checked against the PDF before Stage 3 reuses it. The RSC files could not be downloaded from code (proxy refused the host), and the Wiley pages and the DiVA thesis record were refused to the fetch tool. As a result, Fig. 6 and Figs. S12 and S15 could not be digitised, and the Engström 2020 full text was not reached.
