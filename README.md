# How does the structure of a biodegradable plastic change how fast it breaks down?

**Sena Çakıcı**

## In brief

Biodegradable plastics are meant to break down after use, but how fast they do so depends on how their molecules are
built. This project used published data on four such plastics (polyesters) to ask three questions:

1. **Does a small side group on the chain slow breakdown?**
   Yes, clearly. The polymer with a methyl side group broke down at roughly a quarter of the speed of the reference
   polymer, both in a chemical test and in river water with microbes.
2. **Does branching of the chain slow breakdown?**
   Slightly in the chemical test. In the tests with microbes, the data are too variable to tell.
3. **Do the two kinds of test agree?**
   Partly. Both rank the polymer with the side group as the slowest. The order of the other three changes from test
   to test.

**The main message:** the side group is the most reliable way, among those studied, to slow the breakdown of these
polymers. Whether branching also matters in nature is still open, and answering that needs experiments with more
repeats.

No new laboratory experiments were done. All data come from one published, open-access study (Mousa et al. 2023).

## Background

**Polyesters** are long chains held together by *ester bonds*. These bonds can be cut, so the chain falls into
smaller and smaller pieces. This can happen in two ways:

- **Chemically:** a reactive liquid cuts the bonds. This takes minutes to hours in the laboratory test used here.
- **Biologically:** microbes cut the bonds and use the pieces as food. This takes weeks to months.

All polymers studied here except PCL were made by *radical ring-opening polymerization* (rROP), a method that opens small
ring-shaped molecules and joins them into chains. It can also create branches, and side groups can be added through
the starting molecule. If we know how each of these changes the speed of breakdown, we can design a material to last
as long as it is needed and then disappear.

| Polymer | What is special about it |
|---|---|
| PCL | Commercial polyester with straight chains; the reference in this project |
| PMDO-DB 10 % | Same chemical units as PCL, but with some branches |
| PMDO-DB 18 % | Same chemical units as PCL, but with more branches |
| PMe-MDO | Carries a small side group (methyl) on each unit |

| Term | Meaning in this project |
|---|---|
| Degree of branching (DB) | How branched the chains are; a higher number means more branches |
| Hydrolysis | The cutting of ester bonds in the chemical test |
| Biodegradation | Breakdown by microbes, measured by the oxygen they use; 100 % would mean complete conversion |
| Activated sludge | Microbe-rich material from wastewater treatment |
| Apparent rate | A number that describes how fast a measured curve rises; it does not describe a single chemical reaction |

## What was done

1. **Collected the data** from the tables, graphs and raw laboratory spectra (NMR) published by Mousa et al. Values
   shown only in graphs were read with image analysis and checked against the published tables where possible.
2. **Compared the speed of chemical breakdown** of each polymer with that of PCL.
3. **Compared biodegradation** in river water and activated sludge, first directly from the measurements and then
   with a simple mathematical model. The rules for accepting the model were set before it was fitted.
4. **Checked the chemical results** against the raw spectra.
5. **Measured the uncertainty:** how much repeated tests differ, and how small a difference they could detect.

## Results

![Chemical breakdown, biodegradation in river water, and speed relative to PCL](figures/fig_summary.png)

*Left: share of ester bonds cut in the chemical test; symbols are measurements, dashed lines are a simple model.
Middle: biodegradation in river water; solid and dashed lines are the two repeats. Right: speed relative to PCL; the
dotted line at 1 means "as fast as PCL", and further left means slower. Horizontal lines show the uncertainty; for
PMe-MDO in river water it is calculated in two ways.*

### 1. The side group clearly slows breakdown

| Test | PCL | PMe-MDO (with side group) |
|---|---|---|
| Chemical test: bonds cut after 30 minutes | 66 % | 25 % |
| River water: biodegraded after 56 days | 60.5 % | 9.5 % |
| Activated sludge: biodegraded after 56 days | 59 % | 21.5 % |

- In the chemical test, PMe-MDO reacted at about 0.26 times the speed of PCL (0.31–0.36 when calculated from the raw
  spectra).
- Both differences in biodegradation hold after correction for multiple testing (adjusted p = 0.007 in river water
  and 0.046 in sludge).
- In river water, the estimated speed was about 0.22 times that of PCL. The direction is consistent, but the exact
  size is uncertain.
- In three of its four biodegradation series, PMe-MDO had not reached 60 % by the last measurement, which was day 196
  in two of them.

### 2. Branching has a small effect in the chemical test and an unclear effect in nature

In the chemical test, the branched polymers reacted at 0.73–0.74 (DB 10 %) and 0.55–0.67 (DB 18 %) times the speed of
PCL. In biodegradation, any effect of branching is hidden by the differences between repeats. This does not mean that
branching has no effect; it means these data cannot show one.

### 3. The two tests agree only on the slowest polymer

PMe-MDO was the slowest in every comparison. PCL was the fastest in the chemical test, but not always in
biodegradation. A quick chemical test can therefore point to a large effect, such as that of the side group, but
these data do not show that it can replace a biodegradation test.

### 4. Two repeats are not enough to see small differences

Each biodegradation test was done with two independent repeats. Even a true difference of 20 percentage points would
be detected only about 16–26 % of the time. Detecting it reliably (80 % of the time) would take about 5–8 repeats per
polymer.

### 5. In the chemical test, methanol does most of the cutting

The test liquid contains a base (potassium hydroxide) and methanol. The raw spectra match the published results when
the cuts are counted as made mainly by methanol. The amount of base present could cut only about 10 % of the bonds by
itself. The test is therefore useful for comparing polymers, but it does not copy what happens in plain water.

## What the results do not show

- **They do not give lifetimes in soil or in the field.** Only a chemical solution, river water and activated sludge
  were tested.
- **The chemical results have unknown repeatability,** because no repeats were reported.
- **The effect of branching cannot be fully isolated.** Chain length and crystallinity (how tightly the chains pack)
  changed along with it.
- **No breakdown speed is given for activated sludge,** because the measurements ended before the final level could
  be determined. The river-water speeds are exploratory.
- **Release of fertilisers or drugs was not measured.**

A few details in the original article could not be resolved from the published material. They are listed in the
[technical report](reports/technical_report.pdf) as open questions, not as errors.

## Why it matters and what comes next

A material that carries fertiliser should last long enough to release it and then break down. Choosing the side group
could be one way to set that time, which is the link to AGRIPOLYS. The next experiments should:

- change the side group and the branching separately, keeping chain length and crystallinity the same;
- repeat the chemical test, and include tests in water;
- use 5–8 independent batches of microbes for each polymer, with PCL in every batch;
- then test whether the same ranking holds in particles that release a fertiliser.

The full plan is in the [research proposal](reports/research_proposal.pdf).

## Read more

- [One-page summary](reports/research_summary.pdf)
- [Technical report](reports/technical_report.pdf), with methods and statistics
- [Notebook](notebooks/rrop_degradation_kinetics.ipynb), with code and results together
- [Detailed notes](docs/): literature, data, methods and full results

---

## For technical readers

<details>
<summary><b>Run the analysis again</b></summary>

The analysis was checked with Python 3.13 and the package versions in `requirements.txt`. Run the scripts in this
order:

```bash
python -m venv .venv && source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python run_inspection.py          # first data checks
python run_digitise.py            # read the graphs in the PDFs and check them against the tables
python run_biodegradation.py      # biodegradation: time to 60 %, comparisons, model
python run_replicate_checks.py    # differences between repeats
python run_hydrolysis.py          # chemical test: speed of breakdown
python run_nmr_check.py           # chemical test: check against the raw spectra
python run_biodegradation_s15.py  # early shape of the biodegradation curves
python run_ranking.py             # order of the polymers in both tests
python run_power.py               # number of repeats needed
python make_figures.py            # all figures
python tests/check_fitting.py              # code checks on simulated curves (about 2 minutes)
python tests/check_series_correlation.py   # check of the uncertainty intervals (about 3 minutes)
jupyter nbconvert --to notebook --execute notebooks/rrop_degradation_kinetics.ipynb
```

The scripts give the same numbers every time; the simulations use fixed seeds. The reports are built with
`reports/build_reports.sh` (pandoc and XeLaTeX).

</details>

<details>
<summary><b>Folder structure</b></summary>

| Path | Content |
|---|---|
| `data/source/` | Original article, supplementary information and NMR spectra, unchanged |
| `data/raw/` | Tables 1 and 2 of the article |
| `data/digitised/` | Values read from the graphs, with checks |
| `data/inspection/` | First data checks |
| `results/` | Result tables behind the numbers in this README |
| `src/degkin/` | Analysis code |
| `run_*.py`, `make_figures.py` | Scripts that run each step |
| `tests/` | Code checks on simulated data |
| `figures/` | Figures |
| `notebooks/` | Executed notebook |
| `reports/` | Technical report, one-page summary and research proposal |
| `docs/` | Detailed notes for each stage |

</details>

## Data, licence and citation

- **Data:** Mousa, M., Jonsson, M., Wilson, O., Geerts, R., Bergenudd, H., Bengtsson, C., Larsson Kron, A. &
  Malmström, E. Branched polyesters from radical ring-opening polymerization of cyclic ketene acetals: synthesis,
  chemical hydrolysis and biodegradation. *Polymer Chemistry* 14, 5154–5165 (2023).
  [doi:10.1039/d3py00630a](https://doi.org/10.1039/d3py00630a). The article PDF states CC BY 4.0. The files are
  redistributed unchanged; details are in [`data/source/README.md`](data/source/README.md). Please cite this article
  for any use of the data.
- **Code:** MIT licence ([`LICENSE`](LICENSE)). To cite this project, use [`CITATION.cff`](CITATION.cff).
