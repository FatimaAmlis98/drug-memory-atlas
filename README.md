# Drug Memory Atlas

[![Live app](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)](https://drug-memory-atlas-292wg26qzxaybhtmwgvkub.streamlit.app/)
[![CI](https://github.com/FatimaAmlis98/drug-memory-atlas/actions/workflows/ci.yml/badge.svg)](https://github.com/FatimaAmlis98/drug-memory-atlas/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.12](https://img.shields.io/badge/python-3.12-blue.svg)](.python-version)

**Do treatment-induced cancer cell states persist after the drug is removed? And is the post-treatment shift clonal selection or a change of state within surviving lineages?**

Drug Memory Atlas is a reproducible, evidence-graded re-analysis of public longitudinal cancer data (bulk RNA-seq, single-cell RNA-seq and lineage barcodes) that answers both questions with one pipeline, one set of definitions and an explicit evidence scale.

**[Open the interactive app →](https://drug-memory-atlas-292wg26qzxaybhtmwgvkub.streamlit.app/)**

## Key findings

1. **Public evidence is thin.** Of 10 audited longitudinal datasets, 3 have a verified drug-free interval, only 1 (a colorectal PDX) has biological replicates, and none has RNA after a same-drug rechallenge.
2. **Most of the on-treatment signature reverses, but how much depends on drug and model.** In the colorectal PDX, 0.14 of the irinotecan (CPT-11) signature remains after regrowth (95% CI 0.01–0.29, against the time-matched vehicle). In colorectal organoids, persistence ranges from about 0 to about 0.9, with no chemotherapy vs targeted-therapy rule.
3. **Selection and state change are separable, and state change dominates.** Across three lineage-traced systems, strong clonal selection coexists with expression shifts that are mostly within-lineage (selection explains at most 0.27 of the shift; CoCl2 0.53).
4. **No pathway persists across independent studies** once a global, expression-dependent shift is corrected. Earlier apparent cross-study pathways were artefacts of that shift.

<p align="center">
  <img src="reports/figures/fig2_persistence.png" width="720" alt="Share of the on-treatment signature still present after the drug-free interval, per drug and model">
</p>

*Figure 2. Share of the on-treatment signature still present after the drug-free interval (0 = fully reversed, 1 = fully persistent). Dots are estimates, bars are intervals, and grey ticks are negative controls. Full legends: [`reports/figures/figure_legends.md`](reports/figures/figure_legends.md).*

> **Scope.** Single-cell results are exploratory (n = 1 per condition). The PDX estimate depends on the vehicle reference: about 0.55 against the vehicle from the other sequencing batch (decision D19). See [Limitations](#limitations).

---

## Contents

- [Results at a glance](#results-at-a-glance)
- [Approach](#approach)
- [Interactive app](#interactive-app)
- [Repository layout](#repository-layout)
- [Installation](#installation)
- [Reproducing the analysis](#reproducing-the-analysis)
- [Data sources](#data-sources)
- [Limitations](#limitations)
- [Citation and licence](#citation-and-licence)

## Results at a glance

| Question | Result | Evidence |
|---|---|---|
| How much of the on-treatment signature remains after withdrawal? | CRC PDX, CPT-11: **0.14** (95% CI 0.01–0.29) against a time-matched vehicle; about 0.55 against the other batch's vehicle (D19). Organoids: about 0 to 0.9, depending on drug **and** line | E3 (PDX); E2 (organoids) |
| Is the post-treatment shift clonal selection or state change? | Selection explains at most 0.27 of the expression shift (CoCl2: 0.53), even when clone diversity collapses | Exploratory |
| Do pathways persist across independent studies? | **No pathway** persists in the same direction across studies once a global expression shift is corrected. Within the PDX, 4 Hallmark programs persist (one borderline) | E3 at most |
| Same-drug rechallenge? | No dataset has RNA after rechallenge. At the clone level, cisplatin → cisplatin selects like switching drugs | Exploratory |

Further detail:
- per-study results in `reports/statistical_results/*/README.md`
- figures 1–5 in `reports/figures/` (PNG and PDF)
- the project summary and reproducibility record in [`PROJECT_STATUS.md`](PROJECT_STATUS.md)

## Approach

- **Dataset audit.** Candidate datasets were checked against GEO sample metadata, the papers' full-text methods and repository file listings, with inclusion criteria fixed in advance (`reports/data_audit/`).
- **Persistence.** Depth-equalised, replicate-aware estimates of the share of the on-treatment signature still present after withdrawal (a projection of the post-withdrawal effect onto the on-treatment effect), with bootstrap intervals and negative controls.
- **Selection vs within-lineage change.** A shift-share decomposition of the post-treatment expression shift into a change of clone composition and a change of expression within the same clones, with clone bootstrap and dominant-clone sensitivity checks.
- **Pathways.** Preranked GSEA on MSigDB Hallmark, with rankings residualised for expression level (D15) and restricted to the Hallmark gene universe (D16).
- **Evidence scale.** Every claim is graded E0–E5 by deterministic, unit-tested rules. The scale is project-specific, and no level implies epigenetic memory or causality.

Methods are described in [`docs/methodology.md`](docs/methodology.md), and every analysis choice, with the alternatives considered, is logged in [`docs/analysis_decisions.md`](docs/analysis_decisions.md) (D1–D19).

## Interactive app

The [Streamlit app](https://drug-memory-atlas-292wg26qzxaybhtmwgvkub.streamlit.app/) lets you browse the audited datasets, persistence estimates, lineage decomposition, pathway calls, rechallenge results, and the methods and limitations. It reads the committed result files only; nothing is recomputed in the app.

To run it locally:

```bash
streamlit run app/Home.py
```

The deployed app installs its packages from `app/requirements.txt` rather than `uv.lock`; when an app page imports a new package, add it there too.

The light and dark themes are defined in `.streamlit/config.toml` (run the app from the repository root so it is picked up); viewers switch between them from the app menu (⋮ → Settings). Shared page styling and the card and callout helpers are in `app/ui.py` and `app/assets/style.css`.

## Repository layout

```
config/datasets.yaml        condition dictionary (every mapping cites its source)
src/drug_memory_atlas/      package: data, preprocessing, analysis, statistics, visualization, CLI
scripts/                    one script per analysis stage (each writes a run_parameters.json)
workflows/Snakefile         the full pipeline with explicit inputs and outputs
app/                        Streamlit app (reads result files only)
tests/                      unit and app smoke tests
reports/                    audit, results, figures
docs/                       methodology and analysis-decision log (D1–D19)
data/                       raw/interim/processed data (not committed)
```

## Installation

Python 3.12 is used (the pinned `anndata` needs ≥ 3.12). [uv](https://docs.astral.sh/uv/) installs it and the exact package versions in `uv.lock`:

```bash
git clone https://github.com/FatimaAmlis98/drug-memory-atlas.git
cd drug-memory-atlas
uv sync --extra analysis --extra app --extra dev
```

Prefix the commands below with `uv run` (for example `uv run pytest`), or activate the environment with `source .venv/bin/activate`. Without uv, `python -m pip install -e ".[analysis,app,dev]"` also works, with unpinned versions.

The organoid data are R Seurat objects, so exporting them also needs R with SeuratObject. On Ubuntu:

```bash
sudo apt-get install -y r-base-core r-cran-seuratobject r-cran-matrix
```

## Reproducing the analysis

Run the tests and the linter (CI runs both on every push and pull request; install the git hooks once with `pre-commit install`):

```bash
pytest
ruff check .
```

Run individual stages, for example:

```bash
python -m drug_memory_atlas.cli audit GSE145356 GSE279162 GSE253739
python -m drug_memory_atlas.cli download --dataset GSE145356
python -m drug_memory_atlas.cli harmonize --dataset GSE145356
python scripts/run_gse145356_persistence.py
```

Or run the whole pipeline with Snakemake, which reruns only what is out of date:

```bash
snakemake -s workflows/Snakefile --directory . --cores 1
```

To compare a rerun with the committed tables, use `python scripts/compare_to_committed.py`.

**Reproducibility record.**
- 2026-11-14: a full end-to-end run reproduced all 49 result tables exactly (`reports/reproducibility_check.md`).
- 2026-12-14: after upgrading to pydeseq2 0.7 and scanpy 1.12, the full pipeline was rerun. 57 of 60 tables reproduce value for value; three pathway calls near FDR 0.05 changed, and the headline PDX projection is unchanged at reported precision (details in `PROJECT_STATUS.md`).
- The six largest GSE145356 tables (`de_*` and `persistence_genes`) are stored gzip-compressed as `.csv.gz`; pandas reads them directly.

**Resources.**
- The single-cell stages need up to about 10 GB of RAM.
- The organoid data are streamed from a 37 GB Zenodo archive, and only about 5 GB is kept (`scripts/stream_extract_archive.py`).
- Exporting the 2.4 GB MSS batch 2 Seurat object needed more than 15 GB of RAM, so a temporary swap file was used (decision D14).

## Data sources

| Dataset | Source | Licence / access |
|---|---|---|
| GSE145356 (CRC PDX, Rehman et al. 2021) | GEO | public |
| GSE279162, GSE253739 (WM989 melanoma, Schaff et al.) | GEO; barcodes in the GEO matrices | public |
| Oliveira et al. 2025 (CRC organoids) | Zenodo 11058999 (processed); EGA EGAD50000001495 (raw) | CC-BY-4.0; raw data controlled |
| MSigDB Hallmark 2024.1 | Broad Institute | as per MSigDB terms |

Every downloaded or derived file is recorded with its source URL and SHA-256 in `data/processed/provenance.jsonl`.

## Limitations

- **Small samples:** n = 1 sample per condition in all single-cell data, and no time-matched untreated controls.
- **PDX batches:** the PDX on-treatment and regrowth contrasts come from different sequencing batches (within-batch contrasts, decision D4), and the two vehicle groups differ along the treatment signature in a way sequencing depth does not explain (D19).
- **Different drugs:** studies use different drugs, so cross-study comparison is descriptive.
- **Project-specific scale:** the evidence scale (E0–E5) is specific to this project; no level implies epigenetic memory or causality.

The full list is in `docs/methodology.md` and in each results README.

## Citation and licence

Please cite this software with the metadata in [`CITATION.cff`](CITATION.cff) (GitHub shows a "Cite this repository" button), and cite the original data sources listed above. The code is released under the [MIT License](LICENSE).

This project was first developed in the `drug-memory-atlas/` folder of the DrugResponse-Omics-bioinformatics-pipeline repository and moved to its own repository on 2026-11-15 with its full commit history.
