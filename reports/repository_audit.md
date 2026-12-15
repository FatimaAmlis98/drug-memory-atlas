# Repository audit (2026-12-12)

Final repository audit: does a fresh checkout install and pass its checks by following the README?

## What was run

On a fresh clone of `main` (448bd56, after PRs #3 and #4), Linux, Python 3.12:

| Check | Command | Result on `main` | Result on this branch |
|---|---|---|---|
| Locked install | `uv sync --locked --extra analysis --extra app --extra dev` | OK | OK |
| Lint | `uv run ruff check .` | clean | clean |
| Tests | `uv run pytest` | **1 failed**, 66 passed | 67 passed |
| CLI entry points | `python -m drug_memory_atlas.cli --help`, `dma --help` | OK | OK |
| Unpinned install (README fallback) | `pip install -e ".[analysis,app,dev]"` in a new venv | n/a | 67 passed |

## Finding: pandas 3 broke `main`

PR #4 (Dependabot) upgraded pandas 2.3.3 → 3.1.1. CI on `main` has failed since that merge.

- In pandas 3, `Series.astype(str)` keeps missing values as `NaN` instead of turning them into the string `"nan"`.
- `app/pages/4_Pathways.py` sorted the evidence levels, 21 of which are missing, so the Pathways page crashed (`'<' not supported between instances of 'str' and 'float'`).
- The same change affects other `astype(str)` calls, for example `bh_by_family` (`"|".join` fails on `NaN`) and condition labels built in `scripts/run_oliveira_persistence.py`. Those could fail or silently relabel samples when the pipeline is rerun.

Fix on this branch:
1. Hold pandas below 3 (`pandas>=2.2,<3`, lock back to 2.3.3), so the result tables keep being produced by the version that made them.
2. Make the Pathways page ignore missing evidence levels (works under pandas 2 and 3).
3. Tell Dependabot to skip pandas major updates until the code is ported.

## Not yet checked

PR #4 also moved **pydeseq2 0.5.4 → 0.7.0** and **scanpy 1.11.5 → 1.12.6**. The committed result tables were made with the older versions. Rerunning GSE145356 (the headline E3 result) with `scripts/compare_to_committed.py` would confirm they still reproduce. That rerun needed network access to NCBI GEO, which the audit environment did not have. It was completed on 2026-12-14: the projection is unchanged at reported precision (see `PROJECT_STATUS.md` and `reports/reproducibility_check.md`).
