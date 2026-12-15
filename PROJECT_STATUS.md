# Project Status

**Last updated:** 2026-12-15

## Summary

All planned primary analyses, sensitivity analyses, figures and the interactive app are complete. The full pipeline has been rerun under the current package versions (pydeseq2 0.7, scanpy 1.12): 57 of 60 result tables reproduce value for value, and the 3 that changed are pathway tables in which FDR values near 0.05 crossed the threshold (PR #10). A manuscript is in preparation and is kept outside this repository until submission.

## Completed work

| Stage | Output |
|---|---|
| Novelty assessment and literature matrix (23 entries, verified through Crossref), plus a documented Europe PMC search | `reports/novelty/` |
| Dataset feasibility audit against GEO sample metadata, full-text methods, Zenodo, figshare and the authors' code | `reports/data_audit/` |
| Analysis package: config, provenance ledger, verified downloads, GEO parsing, metadata schema, QC, depth equalisation, DESeq2 wrapper, persistence metrics, lineage decomposition, clone bootstrap, BH FDR, E0–E5 evidence rules, CLI | `src/drug_memory_atlas/` |
| Primary analyses: GSE145356 (CRC PDX), Oliveira 2025 (CRC organoids, three cohorts), GSE279162 and GSE253739 (melanoma, lineage-traced) | `reports/statistical_results/` |
| Replicate-level clonal selection from GSE279162 gDNA barcodes, with barcode linkage to the single-cell data | `reports/statistical_results/GSE279162_gDNA/` |
| Expression-matched pathway analysis (D15, D16) | `reports/statistical_results/pathways/` |
| Single-cell sensitivity analyses | `reports/statistical_results/sensitivity_singlecell/` |
| PDX batch sensitivity (D18) and vehicle-batch check (D19) | `reports/statistical_results/GSE145356/` |
| Publication figures 1–5 with legends | `reports/figures/` |
| Snakemake workflow; end-to-end reproducibility check | `workflows/Snakefile`, `reports/reproducibility_check.md` |
| Repository audit (clean installs with uv and pip) | `reports/repository_audit.md` |
| Streamlit app, deployed on Streamlit Community Cloud | `app/` |

**Tests:** 73 unit and app smoke tests pass, and `ruff check .` is clean (CI runs both on every push).

## Cross-study results

| Study | Design | Persistence after drug-free interval (projection) | Selection vs within-lineage | Max evidence |
|---|---|---|---|---|
| GSE145356, CRC PDX (bulk, n = 3) | CPT-11 on drug → regrowth | 0.14 (CI 0.01–0.29; robust 0.06–0.18) against the time-matched vehicle; about 0.55 against the other batch's vehicle (D19). 179 of 3,942 genes still significant | n/a | E3 (batch caveat) |
| Oliveira, MSS organoid, Exp 1 (2-week holiday) | 4 targeted inhibitors | Trametinib 0.42, MK-2206 0.41, KU 0.15, capivasertib ~0 | Selection ≤ 0.04 despite strong clonal selection (trametinib) | E2 |
| Oliveira, MSI organoid, Exp 2 (3 weeks drug-free) | ERKi, oxaliplatin | ERKi 0.82–0.89; oxaliplatin 0.13 | Uninformative (~10 clones) | E2 |
| Oliveira, MSS organoid, Exp 2 | ERKi, oxaliplatin | ERKi 0.24–0.45; oxaliplatin 0.50–0.94 | Uninformative (3–16 clones) | E2 |
| GSE279162, melanoma (n = 1/arm) | Cisplatin/doxorubicin + 2-week holiday | Shift 7–10 vs noise 2.0 (no on-drug sample) | Selection 0.27 (cisplatin), 0.01 (doxorubicin) | E2 |
| Pathways (Hallmark; D15–D16 corrected) | PDX + organoids | PDX: TNF-α/NF-κB, hypoxia, apoptosis persistently down (E3), plus pancreas beta cells persistently up (E3, borderline); proliferation programs reversed. Organoid: OXPHOS up (trametinib), hypoxia up (MK-2206). **No E4.** | | E3 |
| GSE253739, melanoma sequential (n = 1) | Round 1 → round 2, incl. cisplatin → cisplatin | n/a (no untreated sample) | Selection −0.12 to 0.22; fates concordant after cisplatin, drug-specific after DabTram | exploratory |

**Overall pattern (descriptive):**
1. Expression persistence after withdrawal ranges from about 0 to about 0.9. It is **drug- and model-specific**; there is no chemotherapy vs targeted-therapy rule (oxaliplatin: 0.13 in MSI, 0.50–0.94 in MSS).
2. Where clone complexity allows the decomposition (melanoma; MSS Exp 1), strong clonal selection coexists with expression shifts that are mostly within-lineage.
3. After correcting for a global expression-dependent shift (D15–D16), **no pathway is reproduced across independent studies**. Earlier E4 calls were artefacts of that shift.

## Reproducibility record

- **2026-11-14:** full Snakemake rerun; all 49 result tables at the time reproduced exactly (`reports/reproducibility_check.md`).
- **2026-12-12:** repository audit found that the pandas 3 upgrade broke the Pathways app page; pandas is held below 3 (`reports/repository_audit.md`).
- **2026-12-14:** GSE145356 rerun under pydeseq2 0.7 / scanpy 1.12. The projection is unchanged at reported precision (0.1385, CI 0.0065–0.2878; previously 0.1386, CI 0.0081–0.2872); the responsive gene set moved from 3,889 to 3,942 genes (PR #9).
- **2026-12-14:** all remaining stages rerun under the same versions. 57 of 60 tables reproduce value for value; three pathway calls changed near FDR 0.05, so the PDX count of persistent pathways is now 4, with pancreas beta cells flagged as borderline (PR #10).

## Open issues and limitations

- Single-cell datasets have n = 1 per condition, so evidence there is exploratory.
- No time-matched untreated controls in the single-cell data.
- PDX persistence is reference-dependent (D19): 0.14 against the time-matched vehicle, about 0.55 against the batch-A vehicle. The vehicle shift is not explained by sequencing depth, and the data cannot tell whether it is technical or biological.
- PDX batch × treatment interaction bounded (D18, `GSE145356/batch_sensitivity.json`): at most 0.22 under a common batch factor; 0.70 relative to the batch-B on-drug (resistant) arm.
- GSE253739: the methods give two trametinib doses (2.5 nM and 2.5 µM).
- Su et al. 2026: no data accession located.

## Next steps

1. Repeat the end-to-end run on a second machine.
2. Read the remaining closest studies in full (the untreated-control preprint, 10.21203/rs.3.rs-11337829/v1; Mfonfu et al. 2026).
3. Check whether the gastro-oesophageal organoid data (10.1101/2025.07.29.667467) are public; that preprint independently reports NF-κB staying down after chemotherapy.
4. Finalise the manuscript and archive a tagged release on Zenodo.
