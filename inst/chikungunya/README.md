# Chikungunya case study

R Markdown workflows that reproduce the chikungunya analyses of the MetaVolcanoR manuscript. No sequencing reads are reprocessed. Counts come from recount3 and from count tables deposited in GEO, and the other inputs are differential-expression tables published by the original authors. The comments inside the scripts are in Portuguese.

After installing the package, the folder is at `system.file("chikungunya", package = "MetaVolcanoR")`.

## Order

| Step | File | What it does | Main outputs |
|---|---|---|---|
| 1 | `01_aguda_validacao_cronica.Rmd` | Acute-phase meta-analysis (northeastern Brazil and Nicaragua from recount3 with DESeq2, plus Feira de Santana), leave-one-study-out robustness, evaluation by subsampling and permutation of the Nicaraguan cohort, and chronic meta-analysis (Réunion, Itabuna, Rio D0) | `results_finais/` |
| 2 | `02_macrofagos.Rmd` | Macrophage meta-analysis (GSE193977, GSE182287, GSE186564) and the effect of the aberrant U937 study | `results_macrofagos_v2/` |
| 2b | `02b_macrofagos_sem_U937.Rmd` | Meta-analysis of the macrophage studies without and with GSE182287 (U937): REM, the with-versus-without comparison and Hallmark enrichment | `results_macrofagos_v3/` |
| 3 | `03_figuras.Rmd` | Fig. 2 and 3 and Online Resources 1 to 5 | `results_figuras/` |
| extra | `extra/comparacao_ferramentas.Rmd` | Comparison with metafor (HKSJ, DerSimonian–Laird) and metaRNASeq on the same subsamples. This analysis is not reported in the manuscript. | `results_comparacao/` |

Render each file from this folder, in order, for example with `rmarkdown::render("01_aguda_validacao_cronica.Rmd")`. Step 3 reads the outputs of steps 1, 2 and 2b.

The evaluation by subsampling in step 1 takes one to three hours. Set `par$rodar_validacao <- FALSE` to skip it.

## Inputs (`data/`)

| File | Source |
|---|---|
| `amostras_nicaragua_SRP109111.csv` | Patient, phase and technical replicate of the 172 runs of SRP109111 (GSE99992): 43 patients, paired acute and convalescent samples, two technical replicates each |
| `feira_acute_vs_control_TableS4.csv` | Table S4 of Fritsch et al. 2024 (*Genes* 15:1365): 363 genes, edgeR likelihood-ratio test |
| `reunion_cc_vs_ncc.csv` | Supplementary table of Gérardin et al. 2025, standardized to `Symbol, Log2FC, pvalue, SE, FDR`: 1,549 genes |
| `itabuna_cc_vs_rc.csv` | Supplementary table of Cerqueira-Silva et al. 2026, same columns: 13,582 genes |
| `rio_acute.csv` | Table S1a of Ramundo et al. 2025, acute-phase (D0) block, `Symbol, Log2FC, pvalue, FDR`: 83 genes |

The macrophage count tables are not stored here: `02_macrofagos.Rmd` downloads `GSE193977_RAW.tar`, `GSE182287_RAW.tar` and `GSE186564_RAW.tar` from GEO into `geo_chik/` the first time it runs.

Pass another folder with `params = list(data_dir = "...")` in `rmarkdown::render()`.

## Package version

Use MetaVolcanoR 1.0.3 or later, which includes the `fdr_method` argument. The manuscript's numbers were produced with msigdbr 26.2.0 (`collection`/`subcollection` arguments); other MSigDB releases can change the counts of significant sets slightly.
