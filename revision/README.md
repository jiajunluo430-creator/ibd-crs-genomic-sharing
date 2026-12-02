# Code accompanying the Human Genomics revision

This directory contains the code for the revised article *Global and local genetic correlations between inflammatory bowel disease and chronic rhinosinusitis*. It includes a portable runner, the fixed phenotype-pair windows and cached public GRCh37 Ensembl annotations. The original project files are available under [tag v1.0.1](https://github.com/jiajunluo430-creator/ibd-crs-genomic-sharing/tree/v1.0.1).

## Two ways to use the code

To reproduce Figure 6 from the revised supplementary workbook, install the packages in `requirements.txt` and run the following command. This route needs no GWAS or genotype files.

```text
python figure6.py Supplementary_Tables.xlsx reproduced_figures
```

To reproduce the genetic analyses, point `--project` at the populated original analysis project. The v1.0.1 repository supplies the original scripts and acquisition documentation. The raw consortium GWAS, reference genotypes and intermediate all-gene expression results must be obtained or regenerated separately. The public source-code checkout by itself is insufficient. Use the original scripts to populate `config`, `data`, `results`, `software` and `tables` as in the original analysis. The input map below describes what each stage reads and produces.

| Stage | Required input | Main outputs in the separate work directory |
|---|---|---|
| selection | Original 601 windows and 5,409 prior rows, interval and LAVA registries, harmonized phenotype-pair files in `data/processed/locus` | `local/aligned_supports.tsv`, `regions.tsv`, `targets.tsv`, original HapMap3 H4 weights |
| local | LAVA summary statistics and sample intercept matrices in `data/processed/lava`, 22 UKB v1.1 LD files and the LAVA GRCh37 block definitions | Complete overlap-adjusted scan, same-object unconditioned/conditioned estimates, PC and intercept scenarios, finite/attempted BH families |
| local-summary | Per-chromosome outputs from local, original local scan and the two LDSC sample-size settings | `local/full.tsv`, `models.tsv`, `families.tsv`, `triad_stress.tsv`, `main_stress.tsv`, `matrices.tsv`, `h2_table.tsv` |
| dense | Selected pair-specific boundaries, five full GWAS at the source paths in `config/harmonization_manifest.tsv`, UCSC coordinate chain | `dense/summary.tsv`, `grid.tsv`, `dense_variants.tsv`, source-coverage counts, independent R ABF checks |
| ld | Dense variants, original harmonized SNP data, 1000 Genomes Phase 3 genotypes and population membership, PLINK 1.9, UKB reference | Cross-window LD, H4 weight membership in LAVA blocks, LD diagnostics and SuSiE components and pair posteriors for S07/S08/S09/S11/S06. The optional seed check uses the existing chromosome 10 PC result. |
| annotation | Dense leads, fixed Ensembl GRCh37 annotation, IBDverse GWAS–eQTL and terminal-ileum DE archives, original nasal bulk and donor-level DE outputs | `dense/gene_summary.tsv`, matched eQTL and expression tables. The original fry, camera and psoriasis results are reused. |

The configuration for `check` and `all` requires the following external paths. These settings can be supplied as CLI flags or the named environment variables.

| Option | Resource |
|---|---|
| `--chain` / `HG_CHAIN` | [UCSC hg19-to-hg38 chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz) |
| `--eur-plink` / `HG_EUR_PLINK` | Directory of `1000G.EUR.QC.<chr>.bed/.bim/.fam` from the [stratified LDSC reference archive](https://doi.org/10.5281/zenodo.8292725), with 489 European reference individuals |
| `--pop-panel` / `HG_POP_PANEL` | [1000 Genomes Phase 3 population labels](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel). Match by sample ID. |
| `--gtf` / `HG_GTF` | [Ensembl release 75 GRCh37 GTF](https://ftp.ensembl.org/pub/release-75/gtf/homo_sapiens/Homo_sapiens.GRCh37.75.gtf.gz) |
| `--plink` / `HG_PLINK` | PLINK 1.9 executable for the signed-LD decoder comparison |
| `--rscript` / `HG_RSCRIPT` | Rscript from the study R 4.5.2 installation |

From the code folder, set the reference paths above and run the following commands, substituting the populated project and a separate work directory. The runner reads the original project. It writes new statistical outputs under `local` and `dense` within the work directory. Completed chromosome fits are reused on restart. Use a fresh work directory after changing a reference, GWAS input or setting.

```text
python run_revision.py check --project PATH_TO_ORIGINAL_PROJECT --output PATH_TO_REVISION_WORK
python run_revision.py all --project PATH_TO_ORIGINAL_PROJECT --output PATH_TO_REVISION_WORK
python assemble_supplement.py --project PATH_TO_ORIGINAL_PROJECT --local-results PATH_TO_REVISION_WORK/local --dense-results PATH_TO_REVISION_WORK/dense --output EMPTY_SUPPLEMENT_DIRECTORY
```

The last command also works directly from the saved aggregate results. It constructs the base workbook (55 worksheets) and three tab-separated gzip files. The final workbook adds seven worksheets and has 62 sheets including Contents. Table identifiers in the base workbook are retained.

## Final sensitivity analyses

The matching script reads the S2a and S2c tables in the supplied supplementary workbook. It fixes 20,000 draws and seed 20261202. Counts from both thresholds, match distances, ranked neighbours and the full count distributions are saved as TSV files. The liability script uses the S1b cohort counts and the populated project's original munged GWAS, European LD scores and LDSC 3.0.1 library. It preserves the original Z scores and missing values. The LD script reads the local-stage outputs and the distributed UK Biobank resource using LAVA 0.1.5. Use an existing output directory for the R command.

```text
python matched_regions.py BASE_WORKBOOK.xlsx RESULTS
python liability.py --project PROJECT --workbook BASE_WORKBOOK.xlsx --out RESULTS
Rscript --vanilla retained_ld.R PROJECT LOCAL_STAGE_OUTPUT RESULTS
python matched_figure.py RESULTS FIGURE_DIRECTORY
python figure1.py PROJECT FIGURE_DIRECTORY
python supplement_tables.py BASE_WORKBOOK.xlsx RESULTS tables.json
node workbook.mjs tables.json Supplementary_Tables.xlsx
```

The analysis scripts can also read S1b, S2a and S2c from the submitted 62-sheet workbook. To assemble all worksheets from scratch, use the base workbook produced by `assemble_supplement.py` as the first input to `supplement_tables.py`. The Excel exporter uses Node.js with `@oai/artifact-tool` installed. The TSV analyses and plotting scripts do not require that package. Figure 1 uses ReportLab and Arial; its two font files can be specified with `--regular-font` and `--bold-font`. The prevalence assumptions and literature identifiers are in the liability script and in Table S1e.

## Environment and interpretation

The tested workstation used Python 3.13.0, R 4.5.2, LAVA 0.1.5, coloc 5.2.3, susieR 0.14.2 and data.table 1.18.2. The earlier expression analyses used limma 3.66.0 and edgeR 4.8.2. `requirements.txt` records the installed Python versions. LAVA uses its original UKB reference for local correlation. The external multi-signal reference uses signed dosage LD from Europeans for bowel phenotypes and weighted FIN/GBR references for CRSwNP. The LD eigendecomposition is taken directly from the signed matrix. Roundoff at numerical zero and simulation-based LAVA confidence limits can vary by numerical library.

The selection file contains 18 phenotype-specific records, including overlapping windows, and is used only to check the regenerated boundaries. Ensembl responses are referenced by rsID so the consequence lookup can be reproduced if live annotations change. Software and third-party resources retain their original terms. The selected-region results use the original GWAS and should be interpreted with the limitations described in the article.

We checked the accessible source files and R packages, regenerated the selected windows and their aligned lead alleles, and recomputed the BH and sample-size summaries from saved model outputs. The portable assembly reproduced the submitted worksheet values and the decompressed contents of all three machine-readable tables. Figure 6 reproduced pixel for pixel from the workbook. These checks reused the completed LAVA and SuSiE model fits.

