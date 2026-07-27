# Reproducible environment

Verified through 2026-07-27. All generated project assets are constrained to:

`F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP`

The original Windows workflow used a hard root check so that acquisition and
analysis writes remained inside the designated project directory. Public users
should adapt the root constant to an explicitly chosen local project directory.

## Runtime

| Component | Verified version/path |
|---|---|
| R | R 4.5.2 (2025-10-31 ucrt) |
| Rscript | `D:\APP\R-4.5.2\bin\Rscript.exe` |
| R platform | `x86_64-w64-mingw32` |
| Python | 3.13.0 |
| Project Python | `.venv\Scripts\python.exe` |
| NumPy | 2.4.4 |
| pandas | 3.0.3 |
| SciPy | 1.17.1 |
| PowerShell | 7.6.4 Core |
| LDSC | CBIIT `ldsc39` Python-3 branch, script masthead 3.0.1, commit `6c673952cee74bd5c57aef1555a03b1c015399a0` |
| LDSC EUR reference | Broad/Alkes `eur_w_ld_chr`, archived by Zenodo DOI `10.5281/zenodo.8182036` |
| LAVA | 0.1.5, official repository commit `4738b097bf929ec8af40225c196c57d46d3d8a22` |
| LAVA LD reference | official UK Biobank v1.1 binary LD reference from 100,000 unrelated European-ancestry participants |

This is not the upstream bulik/ldsc v1.0.1 release. It is the CBIIT Python-3
port at the exact commit above; the local `ldsc.py` masthead reports 3.0.1
(`setup.py` reports 3.0.2). Python 3.13 emits harmless `SyntaxWarning`
messages for historical backslash sequences in the help strings. The
executable analyses complete and write numeric results; these warnings are
retained in logs rather than suppressed.

## Versioned analysis packages

Python dependencies are pinned in [`requirements.txt`](requirements.txt).

| Package | Verified version | Role |
|---|---:|---|
| bitarray | 3.9.2 | local LDSC genotype/LD utilities |
| NumPy | 2.4.4 | numerical operations |
| pandas | 3.0.3 | tabular analysis |
| SciPy | 1.17.1 | distributions and log-sum-exp |
| matplotlib | 3.11.0 | PDF/SVG/PNG figure generation |
| pdfplumber | 0.11.10 | auditable extraction of the pivotal 2026 preprint |

R dependencies and their roles are recorded in
[`R/required_packages.tsv`](R/required_packages.tsv). Verified versions were:
`coloc` 5.2.3, `data.table` 1.18.2.1, `R.utils` 2.13.0, `Seurat` 5.4.0,
`SeuratObject` 5.3.0, `Matrix` 1.7.5, `edgeR` 4.8.2, and `jsonlite` 2.0.0.
Transcriptomic extensions additionally used `limma` 3.66.0, `fgsea` 1.36.2,
`org.Hs.eg.db` 3.22.0, and `AnnotationDbi` 1.72.0. Project-installed R
packages are loaded from `R/library` before the user library. LAVA and its
`matrixsampling` and `keep` dependencies are isolated in `software/Rlib`.

## Statistical conventions

- Primary case-control sample size: effective N,
  `4 / (1 / N_case + 1 / N_control)`.
- Sensitivity sample size: total N.
- SNP set: common European HapMap3/1000 Genomes LDSC reference SNPs.
- Autosomes only; biallelic non-ambiguous SNPs; unresolved duplicates removed.
- The primary chr6 LD-score reference file already excludes the extended
  MHC/HLA at GRCh37 chr6:25-34 Mb; harmonized summary statistics were
  restricted to this primary reference SNP set. An archived alternative chr6
  file containing 3,122 MHC rows was not used.
- Source MAF at least 0.01 when available; INFO at least 0.90 when available.
- LDSC intercept estimated, not constrained.
- Core multiplicity family: the six bounded IBD/CD/UC by CRS/CRSwNP global
  correlations, BH-FDR at 0.05.
- A sinonasal h2 Z below 4 downgrades global LDSC to exploratory evidence; it
  does not authorize a biological stop.

## Reproduction order

Run from PowerShell. The acquisition scripts reuse existing verified files;
the raw GWAS and nasal single-cell inputs are large, so a clean rerun should
allow substantial disk space and download time.

```powershell
$root = 'F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP'
Set-Location -LiteralPath $root

# Python environment and dated literature audit
& "$root\.venv\Scripts\python.exe" -m pip install -r "$root\requirements.txt"
& "$root\.venv\Scripts\python.exe" "$root\scripts\00_extract_preprint_evidence.py"

# Core public data, manifest, and harmonization
& "$root\scripts\01_acquire_core_data.ps1"
& "$root\.venv\Scripts\python.exe" "$root\scripts\02_build_data_manifest.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\04_harmonize_for_ldsc.py"

# Effective-N primary and total-N scale sensitivity
& "$root\scripts\05_munge_ldsc.ps1"
& "$root\scripts\05_munge_ldsc.ps1" -TotalNSensitivity
& "$root\scripts\06_run_ldsc_h2.ps1" -Mode both
& "$root\.venv\Scripts\python.exe" "$root\scripts\07_parse_ldsc_h2.py"
& "$root\scripts\08_run_ldsc_rg.ps1" -Mode both
& "$root\.venv\Scripts\python.exe" "$root\scripts\09_parse_ldsc_rg.py"

# Official LAVA reference, total-N inputs, and six pair-specific runs
# The repository state is retained in software\LAVA at the commit listed above.
& "$root\scripts\49_acquire_lava_reference.ps1"
& "$root\scripts\50_prepare_lava_reference.ps1"
& "$root\.venv\Scripts\python.exe" "$root\scripts\50_prepare_lava_sumstats.py"
# Run one pair first as a smoke test, then resume/complete all six.
& "$root\scripts\53_run_lava_core_pairs.ps1" `
    -PairIds IBD__CRS_FINNGEN -MaxParallel 1
& "$root\scripts\53_run_lava_core_pairs.ps1" -MaxParallel 2
& "$root\.venv\Scripts\python.exe" "$root\scripts\51_summarize_lava_results.py"

# Candidate-family multiplicity, overlap/asthma sensitivity, and full block genes
& "$root\.venv\Scripts\python.exe" "$root\scripts\54_build_lava_sampling_matrix.py"
& 'D:\APP\R-4.5.2\bin\Rscript.exe' "$root\scripts\55_run_lava_targeted_sensitivity.R"
& "$root\.venv\Scripts\python.exe" "$root\scripts\56_annotate_lava_significant_blocks.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\57_summarize_lava_targeted_sensitivity.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\52_make_lava_figure.py"

# Candidate local screen, R numerical reproduction, and source/subtype context
& "$root\.venv\Scripts\python.exe" "$root\scripts\10_screen_local_coloc.py"
& 'D:\APP\R-4.5.2\bin\Rscript.exe' "$root\scripts\12_validate_coloc_with_r.R"
& "$root\.venv\Scripts\python.exe" "$root\scripts\13_validate_robust_intervals.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\14_annotate_frozen_intervals.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\17_evaluate_atopy_specificity.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\18_build_shared_credible_sets.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\19_annotate_frozen_lead_variants.py"

# Orthogonal intestinal and nasal evidence
& "$root\scripts\15_acquire_orthogonal_expression.ps1"
& "$root\.venv\Scripts\python.exe" "$root\scripts\02_build_data_manifest.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\16_analyze_ibdverse_candidates.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\22_analyze_ibdverse_coloc.py"

$epi = "$root\data\orthogonal\nasal_sc\Inhouse_scRNA_EpitheliumCells.rds"
$imm = "$root\data\orthogonal\nasal_sc\Inhouse_scRNA_ImmuneCells.rds"
& 'D:\APP\R-4.5.2\bin\Rscript.exe' "$root\scripts\23_inspect_nasal_seurat.R" epithelial $epi
& 'D:\APP\R-4.5.2\bin\Rscript.exe' "$root\scripts\23_inspect_nasal_seurat.R" immune $imm
& 'D:\APP\R-4.5.2\bin\Rscript.exe' "$root\scripts\24_analyze_nasal_candidate_expression.R" epithelial $epi
& 'D:\APP\R-4.5.2\bin\Rscript.exe' "$root\scripts\24_analyze_nasal_candidate_expression.R" immune $imm

# Nasal bulk and genome-wide donor-level single-cell extension
& "$root\scripts\29_acquire_nasal_bulk.ps1"
& "$root\.venv\Scripts\python.exe" "$root\scripts\30_inspect_nasal_bulk.py"
& 'D:\APP\R-4.5.2\bin\Rscript.exe' "$root\scripts\31_analyze_nasal_bulk.R"
& 'D:\APP\R-4.5.2\bin\Rscript.exe' "$root\scripts\32_analyze_nasal_genomewide_pseudobulk.R" epithelial $epi
& 'D:\APP\R-4.5.2\bin\Rscript.exe' "$root\scripts\32_analyze_nasal_genomewide_pseudobulk.R" immune $imm
& 'D:\APP\R-4.5.2\bin\Rscript.exe' "$root\scripts\33_test_cross_organ_transcriptomic_signatures.R"

# Integrated tables, figures, feasibility audit, and generated reports
& "$root\.venv\Scripts\python.exe" "$root\scripts\25_build_integrated_evidence.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\26_make_figures.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\27_audit_downstream_feasibility.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\34_build_transcriptomic_deliverables.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\35_make_transcriptomic_figures.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\11_build_phase0_reports.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\02_build_data_manifest.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\28_validate_deliverables.py"
```

The Human Genomics revision package is reproduced after the core analyses with
the following deterministic extension. It reuses the verified data objects
above and does not repeat acquisition. The third-round LAVA inputs, sampling
matrix, raw/summary sensitivity results, and Tables S16b–S18 are size- and
SHA-256-audited in `00_DATA_MANIFEST.tsv`.

```powershell
# Correlation-aware transcriptomic robustness and precision audits
& 'D:\APP\R-4.5.2\bin\Rscript.exe' "$root\scripts\44_major_revision_transcriptomic_robustness.R"
& "$root\.venv\Scripts\python.exe" "$root\scripts\45_major_revision_genetic_precision_audit.py"
& 'D:\APP\R-4.5.2\bin\Rscript.exe' "$root\scripts\42_extract_nasal_sc_figure_data.R"
& "$root\.venv\Scripts\python.exe" "$root\scripts\47_build_major_revision_tables.py"

# Six main figures, five supplementary figures, and the graphical abstract
& "$root\.venv\Scripts\python.exe" "$root\scripts\26_make_figures.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\46_make_major_revision_figures.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\52_make_lava_figure.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\63_make_vector_graphical_abstract.py"
# The final graphical abstract is code-drawn vector art with live text and no
# embedded SVG/PDF raster object.
& "$root\.venv\Scripts\python.exe" `
  "$env:USERPROFILE\.codex\skills\illustrator-editable-scientific-figures\scripts\qc_vector_figure.py" `
  --svg "$root\figures\graphical_abstract\Graphical_Abstract_Human_Genomics_920x300_v5_vector.svg" `
  --pdf "$root\figures\graphical_abstract\Graphical_Abstract_Human_Genomics_920x300_v5_vector.pdf" `
  --expected-panels A `
  --json-out "$root\figures\qc\major_revision\Graphical_Abstract_v5_vector.vector_qc.json"
& "$env:USERPROFILE\.codex\skills\illustrator-editable-scientific-figures\scripts\illustrator_open_qc.ps1" `
  -SvgPath "$root\figures\graphical_abstract\Graphical_Abstract_Human_Genomics_920x300_v5_vector.svg" `
  -JsonOut "$root\figures\qc\major_revision\Graphical_Abstract_v5_vector.illustrator_qc.json"

# Text QA, submission documents, rendered-page QA, and final package
& "$root\.venv\Scripts\python.exe" "$root\scripts\38_human_genomics_text_qa.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\39_build_human_genomics_submission.py"
& "$root\scripts\40_render_docx_with_word.ps1" `
  -InputDocx 'submission\Human_Genomics\Human_Genomics_Manuscript.docx' `
  -OutputDirectory 'outputs\human_genomics_submission\render_major_revision\manuscript' `
  -SkipFieldUpdate
& "$root\scripts\40_render_docx_with_word.ps1" `
  -InputDocx 'submission\Human_Genomics\Human_Genomics_Main_Tables.docx' `
  -OutputDirectory 'outputs\human_genomics_submission\render_major_revision\main_tables' `
  -SkipFieldUpdate
& "$root\scripts\40_render_docx_with_word.ps1" `
  -InputDocx 'submission\Human_Genomics\Human_Genomics_Title_Page.docx' `
  -OutputDirectory 'outputs\human_genomics_submission\render_major_revision\title_page' `
  -SkipFieldUpdate
& "$root\scripts\40_render_docx_with_word.ps1" `
  -InputDocx 'submission\Human_Genomics\Human_Genomics_Cover_Letter.docx' `
  -OutputDirectory 'outputs\human_genomics_submission\render_major_revision\cover_letter' `
  -SkipFieldUpdate
& "$root\scripts\40_render_docx_with_word.ps1" `
  -InputDocx 'submission\Human_Genomics\Human_Genomics_Figure_Legends.docx' `
  -OutputDirectory 'outputs\human_genomics_submission\render_major_revision\figure_legends' `
  -SkipFieldUpdate
& "$root\scripts\40_render_docx_with_word.ps1" `
  -InputDocx 'submission\Human_Genomics\additional_files\Additional_file_6_supplementary_figures.docx' `
  -OutputDirectory 'outputs\human_genomics_submission\render_major_revision\supplementary_figures' `
  -SkipFieldUpdate
& "$root\.venv\Scripts\python.exe" "$root\scripts\49_rendered_document_qc.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\41_finalize_human_genomics_package.py"
& "$root\.venv\Scripts\python.exe" "$root\scripts\28_validate_deliverables.py"
```

Microsoft Word COM is the validated document renderer for this release. A
global LibreOffice 26.2.4.2 installation was detected but was not used because
its `bootstrap.ini`/PNG rendering path failed validation after restart.

Each final SVG/PDF pair was additionally checked with
`qc_vector_figure.py` from the
`illustrator-editable-scientific-figures` workflow. Every final SVG was then
opened through Adobe Illustrator with `illustrator_open_qc.ps1`; the retained
JSON reports require live text, zero placed/raster items, no SVG image elements,
no PDF image XObjects, and no Type 3 fonts. Figure-specific structural reports
are stored in `figures/qc/major_revision/` or beside the supplementary SVGs.

Dataset and pair subsets can be supplied with repeatable/list-valued
`-Dataset` and `-Pair` arguments while downloads are still landing. Existing
valid munged, h2, and rg outputs are reused unless `-Force` is supplied where
supported. [`scripts/20_run_ukb_asthma_ldsc.ps1`](scripts/20_run_ukb_asthma_ldsc.ps1)
is an incremental wrapper for rerunning only the UKB broad-CRS and asthma
additions; it is redundant in a clean all-dataset run.

Scripts 14 and 19 query Ensembl GRCh37 endpoints when their cached outputs are
absent. Data acquisition scripts use only destinations that resolve below the
designated F-drive root and record size/hash checks.

`scripts/33_test_cross_organ_transcriptomic_signatures.R` is deterministic in
the historical workflow (`fgseaMultilevel`, `nproc=1`). The transcriptomic family
definitions, gene-set membership, eligible tests, and both family/global BH
values are serialized rather than reconstructed from manuscript prose.

## Secrets and access

The current public-data route does not require OpenGWAS authentication. If a
later validation explicitly requires OpenGWAS, credentials must be read only
from the process environment variable `OPENGWAS_JWT`. Token values must never
be echoed, serialized, added to URLs, embedded in code, or written to logs or
reports.
