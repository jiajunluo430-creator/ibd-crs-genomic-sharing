# IBD–CRS genomic sharing

Reproducibility materials for:

> Bounding the evidence for inflammatory bowel disease–chronic
> rhinosinusitis genomic sharing: subtype-dependent local candidates without
> cross-organ transcriptional specificity

This repository contains the versioned analysis scripts, final
machine-readable tables, submission figures, source manifests, environment
notes, and quality-control records used for the Human Genomics submission.
Raw third-party GWAS and transcriptomic data are not redistributed.

## Evidence summary

- None of six bounded IBD/CD/UC × broad-CRS/CRSwNP global genetic
  correlations survived false-discovery-rate correction.
- Genome-wide LAVA analysis retained 5 of 1,980 pair-by-block tests at three
  CRSwNP blocks.
- A selected 10-test candidate family retained 6 FDR-positive rows; all 10
  local-correlation estimates were positive, with the strongest convergence
  at the SMAD3 block. This is selection-conditioned evidence, not independent
  replication.
- After asthma conditioning, 0 of 8 estimable candidate rows and 3 of 5
  discovery rows retained within-family FDR, supporting locus-specific rather
  than blanket atopy sensitivity.
- Correlation-aware bulk and donor-level single-cell analyses did not support
  an active-CD-specific cross-organ transcriptional program.

The repository does not establish a causal gene, directional gut-to-nose
signalling, a replicated IBD–CRS locus, or a universally atopy-independent
mechanism.

## Repository layout

| Path | Contents |
|---|---|
| `scripts/` | Python, R, and PowerShell analysis and audit scripts |
| `tables/main/` | Five final main tables in TSV format |
| `tables/supplementary/` | Final machine-readable supplementary tables |
| `figures/main/` | Six final main figures in PDF, SVG, and PNG |
| `figures/supplementary/` | Five supplementary figures in PDF, SVG, and PNG |
| `figures/graphical_abstract/` | Fully vector graphical abstract |
| `results/` | Selected result summaries and LAVA audit outputs |
| `docs/` | Data manifest, environment, claim boundaries, and figure QC |
| `RELEASE_MANIFEST.tsv` | Per-file byte counts and SHA-256 checksums |

## Data access

The analyses use public or controlled-access resources identified in
`docs/00_DATA_MANIFEST.md` and `DATA_AVAILABILITY.md`. Users must obtain each
source from its original repository and comply with the source-specific terms.
No OpenGWAS token or other credential is stored in this repository.

## Reproduction

The validated local environment used R 4.5.2 and Python 3.13. Detailed package
and command information is in `docs/ENVIRONMENT.md`. Most scripts define a
project-root constant near the top; users reproducing the workflow elsewhere
should update that root or adapt it to their local checkout before execution.

The final validation entry points are:

```powershell
python scripts/38_human_genomics_text_qa.py
python scripts/28_validate_deliverables.py
```

The scientific analyses require the upstream data and reference files listed
in the manifest; the repository is not intended to trigger automatic
third-party data downloads without the user's authorization.

## Version

Initial public reproducibility release: `v1.0.0` (27 July 2026).

## Citation

Until a journal DOI is available, cite this repository using
`CITATION.cff`. The citation metadata will be updated after publication.

## License status

No blanket license is asserted for third-party data or derived resources.
See `LICENSE_NOTICE.md` before reuse.
