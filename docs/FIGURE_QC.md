# Figure quality control

## Final figure set

The submission contains six main figures, five supplementary figures, and one
920 × 300 px graphical abstract.

| Item | Scientific role | Panels |
|---|---|---:|
| Figure 1 | phenotype matrix, analysis flow, and evidence boundaries | 1 |
| Figure 2 | global LDSC estimates, subtype/source context, asthma context, and formal LAVA results | 4 |
| Figure 3 | subtype, source, asthma, and candidate-block context | 3 |
| Figure 4 | representative local association and colocalization intervals | 4 |
| Figure 5 | IBDverse intestinal expression, eQTL triangulation, and complete interval genes | 3 |
| Figure 6 | nasal-bulk breadth and correlation-aware bulk/single-cell robustness | 4 |
| Figure S1 | SNP-heritability audit | 1 |
| Figure S2 | colocalization-prior sensitivity | 1 |
| Figure S3 | complete formal LAVA scan, candidate-targeted family, and overlap/asthma sensitivity | 4 |
| Figure S4 | nasal-bulk differential-expression landscapes | 4 |
| Figure S5 | nasal epithelial/immune single-cell localization and pseudobulk | 5 |
| Graphical abstract | continuous intestinal–local-genome–nasal boundary synthesis | 1 |

The former seventh main figure was moved to Supplementary Figure S5. Its
obsolete quality-control records are retained for provenance but it is not
included in the submission map or archive.

## Journal-style editing

- Figure-wide report titles, secondary report headers, and bottom footers were
  removed.
- Necessary local labels were retained, including dataset accession, tissue,
  contrast, modality, and panel letter.
- Bulk and single-cell evidence remain explicit in Figure 6 and are shown in
  detail in Supplementary Figures S4 and S5.
- Figure legends carry methodological detail; the canvases contain only the
  information needed to interpret plotted data.
- The graphical abstract was rebuilt as one continuous intestinal mucosa–local
  genome–nasal mucosa scene. It contains no cards, dashboard panels, or
  decorative/semantically undefined circular element. To align with current
  publisher image policy, the final version is fully code-drawn vector art
  with no generated or embedded raster illustration.

## Vector and Illustrator audit

All six main figures, all five supplementary figures, and the graphical
abstract passed the
machine-readable vector reports:

- SVG text remains live (25–160 text elements per figure) and PDF files
  contain only Type 0/CIDFontType2 fonts,
  with no Type 3 fonts;
- no SVG image elements or PDF image XObjects are present;
- Adobe Illustrator opened every final SVG with nonzero text frames and zero
  placed or raster items;
- no duplicate IDs, duplicate clip paths, or abnormal paths were detected.

Every main and supplementary asset passed explicit semantic-group checks for
all expected panels. Each panel contains editable axis, data, label, legend,
annotation, and panel groups. Illustrator text-frame counts matched the SVG
live-text counts; placed-item and raster-item counts were zero.

The graphical abstract contains one complete semantic panel with axis, data,
label, legend, and annotation groups. Its SVG contains 25 live-text elements
and no image elements; its PDF contains no Type 3 font and no image XObject.
Adobe Illustrator reopened the SVG with 25 text frames, zero placed items, and
zero raster items. The deterministic drawing script and both vector and
Illustrator-open QC reports are included in the reproducibility bundle.

Machine-readable reports are stored in `figures/qc/major_revision/` for the
main figures and graphical abstract, and beside each SVG in
`figures/supplementary/` for the supplementary figures.

## Visual audit

The final PNG previews were inspected at full-figure and panel scale after the
last regeneration. Figure 2's report-style bottom note was removed; Figure 3
now reports asthma-conditioned denominators among estimable rows and identifies
the two unavailable estimates in its legend. Figure 5 label spacing, Figure 6
legend clipping, Supplementary Figure S3 panel-C labeling, and
graphical-abstract small-text readability and bottom-field contrast were
corrected before final export.
Dataset and contrast labels remain readable without figure-wide titles.
Supplementary Figure S4 names each bulk dataset and contrast. Supplementary
Figure S5 labels the Liao 2025 nasal atlas and separates epithelial and immune
UMAPs from donor-level pseudobulk volcano plots, avoiding legend overflow while
preserving single-cell provenance.

## Interpretation boundary

The figures show weak global sharing, statistically heterogeneous formal local
correlations, selected candidate convergence, asthma-conditioned attenuation,
intestinal functional triangulation, nasal tissue responses, and cell-state
localization. They do not depict a causal gene assignment, independent
replication of nested IBD/CD rows, proven atopy independence, cell migration,
or directional gut-to-nose signalling.
