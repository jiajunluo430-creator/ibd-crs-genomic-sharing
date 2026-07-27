# 00 Data manifest

- Generated (UTC): `2026-07-27T15:51:11.725485+00:00`
- Designated project root: `F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP`
- Local acquisition records: **30**
- Verified ready or size-hashed: **30**
- Verified LAVA reference/software resources: **0/0**
- Present but unverified/active: **0**
- Missing/empty: **0**
- Verified third-round derived records: **12/12**
- External HOLD_DATA/NOT_LOCATED resources: **4**
- Secret policy: OpenGWAS credentials, if ever required, are read only from `OPENGWAS_JWT`; no token value is written to this project.

A file marked `PRESENT_UNVERIFIED_OR_PARTIAL` is a technical acquisition state, not biological evidence and not a C-tier decision.

## Core and local files

| Dataset | Phenotype | Role | Status | Bytes | MD5 | Local path |
|---|---|---|---|---:|---|---|
| IBD_GCST004131 | IBD | core | VERIFIED_READY | 302407129 | 46584bf329093ce9f2207e514c7e0144 | `data/raw/IBD_GCST004131/28067908-GCST004131-EFO_0003767.h.tsv.gz` |
| CD_GCST004132 | CD | core | VERIFIED_READY | 296840782 | 7ee7e8b2b89bbdec27fbf11bc9645184 | `data/raw/CD_GCST004132/28067908-GCST004132-EFO_0000384.h.tsv.gz` |
| UC_GCST004133 | UC | core | VERIFIED_READY | 299230653 | f22f8215e49dfd31d1e157a3588a47c6 | `data/raw/UC_GCST004133/28067908-GCST004133-EFO_0000729.h.tsv.gz` |
| CRS_FINNGEN_R12_J10_CHRONSINUSITIS | CRS | core | VERIFIED_READY | 815626865 | 1802088f2efe737a196658a62fb6ffd4 | `data/raw/CRS_FINNGEN_R12_J10_CHRONSINUSITIS/finngen_R12_J10_CHRONSINUSITIS.gz` |
| CRSWNP_FINNGEN_R12_J10_NASALPOLYP | CRSwNP_proxy | core_replication | VERIFIED_READY | 814090943 | a129e298b80d4e63f4f8111eed57ed74 | `data/raw/CRSWNP_FINNGEN_R12_J10_NASALPOLYP/finngen_R12_J10_NASALPOLYP.gz` |
| CRSWNP_META_GCST90652531 | CRSwNP | core | VERIFIED_READY | 198415251 | d323782a73b9d75ff19bfdcd6468356b | `data/raw/CRSWNP_META_GCST90652531/GCST90652531.h.tsv.gz` |
| CRSSNP_META_GCST90652532 | CRSsNP | secondary_subtype | VERIFIED_READY | 195445920 | 2740acc854fb3914c148ee28fe5a5789 | `data/raw/CRSSNP_META_GCST90652532/GCST90652532.h.tsv.gz` |
| CRS_UKB_GCST90018823 | CRS | core_replication | VERIFIED_READY | 636008947 | c020c473ee066850c93aa3c70e5a7c01 | `data/raw/CRS_UKB_GCST90018823/GCST90018823.h.tsv.gz` |
| CRS_UKB_COHORT_ARCHIVE | CRS_subtypes | independent_source_components | VERIFIED_SIZE_HASHED | 780390400 | b3c715a264737e9dbf36e6fcd7cc3f6f | `data/raw/CRS_UKB_COHORT_ARCHIVE/ASTCRSNP_ukb.tar.gz` |
| GCST90652531_META | CRSwNP | provenance | VERIFIED_SIZE_HASHED | 1592 | 29b5d5b316b1cc7c39e626bc951bddf1 | `data/source_metadata/GCST90652531.h.tsv.gz-meta.yaml` |
| GCST90652532_META | CRSsNP | provenance | VERIFIED_SIZE_HASHED | 1595 | 4ac5702a8f548dc0d327ee1a8bef668e | `data/source_metadata/GCST90652532.h.tsv.gz-meta.yaml` |
| GCST90018823_META | CRS | provenance | VERIFIED_SIZE_HASHED | 1000 | a21de14d303576e647991373bbb77b74 | `data/source_metadata/GCST90018823.h.tsv.gz-meta.yaml` |
| ASTHMA_META_GCST90652530 | asthma | comparator_atopy | VERIFIED_READY | 194770314 | c5d03b9882beaf6dce0825351e683978 | `data/raw/ASTHMA_META_GCST90652530/GCST90652530.h.tsv.gz` |
| GCST90652530_META | asthma | provenance | VERIFIED_SIZE_HASHED | 1557 | c734c186c705dbcc8df2dc79f5b64efb | `data/source_metadata/GCST90652530.h.tsv.gz-meta.yaml` |
| GCST004131_META | IBD | provenance | VERIFIED_SIZE_HASHED | 832 | bad28c134ea8811968fb92050ef18f78 | `data/source_metadata/GCST004131.h.tsv.gz-meta.yaml` |
| GCST004132_META | CD | provenance | VERIFIED_SIZE_HASHED | 821 | 3aa98353c5e584401be96baf4f2782b9 | `data/source_metadata/GCST004132.h.tsv.gz-meta.yaml` |
| GCST004133_META | UC | provenance | VERIFIED_SIZE_HASHED | 824 | e5704ed3e72f110933dbcda49c6d0a1d | `data/source_metadata/GCST004133.h.tsv.gz-meta.yaml` |
| FINNGEN_R12_MANIFEST | FinnGen_R12 | provenance | VERIFIED_SIZE_HASHED | 773612 | 3034fcfbf61bb1ba33a0efb3a36ac482 | `data/source_metadata/finngen_R12_manifest.tsv` |
| IBDVERSE_DGE_ARCHIVE | Crohn_disease | orthogonal_intestinal_differential_expression | VERIFIED_READY | 292385193 |  | `data/orthogonal/ibdverse/S-BSST2944_DGE.zip` |
| IBDVERSE_MULTITISSUE_ANNOTATION | IBD | orthogonal_metadata | VERIFIED_READY | 3967 |  | `data/orthogonal/ibdverse/IBDverse_multitissue_annotation.csv` |
| IBDVERSE_SC_EQTL_COLOC_ARCHIVE | IBD_CD_UC | orthogonal_intestinal_sc_eqtl_colocalization | VERIFIED_READY | 83213416 |  | `data/orthogonal/ibdverse/S-BSST2922_base_coloc.zip` |
| LIAO_2025_NASAL_EPITHELIAL_SEURAT | Control_CRSsNP_CRSwNP | orthogonal_nasal_epithelial_localization | VERIFIED_READY | 910434276 |  | `data/orthogonal/nasal_sc/Inhouse_scRNA_EpitheliumCells.rds` |
| LIAO_2025_NASAL_IMMUNE_SEURAT | Control_CRSsNP_CRSwNP | orthogonal_nasal_immune_localization | VERIFIED_READY | 1086916023 |  | `data/orthogonal/nasal_sc/Inhouse_scRNA_ImmuneCells.rds` |
| GSE36830_SERIES_MATRIX | Control_CRSsNP_CRSwNP | orthogonal_nasal_bulk_microarray | VERIFIED_READY | 3621123 |  | `data/orthogonal/nasal_bulk/GSE36830_series_matrix.txt.gz` |
| GPL570_ANNOTATION | array_annotation | orthogonal_nasal_bulk_annotation | VERIFIED_READY | 8471521 |  | `data/orthogonal/nasal_bulk/GPL570.annot.gz` |
| GSE179265_COUNTS | Control_CRSwNP | orthogonal_nasal_bulk_RNAseq_counts | VERIFIED_READY | 2875174 |  | `data/orthogonal/nasal_bulk/GSE179265_readcount_genename.txt.gz` |
| GSE179265_SERIES_MATRIX | Control_CRSwNP | orthogonal_nasal_bulk_metadata | VERIFIED_READY | 3057 |  | `data/orthogonal/nasal_bulk/GSE179265_series_matrix.txt.gz` |
| GSE136825_COUNTS | Control_CRSwNP | orthogonal_nasal_bulk_RNAseq_counts | VERIFIED_READY | 7825791 |  | `data/orthogonal/nasal_bulk/GSE136825_genecounts_20190903.txt.gz` |
| GSE136825_SERIES_MATRIX | Control_CRSwNP | orthogonal_nasal_bulk_metadata | VERIFIED_READY | 5420 |  | `data/orthogonal/nasal_bulk/GSE136825_series_matrix.txt.gz` |
| GSE13355_SERIES_MATRIX | psoriasis | orthogonal_nongut_inflammatory_control | VERIFIED_READY | 35921043 |  | `data/orthogonal/inflammatory_control/GSE13355_series_matrix.txt.gz` |

## Third-round derived LAVA assets

| Dataset | Role | Status | Bytes | SHA-256 | Local path |
|---|---|---|---:|---|---|
| LAVA_ASTHMA_TOTALN_INPUT | lava_conditioning_input | VERIFIED_READY | 7435026 | 7d78a6115a18c933387a2777386b47489f9e301073da6dc121ba069799b1949d | `data/processed/lava/sumstats/ASTHMA_META_totalN.lava.sumstats.gz` |
| LAVA_SAMPLE_OVERLAP_INTERCEPTS | ldsc_intercept_covariance_input | VERIFIED_READY | 320 | 8431ea08f1b8ed883b37a66293c74ae8b8dd21f2ada298b7552f5c9464fab07d | `data/processed/lava/lava_sample_overlap_intercepts.tsv` |
| LAVA_SAMPLE_OVERLAP_CORRELATIONS | lava_standardized_sampling_matrix | VERIFIED_READY | 596 | 2b52a4774521831e99c543452f7f5ff3e53d41c9905f1b4839e5455f02eeac64 | `data/processed/lava/lava_sample_overlap_correlations.tsv` |
| LAVA_SAMPLE_OVERLAP_SOURCES | sampling_matrix_provenance | VERIFIED_READY | 1132 | c1b7b2233ceee308815e5b98e3813e5af89050094f391017b7b9df878284e8fe | `data/processed/lava/lava_sample_overlap_sources.tsv` |
| LAVA_SAMPLE_OVERLAP_QC | sampling_matrix_quality_control | VERIFIED_READY | 1003 | 2046683acafcb88f40084acf260bc4a4488b0a9ae5a2733c36c3c861670d3cb2 | `data/processed/lava/lava_sample_overlap_qc.json` |
| LAVA_TARGETED_OVERLAP_ASTHMA_RAW | overlap_and_asthma_sensitivity_results | VERIFIED_READY | 8601 | 7e8f2cf2b5cefe3687c0fef09e5de362e16b8388760842a03423ba4c2640cf7a | `results/lava/lava_targeted_overlap_asthma_sensitivity.tsv` |
| LAVA_TARGETED_OVERLAP_ASTHMA_QC | overlap_and_asthma_sensitivity_qc | VERIFIED_READY | 429 | 8b9ff911f458da1d2af43ea052b689726a2409224390c529246c8ca156a7de87 | `results/lava/lava_targeted_overlap_asthma_qc.tsv` |
| LAVA_TARGETED_SENSITIVITY_SUMMARY | validated_sensitivity_summary | VERIFIED_READY | 2218 | 8fc5f66d9f101360914753130f9b5ba039707400f37d23f812a3e2a4ad2c06a8 | `results/lava/lava_targeted_sensitivity_summary.json` |
| TABLE_S16B_LAVA_CANDIDATE_FAMILY | candidate_targeted_secondary_family | VERIFIED_READY | 6087 | 34502dfbfcc7474a7057a4a050ae63da497aaeb2ccd8f5c284231d5b827a9df1 | `tables/Table_S16b_lava_candidate_targeted_family.tsv` |
| TABLE_S17_LAVA_BLOCK_GENES | complete_grch37_block_gene_annotation | VERIFIED_READY | 34304 | 15ba9cbcfeabc5ffac2b255ff00d8b356ea8c3a1243cec4affe1bd72a144a702 | `tables/Table_S17_full_lava_block_genes_grch37.tsv` |
| LAVA_BLOCK_ENSEMBL_RAW | raw_annotation_provenance | VERIFIED_READY | 69998 | b6aa0c502b8a9506da72633c59a244d65d8e26ee99b17da5fd9fdb42046ce11d | `results/lava/ensembl_grch37_lava_significant_blocks.json` |
| TABLE_S18_LAVA_OVERLAP_ASTHMA | publication_sensitivity_table | VERIFIED_READY | 7191 | 1dc817196d07dbd1af3b14b67851e79ff24d60834de6ae34889eeec7f8f7240a | `tables/Table_S18_lava_overlap_asthma_sensitivity.tsv` |

## LAVA reference resources

| Resource | Role | Status | Scope/version | Local path | Main limitation |
|---|---|---|---|---|---|

## External and orthogonal resources

| Resource | Category | Phenotype | Role | Access | Evidence | Main limitation |
|---|---|---|---|---|---|---|
| YUAN_2026_CRSwNP_GWAS | GWAS | CRSwNP | future_external_validation | HOLD_DATA | Verified | Public summary statistics promised to GWAS Catalog after online publication but not located as of 2026-07-26; nasal-polyp diagnosis is a proxy for CRSwNP. |
| YUAN_2026_OVERALL_CRS_GWAS | GWAS | overall_CRS | future_external_validation | HOLD_DATA | Verified | Public summary statistics promised after online publication but not located as of 2026-07-26; broad endpoint mixes polyp and non-polyp disease. |
| GBMI_CRS | GWAS | CRS | possible_replication | NOT_LOCATED | Verified | No public CRS or CRSwNP phenotype file was located in the released phase inventory. |
| MVP_CRS | GWAS | CRS_and_CRSwNP | possible_replication | HOLD_DATA | Plausible | No independent public MVP CRS summary-statistics release was located; cohort-level access may be controlled. |
| IBDVERSE_SC_EQTL | single_cell_eQTL | IBD | orthogonal_gene_and_cell_validation | PUBLIC_PROCESSED | Verified | Raw genotypes and some raw data remain controlled at EGA; source IBD GWAS overlaps the frozen IIBDGC studies. |
| IBDVERSE_TERMINAL_ILEUM | single_cell_expression | CD | orthogonal_tissue_and_cell_validation | PUBLIC_PROCESSED | Verified | Case and control composition and treatment effects require model-level inspection. |
| GSE235711_NASAL | scRNA_seq | CRS_subtypes | orthogonal_nasal_cell_validation | PUBLIC | Verified | Small study; paired and unpaired tissues must be modeled correctly; discovery independence is limited. |
| GSE276503_NASAL | scRNA_seq | CRSwNP | orthogonal_nasal_cell_validation | PUBLIC_PROCESSED | Verified | Processed data are public but raw data are restricted for privacy; multiple anatomical sites can confound disease contrasts. |
| GCST90652531_CRSwNP | GWAS | CRSwNP | core_discovery | PUBLIC_DOWNLOADING | Verified | FinnGen plus UK Biobank meta-analysis overlaps source-specific sinonasal datasets. |
| GCST90652532_CRSSNP | GWAS | CRSsNP | secondary_subtype | PUBLIC_DOWNLOADING | Verified | Not interchangeable with generic CRS; shares controls and cohorts with GCST90652531. |
| FINNGEN_R12_CRS | GWAS | CRS | core_discovery | PUBLIC_READY | Verified | Broad clinical code may include polyp and non-polyp disease. |
| FINNGEN_R12_NASAL_POLYP | GWAS | nasal_polyp_CRSwNP_proxy | source_validation | PUBLIC_DOWNLOADING | Verified | Nasal-polyp coding is not a perfect CRSwNP definition and overlaps the FinnGen component of the meta-analysis. |

## Interpretation boundary

- **Verified:** the Phase 0 core is technically feasible from public IIBDGC, FinnGen R12, and GWAS Catalog files.
- **Verified:** the 2026 six-biobank CRS/CRSwNP preprint is a collision and future validation source, but its promised summary statistics were not publicly located at the audit date.
- **Verified:** public processed IBDverse, nasal single-cell, and three nasal bulk resources were acquired with project-local hashes. Candidate genes and cross-organ signature rules were bounded in the analysis code and are fully reported; the verified local files and hashes are listed above.
- **Speculative:** no gut-to-nose causal axis is assumed from resource availability or genetic correlation alone.
