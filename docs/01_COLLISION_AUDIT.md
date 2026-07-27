# 01 Literature-collision audit

Audit date: 2026-07-26  
Search horizon emphasized: 2024-01-01 through 2026-07-26  
Frozen question: `IBD/CD/UC × CRS/CRSwNP` with asthma, atopic dermatitis,
eosinophilic esophagitis, and blood eosinophil count used only as
bounded comparators or conditioning traits.

## Executive collision decision

**Pilot first; no fatal collision at Phase 0.**

- **Verified:** A 2025 bidirectional Mendelian-randomization (MR) paper already
  asked whether CRS and IBD are causal for one another. Its nominal inverse-
  variance-weighted results were positive for both directions, while CD and UC
  subtype analyses were null. It did not provide the bounded CRS-versus-CRSwNP
  architecture, local-sharing, colocalization, atopy-conditioning, or
  tissue/cell closure proposed here.
- **Verified:** A 2025 *Nature Communications* study has already mapped the
  shared and distinct genetics of asthma, CRSwNP, and CRSsNP in FinnGen and
  UKB. A 2026 medRxiv preprint has expanded CRS/CRSwNP discovery across six
  biobanks and completed extensive CRS-versus-CRSwNP functional follow-up.
  Therefore, a generic “new genes/pathways in CRS/CRSwNP” paper is occupied.
- **Verified:** No located paper completed the full bounded
  `IBD/CD/UC × CRS/CRSwNP` matrix with global plus local sharing,
  colocalization, explicit atopy/HLA/FUT2 sensitivity, and cross-tissue
  IBDverse/nasal-cell localization.
- **Plausible differentiator:** The publishable gap is not whether CRS is
  genetically interesting, but whether the observed clinical UC/CD–CRS
  comorbidity separates into a general mucosal-barrier component versus a
  polyp/type-2-atopy component.

Collision risk is **3/5 (material but differentiable)**. It becomes **5/5 and
Tier C** if all observed sharing is limited to already highlighted asthma/type
2 loci, HLA, or FUT2 with no IBD-subtype or CRS-versus-CRSwNP distinction.

## Post-analysis collision resolution

- **Verified:** the completed QDP did not collapse entirely to the occupied
  asthma/type-2 story. BACH2 and SMAD3 are explicitly retained as
  asthma-compatible context, whereas SH2B3 separates broad CRS/CRSsNP and
  ZFP90 separates UC/CRSwNP with IBDverse sc-eQTL triangulation.
- **Verified limitation:** the 2026 six-biobank preprint still creates material
  collision risk, and its full versioned summary statistics were not available
  for independent replication at the audit date.
- **Plausible manuscript position:** a global-null/local-positive,
  IBD-subtype-resolved statistical-genetics paper remains differentiable at B2.
  It must not be framed as discovery of a generic gut–sinus axis.
- **Speculative upgrade:** collision risk would fall only after independent
  reproduction of SH2B3 or ZFP90 and formal broader-atopy conditioning.

## Transcriptomic-extension collision resolution

- **Verified:** GSE36830, GSE136825, and related nasal datasets have already
  been reused in multiple generic DEG, hub-gene, immune-infiltration,
  machine-learning, and drug-repurposing papers. A manuscript centered on a
  new nasal DEG list, classifier, or docking exercise would be a high-risk
  collision and is excluded.
- **Verified:** the GSE136825 source study already reported interferon,
  host-defense, ciliary, extracellular-matrix, and inflammatory gene-set
  changes in CRSwNP. The current study therefore does not claim discovery of
  those pathways.
- **Verified:** the Liao atlas and the 2026 multi-biobank preprint already
  occupy generic nasal cell localization. Merely showing that candidate genes
  are expressed in epithelial or immune cells is insufficient novelty.
- **Plausible differentiator:** the admissible transcriptomic contribution is
  the explicitly defined one-way test of intestinal signatures in nasal data,
  performed with donor-level pseudobulk, explicit anatomical-site labels, one
  enrichment method, and declared multiplicity families. The key contrast
  is active versus uninflamed CD and CRSsNP breadth versus CRSwNP, not a generic
  CRS pathway catalogue.
- **Boundary:** the positive state layer is orthogonal to the four genetic
  loci because none of BACH2, SH2B3, SMAD3, or ZFP90 entered the consensus
  signatures. It cannot be marketed as locus-to-expression mediation.

## Direct and near-direct collisions

| Priority | Study | What is already occupied | What remains available | Evidence |
|---|---|---|---|---|
| 1 | Yuan et al., “Comparative genomic analysis reveals shared and distinct mechanisms of nasal polyps and chronic rhinosinusitis,” medRxiv 2026, DOI 10.64898/2026.04.07.26350325 | Six-biobank, multi-population GWAS of 17,046 CRSwNP cases and 97,519 overall-CRS cases; global/local CRS–CRSwNP comparison; colocalization; gSEM; functional annotation; nasal single-cell localization; proteome-wide MR | IBD/CD/UC were not the target; no bounded gut–nose comparison or IBD-specific atopy-conditioned component | **Verified** from the archived [HTML](literature/Yuan_2026_medRxiv_full.html), [PDF](literature/Yuan_2026_medRxiv_full.pdf), and [medRxiv record](https://www.medrxiv.org/content/10.64898/2026.04.07.26350325v1) |
| 2 | Saarentaus et al., *Nature Communications* 2025, DOI 10.1038/s41467-025-64847-4 | FinnGen+UKB GWAS of asthma, CRSwNP, and CRSsNP; 50 CRSwNP loci; detailed asthma-shared versus CRSwNP-specific analysis; fine-mapping and GTEx colocalization | IBD-specific sharing and the distinction between gut-linked barrier biology and type-2 airway biology were not tested | **Verified** from the [article](https://www.nature.com/articles/s41467-025-64847-4) and deposited accessions `GCST90652531`/`GCST90652532` |
| 3 | Liu & Huang, *Medicine* 2025, PMID 40922319 | Bidirectional two-sample MR between CRS and IBD/CD/UC; nominal IBD-level associations in both directions | Updated GWAS, phenotype subtyping, polygenic/local architecture, colocalization, overlap-aware conditional analysis, and orthogonal tissue/cell evidence | **Verified** from [PubMed](https://pubmed.ncbi.nlm.nih.gov/40922319/) |
| 4 | Wang et al., shared asthma/eosinophils–CRS genetics, PMID 40098143 | Genetic correlation and colocalization among asthma, eosinophils, CRS, and CRSwNP | Provides a required negative-control/conditioning framework rather than answering the IBD question | **Verified** from [PubMed](https://pubmed.ncbi.nlm.nih.gov/40098143/) |
| 5 | Lin et al., nationwide cohort, PMID 32886858 | IBD was associated with later CRS; reported effect was stronger for UC than CD | Genetics, polyp subtype, and mechanistic localization were absent | **Verified** from [PubMed](https://pubmed.ncbi.nlm.nih.gov/32886858/) |
| 6 | Kim et al., nationwide cohort 2022 | CRS predicted later UC but not CD; the UC association appeared in CRS without nasal polyps and not CRSwNP | Independent genetic explanation and explicit atopy separation remain open | **Verified** from the [full article](https://pmc.ncbi.nlm.nih.gov/articles/PMC9600918/) |
| 7 | Large aggregated EHR study 2024, PMCID PMC11610424 | Approximately fourfold co-prevalence of CRS and IBD, with a stronger UC than CD pattern | Aggregated EHR counts cannot establish genetic or biological sharing and did not resolve CRSwNP cleanly | **Verified** from the [full article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11610424/) |
| 8 | 2026 gut–sinus microbiome review | Broad gut–sinus-axis narrative and microbiome hypothesis | Does not test inherited shared architecture or IBD-subtype specificity | **Verified** from the [review](https://doi.org/10.3390/sinusitis10010005) |
| 9 | IBDverse cell-type-resolved genetics, *Nature* 2026 | Population-scale IBD single-cell atlas/eQTL/colocalization resource | Can provide orthogonal localization for genetically prioritized shared loci; it is a resource, not a collision | **Verified** from the [article](https://www.nature.com/articles/s41586-026-10627-z) and [IBDverse portal](https://www.ibdverse.info/) |
| 10 | Generic 2026 CRSwNP multi-omics/ML/MR papers | Repeated hub-gene, machine-learning, docking, and in-vitro epithelial-injury templates | These approaches cannot be used as independent proof; only locus-triggered, patient-aware orthogonal validation is admissible here | **Verified** example: [Frontiers in Immunology 2026](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1792878/abstract) |

## Pivotal 2026 preprint audit

- **Verified cohort composition:** FinnGen, UK Biobank, Million Veteran
  Program, All of Us, Genes & Health, and BioBank Japan; European, African,
  Admixed American, South Asian, and East Asian populations.
- **Verified phenotype caveat:** nasal-polyp codes were used as a proxy for
  CRSwNP; the overall-CRS endpoint is broader and likely mixes CRSwNP and
  CRSsNP in unknown proportions.
- **Verified result:** 96 genome-wide-significant loci for CRSwNP and 41 for
  overall CRS; reported liability-scale SNP heritability was higher for
  CRSwNP than overall CRS.
- **Verified access status:** the PDF states that generated GWAS data will be
  deposited in the GWAS Catalog after online publication. The files were not
  located in the 2026-07-25 nightly harmonized-file list.
- **Implementation classification:** `HOLD_DATA`, not Tier C. The currently
  public FinnGen, UKB, and GWAS Catalog sources allow a valid Phase 0.

## Data and literature differentiation contract

The project is publishably different only if it does all of the following:

1. Tests the bounded six-pair matrix rather than another unconstrained
   phenome-wide scan.
2. Treats ordinary CRS and CRSwNP as biologically non-equivalent and retains
   CRSsNP as a declared secondary subtype, never relabeling it as generic CRS.
3. Estimates global sharing only when heritability supports it, but continues
   to local/shared-locus tests when global correlation is weak.
4. Estimates or explicitly limits claims for sample overlap and shared
   controls.
5. Separates shared IBD–sinonasal signal from asthma, atopic dermatitis,
   eosinophilic esophagitis, and eosinophil-count liability.
6. Repeats all decisive locus conclusions after extended-HLA and FUT2
   sensitivity exclusions.
7. Uses colocalization and patient-level tissue/cell resources as orthogonal
   evidence; multiple algorithms on the same GWAS are not independent
   replication.

## Claims prohibited by collision audit

- “First evidence that CRS and IBD are causally related.”
- “First genetic study of CRS/CRSwNP.”
- “First demonstration that asthma and CRSwNP share genetics.”
- “A gut–nose axis is proven” from genetic correlation, MR, enrichment, or
  ligand–receptor predictions alone.
- A generic list of shared immune genes, especially BACH2, IL7R, RORA, SMAD3,
  TSLP, HLA, or FUT2, without subtype, colocalization, and atopy-sensitivity
  evidence.

## Collision stop-loss

Assign Tier C if either condition is met after technically valid analysis:

1. all stable signals are already-established asthma/type-2, HLA, or FUT2
   components and no IBD-subtype or CRS-versus-CRSwNP distinction remains; or
2. the result reduces to the 2025 nominal bidirectional MR claim without
   replicated global/local sharing or orthogonal localization.
