# 02 Phase 0 and major-revision results

## Bounded phenotype matrix

The discovery matrix remains IBD, Crohn disease, and ulcerative colitis crossed
with broad chronic rhinosinusitis and chronic rhinosinusitis with nasal polyps.
CRSsNP, FinnGen nasal polyps, UK Biobank broad CRS, and asthma are subtype,
source, or comparator analyses. Atopic dermatitis, eosinophilic esophagitis,
and blood eosinophils were not added as discovery phenotypes.

## Data and heritability

- Thirty local acquisition records are verified or size-hashed, including the
  paired GSE13355 psoriasis inflammatory-control dataset.
- The five core traits have SNP-heritability Z scores above 8 under the
  effective-sample-size primary analysis.
- The extended MHC was excluded upstream; *FUT2* ±1 Mb was excluded during
  interval prioritization.
- IBD, CD, and UC share participants and controls. FinnGen and UK Biobank
  components recur across several sinonasal outcomes and are not independent
  validation samples.

## Global genetic correlation

All six core effective-N LD Score regression analyses completed. Genetic
correlations ranged from −0.071 to 0.073, and none survived BH correction
(all q≥0.532).

The 80%-power minimum detectable absolute correlation was 0.140–0.199.
Therefore, the correct conclusion is “no detectable global correlation at the
available precision,” not “no genetic sharing.”

## Formal local genetic correlation

LAVA 0.1.5 used the official UK Biobank v1.1 European binary LD reference and
2,495 standard GRCh37 blocks per pair. Across the six core pairs, 1,980 finite
bivariate tests passed the primary paired local-heritability gate.

- Five pair-block rows survived BH correction across the full six-pair family.
- The five rows represented three physical blocks, all involving CRSwNP.
- Four correlations were negative and one was positive.
- The chr5 and chr10 blocks produced nested IBD and CD estimates and therefore
  are not independent replication.
- Complete Ensembl GRCh37 annotation contains 116 records across the three
  blocks. The chr5 block spans IBD5 and a type 2 cytokine cluster; chr9
  contains *JAK2*; chr10 contains *ZNF365*, *JMJD1C*, *NRBF2*, *REEP3*, and
  *EGR2*. Membership is positional context, not causal-gene assignment.
- No broad-CRS block survived the full family.
- Ten candidate-supporting pair-block combinations were testable. Six passed
  the selected 10-test secondary-family FDR, all 10 rho estimates were
  positive, and the six-block exact sign test gave P=0.03125.
- The *SMAD3* block was positive for IBD/CD/UC–CRSwNP
  (rho=0.787/0.747/0.634; targeted q=0.00199/0.00371/0.0335) alongside
  selected single-causal PP4≈1.000.
- LDSC-intercept sample-overlap adjustment preserved 15/15 directions;
  maximum |Δrho| was 0.0446.
- Asthma-conditioned FDR was 0/8 among estimable candidate-family rows and 3/5
  for the discovery-selected rows; 13/15 partial correlations were estimable,
  with two candidate rows unavailable.
- Three attempted rows produced non-finite correlations and remain logged as
  technical outcomes, not biological negatives.

The supported architecture is global-weak/local-heterogeneous. It is not proof
of genome-wide cancellation, independent replication, causal direction, or
atopy independence. Candidate-targeted and single-causal estimands converge
most strongly at *SMAD3*, but this is selected evidence rather than
independent confirmation.

## Candidate local sharing

The bounded nine-setting single-causal screen yielded seven robust
phenotype-pair regions that collapsed to four physical intervals:

- chr6/*BACH2*;
- chr12/*SH2B3*;
- chr15/*SMAD3*;
- chr16/*ZFP90* region.

These are candidate shared intervals under a sparse HapMap3-overlap model. They
are not fine-mapped causal loci. A complete GRCh37 interval audit identified
111 gene records and confirmed that *CDH1*, *CDH3*, *ESRP2*, *NFATC3*,
*SLC7A6*, and *PRMT7* also lie within the chr16 interval.

## Source, subtype, and asthma context

- *BACH2* and *SMAD3* are CRSwNP/nasal-polyp weighted and strongly compatible
  with asthma sharing.
- *SH2B3* is weighted toward broad CRS/CRSsNP; its matched broad-CRS–asthma
  PP4 is 0.00162.
- *ZFP90* is weighted toward UC–CRSwNP.
- UK Biobank broad CRS produced 0/12 strong local checks. This source-directional
  negative result is not independent replication of the FinnGen/UKB
  CRSwNP meta-analysis.
- Formal LAVA asthma-conditioned residual analysis was completed for selected
  rows; no estimable candidate-targeted row retained FDR. Broader atopy conditioning was
  not available.

## Intestinal functional evidence

IBDverse disease-expression rows localize *BACH2*, *SH2B3*, and *SMAD3* to
specific intestinal immune states. The interval-matched single-cell eQTL audit
found 113 supporting rows for *ZFP90*; every row exactly matched the *ZFP90*
eGene, spanning 22 eQTL leads and 28 cell types, with maximum PP4=0.927.
Because the IBD GWAS signal is reused, this is functional triangulation rather
than independent genetic replication.

## Nasal bulk and single-cell evidence

Three bulk cohorts contributed nine contrasts and 36 bounded candidate-gene
tests. Two *SH2B3* polyp-versus-control tests passed correction, but both
confounded disease with anatomical site and showed the opposite direction to
active-CD intestinal macrophages. No anatomically matched bulk candidate test
survived correction.

The Liao nasal atlas contains 21,833 epithelial and 32,775 immune cells from 20
samples. Donor-level pseudobulk analyses completed 19 epithelial and 48 immune
cell-type contrasts without model failures. No candidate-gene test survived
compartment-wide correction (epithelial 0/26; immune 0/12), although genome-wide
basal-cell and CD8 tissue-resident-memory responses provide descriptive disease
context. Across the full gene-set arm, only 1/806 single-cell tests passed, and
the psoriasis control passed 0/172 across `fry` and `camera`; these nulls
therefore indicate low sensitivity rather than biological absence.

## Correlation-aware transcriptomic robustness

The historical gene-permutation analysis is retained only as an audit because
it treated correlated genes as exchangeable. The primary sample-level
directional `fry` analysis produced:

- strict active-CD: 1/102 passes;
- strict uninflamed-CD: 0/75 passes;
- Fisher exact P=1.0.

Competitive `camera` produced 0/102 versus 0/75 passes. Across 1,000 paired
size-matched draws, zero exact activity-specific comparisons had P<0.05.
Relaxed signatures yielded 0/102 active-CD versus 2/102 uninflamed-CD passes.
Four of the five family-FDR `fry` positives arose from the single matched-site
GSE136825 contrast with 1,481/16,479 FDR-positive genes; the relaxed
uninflamed result was stronger than the strict active result. Paired GSE13355
psoriasis signatures produced 2/8 nasal-bulk `fry` passes despite having half
as many opportunities as strict active CD (1/16). These results do not support
an active-CD-specific gut–nose transcriptional axis.

## Current decision

The project remains tier B, strengthened by formal local correlation and
selected candidate convergence. It does not meet the A-tier requirements for
independent replication, multi-signal fine-mapping, broader-atopy residual
effects, or mechanistic closure. The
appropriate manuscript is a falsification-oriented methodological genomics
study with global-weak/local-heterogeneous genetics and orthogonal tissue and
cell-state context.
