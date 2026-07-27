#!/usr/bin/env python3
"""Build LDSC-intercept sampling matrices for targeted LAVA sensitivity.

The raw matrix follows the official LAVA sample-overlap vignette: univariate
LDSC intercepts form the diagonal and cross-trait LDSC intercepts form the
off-diagonal. LAVA standardizes the selected submatrix with cov2cor().
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError(f"Refusing to write outside {EXPECTED}")

H2 = ROOT / "results" / "ldsc_h2_results.tsv"
RG = ROOT / "results" / "ldsc_rg_results.tsv"
OUT_DIR = ROOT / "data" / "processed" / "lava"
RAW_OUT = OUT_DIR / "lava_sample_overlap_intercepts.tsv"
COR_OUT = OUT_DIR / "lava_sample_overlap_correlations.tsv"
SOURCE_OUT = OUT_DIR / "lava_sample_overlap_sources.tsv"
QC_OUT = OUT_DIR / "lava_sample_overlap_qc.json"

DATASET_TO_PHENO = {
    "IBD_GCST004131": "IBD",
    "CD_GCST004132": "CD",
    "UC_GCST004133": "UC",
    "CRS_FINNGEN_R12_J10_CHRONSINUSITIS": "CRS_FINNGEN",
    "CRSWNP_META_GCST90652531": "CRSWNP_META",
    "ASTHMA_META_GCST90652530": "ASTHMA_META",
}
PHENOS = list(DATASET_TO_PHENO.values())


def atomic_tsv(frame: pd.DataFrame, path: Path, *, index: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + ".tmp")
    frame.to_csv(temp, sep="\t", index=index, na_rep="NA")
    temp.replace(path)


def atomic_json(payload: dict, path: Path) -> None:
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    temp.replace(path)


h2 = pd.read_csv(H2, sep="\t")
h2 = h2[h2["mode"].eq("n_eff_primary")].copy()
rg = pd.read_csv(RG, sep="\t")
rg = rg[
    rg["mode"].eq("n_eff_primary")
    & rg["analysis_status"].eq("OK")
].copy()

raw = pd.DataFrame(np.nan, index=PHENOS, columns=PHENOS, dtype=float)
source_rows: list[dict[str, object]] = []
for dataset_id, phenotype in DATASET_TO_PHENO.items():
    row = h2[h2["dataset_id"].eq(dataset_id)]
    if len(row) != 1:
        raise ValueError(f"Expected one primary h2 row for {dataset_id}")
    intercept = float(row.iloc[0]["intercept"])
    se = float(row.iloc[0]["intercept_se"])
    raw.loc[phenotype, phenotype] = intercept
    source_rows.append(
        {
            "phenotype_1": phenotype,
            "phenotype_2": phenotype,
            "ldsc_intercept": intercept,
            "ldsc_intercept_se": se,
            "source": "univariate LDSC",
            "pair_id": phenotype,
        }
    )

for row in rg.itertuples(index=False):
    if (
        row.trait1_id not in DATASET_TO_PHENO
        or row.trait2_id not in DATASET_TO_PHENO
        or not np.isfinite(float(row.cross_trait_intercept))
    ):
        continue
    first = DATASET_TO_PHENO[row.trait1_id]
    second = DATASET_TO_PHENO[row.trait2_id]
    value = float(row.cross_trait_intercept)
    se = float(row.cross_trait_intercept_se)
    raw.loc[first, second] = value
    raw.loc[second, first] = value
    source_rows.append(
        {
            "phenotype_1": first,
            "phenotype_2": second,
            "ldsc_intercept": value,
            "ldsc_intercept_se": se,
            "source": "cross-trait LDSC",
            "pair_id": row.pair_id,
        }
    )

required_triads = []
for ibd_trait in ("IBD", "CD", "UC"):
    for sinonasal in ("CRS_FINNGEN", "CRSWNP_META"):
        triad = [ibd_trait, sinonasal, "ASTHMA_META"]
        if not np.isfinite(raw.loc[triad, triad].to_numpy(dtype=float)).all():
            raise ValueError(f"Incomplete sampling matrix for triad {triad}")
        required_triads.append(triad)

diagonal = np.diag(raw.to_numpy(dtype=float))
correlation = pd.DataFrame(
    raw.to_numpy(dtype=float) / np.sqrt(np.outer(diagonal, diagonal)),
    index=raw.index,
    columns=raw.columns,
)
for phenotype in PHENOS:
    correlation.loc[phenotype, phenotype] = 1.0

for triad in required_triads:
    eigenvalues = np.linalg.eigvalsh(
        correlation.loc[triad, triad].to_numpy(dtype=float)
    )
    if eigenvalues.min() <= 0:
        raise ValueError(
            f"Non-positive-definite sampling correlation for {triad}: "
            f"{eigenvalues}"
        )

atomic_tsv(raw, RAW_OUT, index=True)
atomic_tsv(correlation, COR_OUT, index=True)
atomic_tsv(
    pd.DataFrame(source_rows).sort_values(
        ["phenotype_1", "phenotype_2"]
    ),
    SOURCE_OUT,
)
atomic_json(
    {
        "status": "PASS",
        "method": (
            "Official LAVA vignette approach: univariate and cross-trait "
            "LDSC intercepts, standardized by cov2cor within each selected "
            "phenotype subset."
        ),
        "raw_matrix": RAW_OUT.relative_to(ROOT).as_posix(),
        "correlation_matrix": COR_OUT.relative_to(ROOT).as_posix(),
        "phenotypes": PHENOS,
        "required_complete_triads": required_triads,
        "maximum_absolute_off_diagonal_sampling_correlation": float(
            np.nanmax(
                np.abs(
                    correlation.to_numpy(dtype=float)
                    - np.eye(len(correlation))
                )
            )
        ),
    },
    QC_OUT,
)
print(QC_OUT.read_text(encoding="utf-8"))
