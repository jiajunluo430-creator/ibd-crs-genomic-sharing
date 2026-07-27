#!/usr/bin/env python3
"""Parse univariate LDSC logs and classify the prespecified h2-Z context."""

from __future__ import annotations

import csv
import json
import math
import re
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive project root")

MANIFEST = ROOT / "config/harmonization_manifest.tsv"
H2_ROOT = ROOT / "results/ldsc_h2"
OUT_TSV = ROOT / "results/ldsc_h2_results.tsv"
CONTEXT_JSON = ROOT / "results/sinonasal_h2_context.json"
MODES = ("n_eff_primary", "n_total_sensitivity")
CORE_OUTCOME_ROLES = {"core_crs", "core_crswnp"}


def extract(pattern: str, text: str, required: bool = True) -> tuple[float, ...] | None:
    match = re.search(pattern, text, flags=re.MULTILINE)
    if not match:
        if required:
            raise ValueError(f"Required LDSC pattern not found: {pattern}")
        return None
    return tuple(float(value) for value in match.groups())


with MANIFEST.open("r", encoding="utf-8", newline="") as handle:
    manifest = list(csv.DictReader(handle, delimiter="\t"))

rows: list[dict[str, object]] = []
for mode in MODES:
    for meta in manifest:
        log_path = H2_ROOT / mode / f"{meta['dataset_id']}.log"
        if not log_path.exists():
            continue
        text = log_path.read_text(encoding="utf-8")
        h2, h2_se = extract(
            r"^Total Observed scale h2:\s+([-+0-9.eE]+)\s+\(([-+0-9.eE]+)\)",
            text,
        )
        intercept, intercept_se = extract(
            r"^Intercept:\s+([-+0-9.eE]+)\s+\(([-+0-9.eE]+)\)", text
        )
        (lambda_gc,) = extract(r"^Lambda GC:\s+([-+0-9.eE]+)", text)
        (mean_chi2,) = extract(r"^Mean Chi\^2:\s+([-+0-9.eE]+)", text)
        ratio_values = extract(
            r"^Ratio:\s+([-+0-9.eE]+)\s+\(([-+0-9.eE]+)\)", text, required=False
        )
        (n_snps,) = extract(
            r"^After merging with regression SNP LD,\s+([0-9]+)\s+SNPs remain\.",
            text,
        )
        h2_z = h2 / h2_se if h2_se > 0 else math.nan
        rows.append(
            {
                "mode": mode,
                "dataset_id": meta["dataset_id"],
                "phenotype": meta["phenotype"],
                "role": meta["role"],
                "ancestry": meta["ancestry"],
                "n_cases": meta["n_cases"],
                "n_controls": meta["n_controls"],
                "n_total": meta["n_total"],
                "n_ldsc_snps": int(n_snps),
                "h2_observed": h2,
                "h2_se": h2_se,
                "h2_z": h2_z,
                "intercept": intercept,
                "intercept_se": intercept_se,
                "lambda_gc": lambda_gc,
                "mean_chi2": mean_chi2,
                "ratio": ratio_values[0] if ratio_values else "",
                "ratio_se": ratio_values[1] if ratio_values else "",
                "h2_z_ge_4": h2_z >= 4.0,
                "evidence_use": "primary_global" if h2_z >= 4.0 else "exploratory_global_only",
                "log_relpath": log_path.relative_to(ROOT).as_posix(),
            }
        )

fields = list(rows[0]) if rows else [
    "mode", "dataset_id", "phenotype", "role", "ancestry", "n_cases",
    "n_controls", "n_total", "n_ldsc_snps", "h2_observed", "h2_se",
    "h2_z", "intercept", "intercept_se", "lambda_gc", "mean_chi2",
    "ratio", "ratio_se", "h2_z_ge_4", "evidence_use", "log_relpath",
]
OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
with OUT_TSV.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

expected_core = [
    meta["dataset_id"] for meta in manifest if meta["role"] in CORE_OUTCOME_ROLES
]
primary = {
    str(row["dataset_id"]): row
    for row in rows
    if row["mode"] == "n_eff_primary"
}
evaluated = [dataset_id for dataset_id in expected_core if dataset_id in primary]
reliable = [
    dataset_id
    for dataset_id in evaluated
    if bool(primary[dataset_id]["h2_z_ge_4"])
]
complete = sorted(evaluated) == sorted(expected_core)
if not complete:
    evidence_class = "PENDING"
elif len(reliable) == len(expected_core):
    evidence_class = "PRIMARY_GLOBAL_ALLOWED"
else:
    evidence_class = "GLOBAL_EXPLORATORY_ONLY"

context = {
    "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    "rule": (
        "Observed-scale LDSC h2 Z >= 4 is required for global LDSC as primary "
        "evidence. Lower Z does not stop locus-level or orthogonal analyses."
    ),
    "threshold": 4.0,
    "expected_core_outcomes": expected_core,
    "evaluated_core_outcomes": evaluated,
    "reliable_core_outcomes": reliable,
    "complete_evaluation": complete,
    "global_rg_evidence_class": evidence_class,
    "biological_stop_authorized": False,
}
CONTEXT_JSON.write_text(json.dumps(context, indent=2) + "\n", encoding="utf-8")
print(json.dumps(context, indent=2))
