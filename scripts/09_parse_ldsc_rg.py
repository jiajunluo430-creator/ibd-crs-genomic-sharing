#!/usr/bin/env python3
"""Parse bivariate LDSC logs and apply BH-FDR within frozen families."""

from __future__ import annotations

import csv
import math
import re
from pathlib import Path


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive project root")

PAIR_MANIFEST = ROOT / "config/rg_pair_manifest.tsv"
RG_ROOT = ROOT / "results/ldsc_rg"
OUT = ROOT / "results/ldsc_rg_results.tsv"
MODES = ("n_eff_primary", "n_total_sensitivity")


def value(pattern: str, text: str, required: bool = True) -> tuple[float, ...] | None:
    match = re.search(pattern, text, flags=re.MULTILINE)
    if not match:
        if required:
            raise ValueError(f"Missing LDSC pattern: {pattern}")
        return None
    return tuple(float(part) for part in match.groups())


def last_value(
    pattern: str, text: str, required: bool = True
) -> tuple[float, ...] | None:
    matches = re.findall(pattern, text, flags=re.MULTILINE)
    if not matches:
        if required:
            raise ValueError(f"Missing LDSC pattern: {pattern}")
        return None
    match = matches[-1]
    if isinstance(match, str):
        match = (match,)
    return tuple(float(part) for part in match)


def bh_adjust(p_values: list[float]) -> list[float]:
    n = len(p_values)
    order = sorted(range(n), key=p_values.__getitem__)
    adjusted = [math.nan] * n
    running = 1.0
    for reverse_rank, index in enumerate(reversed(order), start=1):
        rank = n - reverse_rank + 1
        running = min(running, p_values[index] * n / rank)
        adjusted[index] = min(1.0, running)
    return adjusted


with PAIR_MANIFEST.open("r", encoding="utf-8", newline="") as handle:
    pair_rows = list(csv.DictReader(handle, delimiter="\t"))

rows: list[dict[str, object]] = []
for mode in MODES:
    for pair in pair_rows:
        log_path = RG_ROOT / mode / f"{pair['pair_id']}.log"
        if not log_path.exists():
            continue
        text = log_path.read_text(encoding="utf-8")
        status = "OK"
        error_message = ""
        try:
            if "ERROR computing rg" in text:
                error_match = re.search(r"ERROR computing rg.*", text)
                raise ValueError(
                    error_match.group(0) if error_match else "ERROR computing rg"
                )
            rg, rg_se = value(
                r"^(?:rg|Genetic Correlation):\s+([-+0-9.eE]+)\s+\(([-+0-9.eE]+)\)",
                text,
            )
            (z_score,) = value(r"^(?:z|Z-score):\s+([-+0-9.eE]+)", text)
            (p_value,) = value(r"^[Pp]:\s+([-+0-9.eE]+)", text)
            intercept_values = last_value(
                r"^Intercept:\s+([-+0-9.eE]+)\s+\(([-+0-9.eE]+)\)",
                text,
                required=False,
            )
            gencov_values = value(
                r"^Total Observed scale gencov:\s+([-+0-9.eE]+)\s+\(([-+0-9.eE]+)\)",
                text,
                required=False,
            )
        except (ValueError, TypeError) as exc:
            status = "ERROR"
            error_message = str(exc).replace("\t", " ").replace("\n", " ")[:500]
            rg = rg_se = z_score = p_value = math.nan
            intercept_values = None
            gencov_values = None
        rows.append(
            {
                **pair,
                "mode": mode,
                "analysis_status": status,
                "error_message": error_message,
                "rg": rg,
                "se": rg_se,
                "z": z_score,
                "p": p_value,
                "q_bh_family": math.nan,
                "fdr_significant": False,
                "gencov": gencov_values[0] if gencov_values else "",
                "gencov_se": gencov_values[1] if gencov_values else "",
                "cross_trait_intercept": (
                    intercept_values[0] if intercept_values else ""
                ),
                "cross_trait_intercept_se": (
                    intercept_values[1] if intercept_values else ""
                ),
                "log_relpath": log_path.relative_to(ROOT).as_posix(),
            }
        )

families = sorted({(str(row["mode"]), str(row["family"])) for row in rows})
for mode, family in families:
    indices = [
        index
        for index, row in enumerate(rows)
        if row["mode"] == mode
        and row["family"] == family
        and row["analysis_status"] == "OK"
        and math.isfinite(float(row["p"]))
    ]
    if not indices:
        continue
    adjusted = bh_adjust([float(rows[index]["p"]) for index in indices])
    for index, q_value in zip(indices, adjusted):
        rows[index]["q_bh_family"] = q_value
        rows[index]["fdr_significant"] = q_value < 0.05

fields = [
    "mode", "pair_id", "family", "trait1_id", "trait2_id", "role",
    "overlap_assumption", "analysis_status", "error_message", "rg", "se",
    "z", "p", "q_bh_family", "fdr_significant", "gencov", "gencov_se",
    "cross_trait_intercept", "cross_trait_intercept_se", "log_relpath",
]
OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

print(f"WROTE {OUT} rows={len(rows)}")
