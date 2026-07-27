#!/usr/bin/env python3
"""Major-revision audits for global precision and locus interpretation."""

from __future__ import annotations

import csv
import json
import math
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED_ROOT = Path(
    r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP"
).resolve()
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to read or write outside the frozen F-drive root")

RESULTS = ROOT / "results"
TABLES = ROOT / "tables"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(
    path: Path,
    rows: list[dict[str, object]],
    fieldnames: list[str] | None = None,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        if not rows:
            raise ValueError(f"Cannot infer columns for empty table: {path}")
        fieldnames = list(rows[0])
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def normal_cdf(value: float) -> float:
    return 0.5 * (1.0 + math.erf(value / math.sqrt(2.0)))


def two_sided_power(effect: float, se: float) -> float:
    critical = 1.959963984540054
    noncentrality = effect / se
    return (
        1.0
        - normal_cdf(critical - noncentrality)
        + normal_cdf(-critical - noncentrality)
    )


def build_global_precision_table() -> list[dict[str, object]]:
    rg_rows = read_tsv(RESULTS / "ldsc_rg_results.tsv")
    core = [
        row
        for row in rg_rows
        if row["mode"] == "n_eff_primary"
        and row["family"] == "core_global_six"
        and row["role"] == "primary"
        and row["analysis_status"] == "OK"
    ]
    if len(core) != 6:
        raise RuntimeError(f"Expected six frozen core rg rows, found {len(core)}")
    z_80 = 0.8416212335729143
    z_975 = 1.959963984540054
    output: list[dict[str, object]] = []
    for row in core:
        rg = float(row["rg"])
        se = float(row["se"])
        output.append(
            {
                "pair_id": row["pair_id"],
                "trait1_id": row["trait1_id"],
                "trait2_id": row["trait2_id"],
                "rg": rg,
                "se": se,
                "ci95_lower": rg - z_975 * se,
                "ci95_upper": rg + z_975 * se,
                "p_value": float(row["p"]),
                "q_bh_core_six": float(row["q_bh_family"]),
                "minimum_detectable_abs_rg_80pct_power":
                    (z_975 + z_80) * se,
                "power_if_true_abs_rg_0_10": two_sided_power(0.10, se),
                "power_if_true_abs_rg_0_15": two_sided_power(0.15, se),
                "power_if_true_abs_rg_0_20": two_sided_power(0.20, se),
                "overlap_assumption": row["overlap_assumption"],
                "interpretation": (
                    "Null estimate with confidence interval and explicit "
                    "minimum-detectable effect; absence of significance is "
                    "not evidence that modest global sharing is absent."
                ),
            }
        )
    write_tsv(TABLES / "Table_S11_global_rg_precision.tsv", output)
    return output


def build_full_interval_gene_table() -> list[dict[str, object]]:
    with (RESULTS / "ensembl_grch37_frozen_intervals.json").open(
        "r", encoding="utf-8"
    ) as handle:
        source = json.load(handle)
    registry = {
        row["interval_id"]: row
        for row in read_tsv(RESULTS / "robust_interval_registry.tsv")
    }
    nominated = {
        row["interval_id"]: row["gene"]
        for row in read_tsv(TABLES / "Table_3_integrated_robust_loci.tsv")
    }
    output: list[dict[str, object]] = []
    seen: set[tuple[str, str]] = set()
    for interval in source["intervals"]:
        interval_id = interval["interval_id"]
        interval_row = registry[interval_id]
        lead = int(interval_row["core_top_snp_bp"])
        for record in interval["records"]:
            gene_id = record.get("gene_id") or record.get("id") or ""
            key = (interval_id, gene_id)
            if key in seen:
                continue
            seen.add(key)
            start = int(record["start"])
            end = int(record["end"])
            if start <= lead <= end:
                distance = 0
                lead_inside = True
            else:
                distance = min(abs(lead - start), abs(lead - end))
                lead_inside = False
            symbol = record.get("external_name") or ""
            if symbol == nominated.get(interval_id):
                nomination_role = (
                    "project_nominated_candidate_not_causally_established"
                )
            elif symbol == "CDH1":
                nomination_role = (
                    "barrier_relevant_interval_member_not_nominated_by_coloc"
                )
            else:
                nomination_role = "interval_member_only"
            output.append(
                {
                    "interval_id": interval_id,
                    "chrom": interval_row["chrom"],
                    "interval_start_grch37": int(interval_row["start"]),
                    "interval_end_grch37": int(interval_row["end"]),
                    "lead_snp": interval_row["core_top_snp"],
                    "lead_bp_grch37": lead,
                    "gene_symbol": symbol,
                    "ensembl_gene_id": gene_id,
                    "gene_biotype": record.get("biotype", ""),
                    "gene_start_grch37": start,
                    "gene_end_grch37": end,
                    "strand": record.get("strand", ""),
                    "lead_inside_gene": lead_inside,
                    "distance_lead_to_gene_bp": distance,
                    "nomination_role": nomination_role,
                    "causal_status": "NOT_ESTABLISHED",
                    "source": "Ensembl_GRCh37_REST_saved_2026-07-26",
                    "source_url": interval["source_url"],
                }
            )
    output.sort(
        key=lambda row: (
            row["interval_id"],
            row["distance_lead_to_gene_bp"],
            row["gene_symbol"],
            row["ensembl_gene_id"],
        )
    )
    write_tsv(TABLES / "Table_S12_full_interval_genes_grch37.tsv", output)
    if not any(
        row["interval_id"] == "L4_chr16_68069645_69091230"
        and row["gene_symbol"] == "CDH1"
        for row in output
    ):
        raise RuntimeError("The full chr16 interval table does not include CDH1")
    return output


def audit_zfp90_egene_matching() -> list[dict[str, object]]:
    rows = read_tsv(RESULTS / "ibdverse_candidate_sceqtl_coloc.tsv")
    supported = [
        row
        for row in rows
        if row["orthogonal_frozen_interval_support"].lower() == "true"
    ]
    grouped: dict[tuple[str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in supported:
        grouped[
            (
                row["interval_id"],
                row["gene_symbol"],
                row["phenotype_id"],
            )
        ].append(row)
    output: list[dict[str, object]] = []
    for (interval_id, gene_symbol, phenotype_id), group in grouped.items():
        output.append(
            {
                "interval_id": interval_id,
                "gene_symbol": gene_symbol,
                "eqtl_phenotype_id": phenotype_id,
                "egene_symbol_exactly_matches_reported_gene":
                    gene_symbol == "ZFP90",
                "n_supported_rows": len(group),
                "n_unique_gwas_leads": len(
                    {row["gwas_lead"] for row in group}
                ),
                "n_unique_eqtl_leads": len(
                    {row["qtl_lead"] for row in group}
                ),
                "n_celltypes": len({row["cell_type"] for row in group}),
                "tissues": ";".join(
                    sorted({row["tissue"] for row in group})
                ),
                "max_pp4": max(float(row["PP.H4.abf"]) for row in group),
                "claim_boundary": (
                    "eGene-matched functional triangulation within the "
                    "frozen interval; not independent GWAS replication and "
                    "not proof that ZFP90 is the causal gene."
                ),
            }
        )
    output.sort(key=lambda row: (row["interval_id"], row["gene_symbol"]))
    write_tsv(RESULTS / "revision_zfp90_egene_audit.tsv", output)
    if not supported:
        raise RuntimeError("No frozen-interval-supported sc-eQTL rows found")
    if any(row["gene_symbol"] != "ZFP90" for row in supported):
        counts = Counter(row["gene_symbol"] for row in supported)
        raise RuntimeError(
            "Supported sc-eQTL rows are not all ZFP90 eGene matched: "
            + repr(counts)
        )
    return output


def revise_table3_matched_asthma_comparator() -> list[dict[str, object]]:
    table3_path = TABLES / "Table_3_integrated_robust_loci.tsv"
    rows = read_tsv(table3_path)
    asthma_rows = read_tsv(TABLES / "Table_S3_frozen_interval_asthma_context.tsv")
    lookup = {
        (row["interval_id"], row["sinonasal_label"]): row
        for row in asthma_rows
    }
    for row in rows:
        matched_label = (
            "broad_CRS_FinnGen"
            if row["interval_id"] == "L2_chr12_111384608_112384608"
            else "CRSwNP_meta"
        )
        matched = lookup[(row["interval_id"], matched_label)]
        row["matched_sinonasal_asthma_label"] = matched_label
        row["matched_sinonasal_asthma_n_common_snps"] = matched[
            "n_common_snps"
        ]
        row["matched_sinonasal_asthma_pp4"] = matched["PP.H4.abf"]
        row["matched_sinonasal_asthma_pp4_over_pp3_plus_pp4"] = matched[
            "PP4_over_PP3_plus_PP4"
        ]
        row["matched_sinonasal_asthma_direction_concordant"] = matched[
            "direction_concordant"
        ]
        row["matched_sinonasal_asthma_classification"] = matched[
            "classification"
        ]
    fieldnames = list(rows[0])
    write_tsv(table3_path, rows, fieldnames)
    sh2b3 = next(row for row in rows if row["gene"] == "SH2B3")
    if not math.isclose(
        float(sh2b3["matched_sinonasal_asthma_pp4"]),
        0.0016201359999715,
        rel_tol=1e-12,
    ):
        raise RuntimeError("SH2B3 matched broad-CRS asthma PP4 is incorrect")
    return rows


def audit_ukb_local_validation() -> dict[str, object]:
    rows = read_tsv(RESULTS / "robust_interval_validation.tsv")
    ukb = [
        row
        for row in rows
        if row["outcome_role"] == "source_direction_validation"
        and row["outcome_label"] == "broad_CRS_UKB"
    ]
    strong = [row for row in ukb if row["classification"] == "STRONG"]
    return {
        "n_ukb_interval_exposure_tests": len(ukb),
        "n_strong_ukb_tests": len(strong),
        "ukb_validation_status": (
            "fully_null_for_strong_single_causal_colocalization"
            if not strong
            else "some_strong_support"
        ),
        "interpretation": (
            "The UKB broad-CRS check is source-directional validation, "
            "not an independent replication of the FinnGen/UKB "
            "CRSwNP meta-analysis; no strong UKB local colocalization "
            "was observed."
        ),
    }


def main() -> None:
    precision = build_global_precision_table()
    interval_genes = build_full_interval_gene_table()
    zfp90 = audit_zfp90_egene_matching()
    revised_table3 = revise_table3_matched_asthma_comparator()
    ukb = audit_ukb_local_validation()
    summary = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "project_root": str(ROOT),
        "global_precision": {
            "n_core_pairs": len(precision),
            "mde80_range": [
                min(
                    row["minimum_detectable_abs_rg_80pct_power"]
                    for row in precision
                ),
                max(
                    row["minimum_detectable_abs_rg_80pct_power"]
                    for row in precision
                ),
            ],
        },
        "interval_genes": {
            "n_rows": len(interval_genes),
            "n_intervals": len(
                {row["interval_id"] for row in interval_genes}
            ),
            "contains_cdh1_chr16": any(
                row["interval_id"] == "L4_chr16_68069645_69091230"
                and row["gene_symbol"] == "CDH1"
                for row in interval_genes
            ),
        },
        "zfp90_egene_audit": {
            "n_groups": len(zfp90),
            "n_supported_rows": sum(
                int(row["n_supported_rows"]) for row in zfp90
            ),
            "all_exact_symbol_match": all(
                bool(row["egene_symbol_exactly_matches_reported_gene"])
                for row in zfp90
            ),
        },
        "table3": {
            "n_loci": len(revised_table3),
            "sh2b3_matched_comparator": "broad_CRS_FinnGen",
            "sh2b3_matched_asthma_pp4": next(
                row["matched_sinonasal_asthma_pp4"]
                for row in revised_table3
                if row["gene"] == "SH2B3"
            ),
        },
        "ukb_local_validation": ukb,
        "limitations": {
            "local_method": (
                "Single-causal-variant approximate Bayes factor "
                "colocalization on sparse HapMap3-overlap windows."
            ),
            "unavailable_extensions": (
                "No genotype-level LD reference was available locally "
                "for LAVA, conditional analysis, or SuSiE-based "
                "multi-signal colocalization."
            ),
        },
        "output_files": [
            "tables/Table_S11_global_rg_precision.tsv",
            "tables/Table_S12_full_interval_genes_grch37.tsv",
            "results/revision_zfp90_egene_audit.tsv",
            "tables/Table_3_integrated_robust_loci.tsv",
        ],
    }
    with (RESULTS / "revision_genetic_precision_audit.json").open(
        "w", encoding="utf-8"
    ) as handle:
        json.dump(summary, handle, indent=2, ensure_ascii=False)
        handle.write("\n")
    print(
        "Genetic precision audit complete:",
        len(precision),
        "global pairs;",
        len(interval_genes),
        "interval-gene rows;",
        sum(int(row["n_supported_rows"]) for row in zfp90),
        "ZFP90 eGene-matched rows.",
    )


if __name__ == "__main__":
    main()
