#!/usr/bin/env python
"""Prove that the final submission contains substantive text and figure changes."""

from __future__ import annotations

import csv
import difflib
import hashlib
import io
import json
import zipfile
from pathlib import Path

from docx import Document


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
BASELINE = (
    ROOT
    / "outputs"
    / "revision_baselines"
    / "20260727_pre_visual_fact_revision"
)
SUBMISSION = ROOT / "submission" / "Human_Genomics"
AUDIT = ROOT / "outputs" / "revision_audit"
AUDIT.mkdir(parents=True, exist_ok=True)

OLD_MANUSCRIPT = BASELINE / "Human_Genomics_Manuscript_before.docx"
OLD_TABLES = BASELINE / "Human_Genomics_Main_Tables_before.docx"
OLD_SUB2 = BASELINE / "sub2_before.zip"
NEW_MANUSCRIPT = SUBMISSION / "Human_Genomics_Manuscript.docx"
NEW_TABLES = SUBMISSION / "Human_Genomics_Main_Tables.docx"
FINAL_BUNDLE = SUBMISSION / "Human_Genomics.zip"
FIGURE_AUDIT = AUDIT / "FIGURE_REVISION_AUDIT.tsv"


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def digest(path: Path, algorithm: str = "sha256") -> str:
    hasher = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def digest_bytes(data: bytes, algorithm: str = "sha256") -> str:
    hasher = hashlib.new(algorithm)
    hasher.update(data)
    return hasher.hexdigest()


def docx_lines(source) -> list[str]:
    document = Document(source)
    lines: list[str] = []
    for paragraph in document.paragraphs:
        text = " ".join(paragraph.text.split())
        if text:
            lines.append(text)
    for table_index, table in enumerate(document.tables, start=1):
        lines.append(f"[TABLE {table_index}]")
        for row in table.rows:
            cells = [" ".join(cell.text.split()) for cell in row.cells]
            lines.append(" | ".join(cells))
    return lines


def table_count(path: Path) -> int:
    return len(Document(path).tables)


def zip_member_by_suffix(
    archive: zipfile.ZipFile,
    suffix: str,
) -> str:
    matches = [
        name
        for name in archive.namelist()
        if name.replace("\\", "/").endswith(suffix)
    ]
    require(len(matches) == 1, f"Expected one ZIP member ending {suffix}: {matches}")
    return matches[0]


def main() -> None:
    for path in (
        OLD_MANUSCRIPT,
        OLD_TABLES,
        OLD_SUB2,
        NEW_MANUSCRIPT,
        NEW_TABLES,
        FINAL_BUNDLE,
        FIGURE_AUDIT,
    ):
        require(path.is_file() and path.stat().st_size > 0, f"Missing {path}")

    baseline_lines = docx_lines(OLD_MANUSCRIPT)
    with zipfile.ZipFile(OLD_SUB2) as archive:
        old_sub2_member = zip_member_by_suffix(
            archive, "Human_Genomics_Manuscript.docx"
        )
        old_sub2_bytes = archive.read(old_sub2_member)
    old_sub2_manuscript_sha = digest_bytes(old_sub2_bytes)
    old_lines = docx_lines(io.BytesIO(old_sub2_bytes))
    new_lines = docx_lines(NEW_MANUSCRIPT)
    old_text = "\n".join(old_lines)
    baseline_text = "\n".join(baseline_lines)
    new_text = "\n".join(new_lines)
    diff = list(
        difflib.unified_diff(
            old_lines,
            new_lines,
            fromfile="frozen_sub2/Manuscript",
            tofile="final_submission/Manuscript",
            lineterm="",
            n=2,
        )
    )
    (AUDIT / "MANUSCRIPT_TEXT_DIFF.txt").write_text(
        "\n".join(diff) + "\n",
        encoding="utf-8",
    )

    required_phrases = {
        "abstract_candidate_vs_discovery": (
            "none of eight estimable candidate rows retained within-family FDR, "
            "whereas three of five discovery rows did"
        ),
        "results_attenuation_contrast": (
            "Absolute rho at SMAD3 attenuated by 39.4%–93.2%, whereas the chr10 "
            "discovery block changed by only −1.1% for CD and +13.4% for IBD"
        ),
        "conclusion_heterogeneity": (
            "locus- and evidence-family-specific asthma sensitivity rather than "
            "a uniform atopy boundary"
        ),
    }
    phrase_presence = {
        key: phrase in new_text for key, phrase in required_phrases.items()
    }
    require(all(phrase_presence.values()), f"Required revised phrases absent: {phrase_presence}")

    old_manuscript_sha = digest(OLD_MANUSCRIPT)
    new_manuscript_sha = digest(NEW_MANUSCRIPT)
    old_tables_sha = digest(OLD_TABLES)
    new_tables_sha = digest(NEW_TABLES)
    require(old_manuscript_sha != new_manuscript_sha, "Manuscript DOCX is unchanged")
    require(old_text != new_text, "Normalized manuscript text is unchanged")
    require(old_tables_sha != new_tables_sha, "Main-tables DOCX is unchanged")
    require(
        table_count(OLD_TABLES) == 4 and table_count(NEW_TABLES) == 5,
        "Main table count did not change from four to five",
    )

    require(
        old_sub2_manuscript_sha != new_manuscript_sha,
        "Final manuscript remains byte-identical to frozen sub2",
    )
    require(
        old_text != new_text,
        "Final extracted manuscript text remains identical to frozen sub2",
    )

    with zipfile.ZipFile(FINAL_BUNDLE) as archive:
        require(archive.testzip() is None, "Final submission ZIP is corrupt")
        manuscript_member = zip_member_by_suffix(
            archive, "Human_Genomics_Manuscript.docx"
        )
        tables_member = zip_member_by_suffix(
            archive, "Human_Genomics_Main_Tables.docx"
        )
        bundled_manuscript_sha = digest_bytes(archive.read(manuscript_member))
        bundled_tables_sha = digest_bytes(archive.read(tables_member))
        ga_svg_member = zip_member_by_suffix(
            archive,
            "figures/Graphical_Abstract_Human_Genomics_920x300.svg",
        )
        ga_svg_text = archive.read(ga_svg_member).decode("utf-8", errors="replace")
        additional5_member = zip_member_by_suffix(
            archive,
            "additional_files/Additional_file_5_major_revision_robustness.zip",
        )
        additional5_bytes = archive.read(additional5_member)

    require(
        bundled_manuscript_sha == new_manuscript_sha,
        "Final ZIP manuscript does not match the final on-disk DOCX",
    )
    require(
        bundled_tables_sha == new_tables_sha,
        "Final ZIP tables do not match the final on-disk DOCX",
    )
    require(
        "Boundary: locus-specific asthma sensitivity; no causal or CD-specific axis"
        in ga_svg_text,
        "Final graphical abstract lacks the revised boundary",
    )
    require(
        "Boundary: no causal, atopy-independent, or CD-specific gut–nose axis"
        not in ga_svg_text,
        "Final graphical abstract retains the obsolete blanket boundary",
    )
    with zipfile.ZipFile(io.BytesIO(additional5_bytes)) as archive:
        additional5_members = set(archive.namelist())
        require(
            {
                "Table_5_asthma_conditioning_contrast.tsv",
                "Table_S18_lava_overlap_asthma_sensitivity.tsv",
            }.issubset(additional5_members),
            "Additional file 5 lacks Table 5 or Table S18",
        )

    with FIGURE_AUDIT.open("r", encoding="utf-8-sig", newline="") as handle:
        figure_rows = list(csv.DictReader(handle, delimiter="\t"))
    require(
        len(figure_rows) == 11
        and all(row["changed_from_baseline"].lower() == "true" for row in figure_rows),
        "Not all 11 figures changed from baseline",
    )
    key_figure_rows = {
        row["figure"]: row
        for row in figure_rows
        if row["figure"] in {"Figure 4", "Figure 5", "Figure 6"}
    }
    require(len(key_figure_rows) == 3, "Figure 4–6 audit rows are incomplete")

    additions = sum(1 for line in diff if line.startswith("+") and not line.startswith("+++"))
    deletions = sum(1 for line in diff if line.startswith("-") and not line.startswith("---"))
    report = {
        "status": "PASS",
        "baseline_sub2_manuscript_sha256": old_sub2_manuscript_sha,
        "baseline_manuscript_sha256": old_manuscript_sha,
        "final_manuscript_sha256": new_manuscript_sha,
        "explicit_baseline_and_sub2_binary_same": (
            old_manuscript_sha == old_sub2_manuscript_sha
        ),
        "explicit_baseline_and_sub2_text_same": baseline_text == old_text,
        "manuscript_binary_changed_from_sub2": (
            old_sub2_manuscript_sha != new_manuscript_sha
        ),
        "manuscript_normalized_text_changed_from_sub2": old_text != new_text,
        "manuscript_diff_additions": additions,
        "manuscript_diff_deletions": deletions,
        "required_revised_phrases": phrase_presence,
        "baseline_main_tables_sha256": old_tables_sha,
        "final_main_tables_sha256": new_tables_sha,
        "main_table_count_before": table_count(OLD_TABLES),
        "main_table_count_after": table_count(NEW_TABLES),
        "final_bundle_sha256": digest(FINAL_BUNDLE),
        "final_bundle_bytes": FINAL_BUNDLE.stat().st_size,
        "bundle_manuscript_matches_final": True,
        "bundle_tables_match_final": True,
        "graphical_abstract_boundary_updated": True,
        "additional_file_5_contains_table_5_and_s18": True,
        "all_11_figure_pngs_changed_from_baseline": True,
        "figure_4_to_6": key_figure_rows,
        "diff_file": "outputs/revision_audit/MANUSCRIPT_TEXT_DIFF.txt",
    }
    (AUDIT / "SUBMISSION_REVISION_AUDIT.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    with (AUDIT / "SUBMISSION_REVISION_AUDIT.md").open(
        "w", encoding="utf-8", newline="\n"
    ) as handle:
        handle.write("# Submission revision audit\n\n")
        handle.write(
            "- Final manuscript is not byte-identical or text-identical to "
            "the frozen sub2/baseline manuscript.\n"
        )
        handle.write(
            f"- Normalized manuscript diff: {additions} added and "
            f"{deletions} removed lines.\n"
        )
        handle.write("- Main tables increased from 4 to 5.\n")
        handle.write(
            "- The final ZIP contains the revised manuscript, revised tables, "
            "updated graphical-abstract boundary, and machine-readable "
            "Table 5/Table S18.\n"
        )
        handle.write(
            "- All 11 final figure PNGs changed from the frozen baseline; "
            "Figure 4–6 are explicitly included in the hash audit.\n\n"
        )
        handle.write(f"Final ZIP SHA-256: `{report['final_bundle_sha256']}`\n")
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
