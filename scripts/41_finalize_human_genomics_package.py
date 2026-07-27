#!/usr/bin/env python3
"""Finalize and audit the major-revision Human Genomics submission package."""

from __future__ import annotations

import csv
import hashlib
import json
import re
import shutil
import zipfile
from datetime import datetime, timezone
from pathlib import Path

from docx import Document
from PIL import Image
from pypdf import PdfReader


ROOT = Path(__file__).resolve().parents[1]
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP")
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError(f"Refusing to finalize outside {EXPECTED_ROOT}: {ROOT}")

SUBMISSION = ROOT / "submission" / "Human_Genomics"
RENDER = (
    ROOT
    / "outputs"
    / "human_genomics_submission"
    / "render_major_revision"
)
FIGURES = SUBMISSION / "figures"
ADDITIONAL = SUBMISSION / "additional_files"


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def copy_verified(source: Path, destination: Path) -> None:
    require(source.is_file() and source.stat().st_size > 0, f"Missing source: {source}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)
    require(sha256(source) == sha256(destination),
            f"Checksum mismatch after copy: {destination}")


pdf_sources = {
    RENDER / "manuscript" / "Human_Genomics_Manuscript.pdf":
        SUBMISSION / "Human_Genomics_Manuscript.pdf",
    RENDER / "main_tables" / "Human_Genomics_Main_Tables.pdf":
        SUBMISSION / "Human_Genomics_Main_Tables.pdf",
    RENDER / "title_page" / "Human_Genomics_Title_Page.pdf":
        SUBMISSION / "Human_Genomics_Title_Page.pdf",
    RENDER / "cover_letter" / "Human_Genomics_Cover_Letter.pdf":
        SUBMISSION / "Human_Genomics_Cover_Letter.pdf",
    RENDER / "figure_legends" / "Human_Genomics_Figure_Legends.pdf":
        SUBMISSION / "Human_Genomics_Figure_Legends.pdf",
    RENDER
    / "supplementary_figures"
    / "Additional_file_6_supplementary_figures.pdf":
        ADDITIONAL / "Additional_file_6_supplementary_figures.pdf",
}
for source, destination in pdf_sources.items():
    copy_verified(source, destination)

copy_verified(
    ROOT / "SUBMISSION_READINESS.md",
    SUBMISSION / "READ_ME_BEFORE_SUBMISSION.md",
)

page_ranges = {
    "Human_Genomics_Manuscript.pdf": (15, 60),
    "Human_Genomics_Main_Tables.pdf": (3, 12),
    "Human_Genomics_Title_Page.pdf": (1, 3),
    "Human_Genomics_Cover_Letter.pdf": (1, 3),
    "Human_Genomics_Figure_Legends.pdf": (2, 12),
    "additional_files/Additional_file_6_supplementary_figures.pdf": (5, 15),
}
pdf_page_counts: dict[str, int] = {}
for relative, (minimum, maximum) in page_ranges.items():
    path = SUBMISSION / relative
    count = len(PdfReader(path).pages)
    pdf_page_counts[relative] = count
    require(minimum <= count <= maximum,
            f"{relative}: implausible page count {count}; expected {minimum}-{maximum}")

required_docx = [
    "Human_Genomics_Manuscript.docx",
    "Human_Genomics_Main_Tables.docx",
    "Human_Genomics_Title_Page.docx",
    "Human_Genomics_Cover_Letter.docx",
    "Human_Genomics_Figure_Legends.docx",
    "additional_files/Additional_file_6_supplementary_figures.docx",
]
for relative in required_docx:
    path = SUBMISSION / relative
    require(path.is_file() and path.stat().st_size > 0, f"Missing DOCX: {relative}")

manuscript_docx = SUBMISSION / "Human_Genomics_Manuscript.docx"
with zipfile.ZipFile(manuscript_docx) as archive:
    document_xml = archive.read("word/document.xml").decode("utf-8")
    footer_xml = "\n".join(
        archive.read(name).decode("utf-8")
        for name in archive.namelist()
        if name.startswith("word/footer") and name.endswith(".xml")
    )
require("w:lnNumType" in document_xml, "Continuous line-numbering XML is absent")
require("PAGE" in footer_xml, "Page-number field is absent from manuscript footers")

main_stems = [f"Figure_{index}" for index in range(1, 7)]
figure_sizes: dict[str, int] = {}
for stem in main_stems + ["Graphical_Abstract_Human_Genomics_920x300"]:
    for extension in (".pdf", ".svg", ".png"):
        path = FIGURES / f"{stem}{extension}"
        require(path.is_file() and path.stat().st_size > 0, f"Missing figure: {path.name}")
        require(path.stat().st_size < 10 * 1024 * 1024,
                f"Figure exceeds 10 MB: {path.name}")
        figure_sizes[path.name] = path.stat().st_size

graphical_abstract = FIGURES / "Graphical_Abstract_Human_Genomics_920x300.png"
with Image.open(graphical_abstract) as image:
    graphical_abstract_pixels = list(image.size)
require(graphical_abstract_pixels == [920, 300],
        f"Graphical abstract dimensions changed: {graphical_abstract_pixels}")

zip_expected_counts = {
    "Additional_file_1_global_and_interval_results.zip": 3,
    "Additional_file_2_shared_sets_and_candidate_expression.zip": 4,
    "Additional_file_3_historical_gene_permutation_audit.zip": 2,
    "Additional_file_4_single_cell_and_leading_edge_audit.zip": 2,
    "Additional_file_5_major_revision_robustness.zip": 13,
}
zip_contents: dict[str, list[str]] = {}
for name, expected_count in zip_expected_counts.items():
    path = ADDITIONAL / name
    require(path.is_file() and path.stat().st_size > 0, f"Missing archive: {name}")
    with zipfile.ZipFile(path) as archive:
        require(archive.testzip() is None, f"Corrupt member in {name}")
        members = sorted(item for item in archive.namelist() if not item.endswith("/"))
    require(len(members) == expected_count,
            f"{name}: expected {expected_count} members, found {len(members)}")
    zip_contents[name] = members

reproducibility_archive = ADDITIONAL / "Additional_file_7_reproducibility_bundle.zip"
require(reproducibility_archive.is_file() and reproducibility_archive.stat().st_size > 0,
        "Missing reproducibility archive")
with zipfile.ZipFile(reproducibility_archive) as archive:
    require(archive.testzip() is None, "Corrupt reproducibility archive member")
    reproducibility_members = sorted(
        item for item in archive.namelist() if not item.endswith("/")
    )
require(len(reproducibility_members) >= 50,
        f"Reproducibility archive unexpectedly small: {len(reproducibility_members)}")
require(
    {
        "00_DATA_MANIFEST.md",
        "00_DATA_MANIFEST.tsv",
        "ENVIRONMENT.md",
        "Table_5_asthma_conditioning_contrast.tsv",
        "FIGURE_REVISION_AUDIT.tsv",
        "text_qa.json",
        "rendered_document_qc.json",
        "illustrator_open_qc.json",
        "revision_transcriptomic_robustness_qc.json",
        "revision_genetic_precision_audit.json",
        "lava_summary.json",
        "lava_pair_summary.tsv",
        "lava_run_metadata_all.tsv",
        "lava_technical_outcomes_all.tsv",
        "lava_targeted_sensitivity_summary.json",
        "lava_targeted_overlap_asthma_sensitivity.tsv",
        "lava_targeted_overlap_asthma_qc.tsv",
        "ensembl_grch37_lava_significant_blocks.json",
        "lava_input_info.tsv",
        "lava_core_pairs.tsv",
        "lava_sumstats_manifest.tsv",
        "lava_sample_overlap_intercepts.tsv",
        "lava_sample_overlap_correlations.tsv",
        "lava_sample_overlap_sources.tsv",
        "lava_sample_overlap_qc.json",
        "REPRODUCIBILITY_ARCHIVE_README.md",
        "lava_reference_archive_manifest.tsv",
        "lava_reference_entry_manifest.tsv",
    }.issubset(set(reproducibility_members)),
    "Reproducibility archive lacks required provenance/QC files",
)
zip_contents[reproducibility_archive.name] = reproducibility_members

text_qa_path = ROOT / "outputs" / "human_genomics_submission" / "text_qa.json"
text_qa = json.loads(text_qa_path.read_text(encoding="utf-8"))
require(text_qa["overall_pass"], "Human Genomics text QA did not pass")

submission_text_paths = [
    ROOT / "MANUSCRIPT_DRAFT.md",
    ROOT / "FIGURE_LEGENDS.md",
    ROOT / "TITLE_PAGE_HUMAN_GENOMICS.md",
    ROOT / "COVER_LETTER_HUMAN_GENOMICS.md",
    *sorted(FIGURES.glob("*.svg")),
]
prohibited_pattern = re.compile(
    r"\b(?:B2|Tier|primary-pass)\b"
    r"|\b(?:Verified|Plausible|Speculative)\s*:"
    r"|enhanced-B2|analysis gate|biological STOP|strong screen|strict pair-regions",
    flags=re.IGNORECASE,
)
internal_label_hits: list[dict[str, str]] = []
for path in submission_text_paths:
    text = path.read_text(encoding="utf-8", errors="replace")
    for match in prohibited_pattern.finditer(text):
        internal_label_hits.append(
            {"file": str(path.relative_to(ROOT)), "term": match.group(0)}
        )
require(not internal_label_hits,
        f"Submission-facing internal labels: {internal_label_hits}")

placeholder_pattern = re.compile(r"\[[A-Z][A-Z0-9 /,.'’&()_-]{2,}\]")
placeholder_counts: dict[str, int] = {}
for relative in (
    "Human_Genomics_Manuscript.docx",
    "Human_Genomics_Title_Page.docx",
    "Human_Genomics_Cover_Letter.docx",
):
    document = Document(SUBMISSION / relative)
    text = "\n".join(paragraph.text for paragraph in document.paragraphs)
    placeholder_counts[relative] = len(placeholder_pattern.findall(text))
require(sum(placeholder_counts.values()) == 0,
        f"Unresolved author-supplied placeholders: {placeholder_counts}")

qc = {
    "generated_utc": datetime.now(timezone.utc).isoformat(),
    "project_root": str(ROOT),
    "submission_directory": str(SUBMISSION),
    "technical_status": "PASS",
    "upload_status": "WAITING_FOR_FINAL_AUTHOR_CONFIRMATION_AND_REPOSITORY",
    "text_qa": {
        "abstract_words": text_qa["section_word_counts"]["Abstract"],
        "scientific_main_words": text_qa["scientific_main_word_count"],
        "references": text_qa["reference_count"],
        "strict_first_appearance": text_qa["citations_strict_first_appearance"],
        "internal_label_hits": internal_label_hits,
    },
    "pdf_page_counts": pdf_page_counts,
    "main_figure_count": 6,
    "main_figure_formats": ["PDF", "SVG", "PNG"],
    "graphical_abstract_pixels": graphical_abstract_pixels,
    "all_figure_files_under_10_mb": True,
    "additional_file_count": 7,
    "additional_archives": zip_contents,
    "author_placeholder_counts": placeholder_counts,
    "line_numbers_present": True,
    "page_numbers_present": True,
}

(SUBMISSION / "submission_qc.json").write_text(
    json.dumps(qc, indent=2, ensure_ascii=False) + "\n",
    encoding="utf-8",
)

files = sorted(
    path
    for path in SUBMISSION.rglob("*")
    if path.is_file()
    and path.name
    not in {
        "submission_manifest.tsv",
        "Human_Genomics.zip",
        "sub.zip",
        "sub2.zip",
    }
)
manifest_path = SUBMISSION / "submission_manifest.tsv"
with manifest_path.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["relative_path", "bytes", "sha256"])
    for path in files:
        writer.writerow(
            [
                path.relative_to(SUBMISSION).as_posix(),
                path.stat().st_size,
                sha256(path),
            ]
        )

bundle_path = SUBMISSION / "Human_Genomics.zip"
temporary_bundle = SUBMISSION / "Human_Genomics.zip.tmp"
if temporary_bundle.exists():
    temporary_bundle.unlink()
with zipfile.ZipFile(
    temporary_bundle,
    "w",
    compression=zipfile.ZIP_DEFLATED,
    compresslevel=9,
) as archive:
    for path in sorted(SUBMISSION.rglob("*")):
        if (
            path.is_file()
            and path not in {bundle_path, temporary_bundle}
            and path.name not in {"sub.zip", "sub2.zip"}
        ):
            archive.write(path, path.relative_to(SUBMISSION).as_posix())
with zipfile.ZipFile(temporary_bundle) as archive:
    require(archive.testzip() is None, "Corrupt member in final submission bundle")
temporary_bundle.replace(bundle_path)

report = {
    **qc,
    "submission_bundle": {
        "file": bundle_path.name,
        "bytes": bundle_path.stat().st_size,
        "sha256": sha256(bundle_path),
    },
}
print(json.dumps(report, indent=2, ensure_ascii=False))
