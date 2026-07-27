#!/usr/bin/env python
"""Create LAVA-specific binary-trait sumstats with total, not effective, N."""

from __future__ import annotations

import csv
import gzip
import hashlib
from pathlib import Path


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve():
    raise RuntimeError("Unexpected project root")

SOURCE_DIR = ROOT / "data" / "processed" / "ldsc" / "n_eff_primary"
OUTPUT_DIR = ROOT / "data" / "processed" / "lava" / "sumstats"
MANIFEST = ROOT / "data" / "processed" / "lava" / "lava_sumstats_manifest.tsv"
INPUT_INFO = ROOT / "data" / "processed" / "lava" / "lava_input_info.tsv"

SPECS = [
    {
        "phenotype": "IBD",
        "cases": 25042,
        "controls": 34915,
        "source": "IBD_GCST004131.sumstats.gz",
        "output": "IBD_totalN.lava.sumstats.gz",
    },
    {
        "phenotype": "CD",
        "cases": 12194,
        "controls": 28072,
        "source": "CD_GCST004132.sumstats.gz",
        "output": "CD_totalN.lava.sumstats.gz",
    },
    {
        "phenotype": "UC",
        "cases": 12366,
        "controls": 33609,
        "source": "UC_GCST004133.sumstats.gz",
        "output": "UC_totalN.lava.sumstats.gz",
    },
    {
        "phenotype": "CRS_FINNGEN",
        "cases": 22099,
        "controls": 371520,
        "source": "CRS_FINNGEN_R12_J10_CHRONSINUSITIS.sumstats.gz",
        "output": "CRS_FINNGEN_totalN.lava.sumstats.gz",
    },
    {
        "phenotype": "CRSWNP_META",
        "cases": 9626,
        "controls": 685602,
        "source": "CRSWNP_META_GCST90652531.sumstats.gz",
        "output": "CRSWNP_META_totalN.lava.sumstats.gz",
    },
    {
        "phenotype": "ASTHMA_META",
        "cases": 71481,
        "controls": 685602,
        "source": "ASTHMA_META_GCST90652530.sumstats.gz",
        "output": "ASTHMA_META_totalN.lava.sumstats.gz",
    },
]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def atomic_manifest(rows: list[dict[str, object]]) -> None:
    temp = MANIFEST.with_suffix(MANIFEST.suffix + ".tmp")
    with temp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "phenotype",
                "cases",
                "controls",
                "total_n",
                "source_relative_path",
                "source_sha256",
                "output_relative_path",
                "output_sha256",
                "variant_rows",
                "skipped_incomplete_rows",
                "header",
                "n_semantics",
                "status",
            ],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(MANIFEST)


def atomic_input_info(rows: list[dict[str, object]]) -> None:
    temp = INPUT_INFO.with_suffix(INPUT_INFO.suffix + ".tmp")
    with temp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["phenotype", "cases", "controls", "filename"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    "phenotype": row["phenotype"],
                    "cases": row["cases"],
                    "controls": row["controls"],
                    "filename": Path(str(row["output_relative_path"])).name,
                }
            )
    temp.replace(INPUT_INFO)


def write_one(spec: dict[str, object]) -> dict[str, object]:
    source = SOURCE_DIR / str(spec["source"])
    output = OUTPUT_DIR / str(spec["output"])
    if not source.is_file():
        raise FileNotFoundError(source)
    total_n = int(spec["cases"]) + int(spec["controls"])
    temp = output.with_suffix(output.suffix + ".tmp")

    row_count = 0
    skipped_incomplete = 0
    with gzip.open(source, "rt", encoding="utf-8", newline="") as src:
        with temp.open("wb") as raw:
            with gzip.GzipFile(
                filename=output.name,
                mode="wb",
                fileobj=raw,
                mtime=0,
                compresslevel=6,
            ) as compressed:
                header_line = src.readline()
                if not header_line:
                    raise RuntimeError(f"Empty source file: {source}")
                header = header_line.rstrip("\r\n").split("\t")
                if header != ["SNP", "A1", "A2", "Z", "N"]:
                    raise RuntimeError(
                        f"Unexpected header in {source.name}: {header}"
                    )
                compressed.write(b"SNP\tA1\tA2\tZ\tN\n")
                for line_number, line in enumerate(src, start=2):
                    fields = line.rstrip("\r\n").split("\t")
                    if len(fields) != 5:
                        raise RuntimeError(
                            f"{source.name}:{line_number}: expected 5 fields, "
                            f"found {len(fields)}"
                        )
                    snp, a1, a2, z_value, source_n = fields
                    if not all((snp, a1, a2, z_value, source_n)):
                        skipped_incomplete += 1
                        continue
                    if not snp or a1 not in {"A", "C", "G", "T"} or a2 not in {
                        "A",
                        "C",
                        "G",
                        "T",
                    }:
                        raise RuntimeError(
                            f"{source.name}:{line_number}: invalid SNP/allele row"
                        )
                    float(z_value)
                    compressed.write(
                        f"{snp}\t{a1}\t{a2}\t{z_value}\t{total_n}\n".encode(
                            "utf-8"
                        )
                    )
                    row_count += 1
    if row_count < 900_000:
        raise RuntimeError(
            f"Unexpectedly few variants for {spec['phenotype']}: {row_count}"
        )
    temp.replace(output)

    return {
        "phenotype": spec["phenotype"],
        "cases": spec["cases"],
        "controls": spec["controls"],
        "total_n": total_n,
        "source_relative_path": source.relative_to(ROOT).as_posix(),
        "source_sha256": sha256(source),
        "output_relative_path": output.relative_to(ROOT).as_posix(),
        "output_sha256": sha256(output),
        "variant_rows": row_count,
        "skipped_incomplete_rows": skipped_incomplete,
        "header": "SNP,A1,A2,Z,N",
        "n_semantics": (
            "total case-control sample size required by LAVA binary "
            "reconstruction; Z and harmonized alleles unchanged"
        ),
        "status": "VERIFIED",
    }


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = [write_one(spec) for spec in SPECS]
    if len({row["phenotype"] for row in rows}) != 6:
        raise RuntimeError("LAVA sumstats manifest is incomplete")
    atomic_manifest(rows)
    atomic_input_info(rows)
    print(f"WROTE {MANIFEST}")
    print(f"WROTE {INPUT_INFO}")
    for row in rows:
        print(
            f"{row['phenotype']}: {row['variant_rows']} variants; "
            f"{row['skipped_incomplete_rows']} incomplete rows skipped; "
            f"N={row['total_n']}; sha256={row['output_sha256']}"
        )


if __name__ == "__main__":
    main()
