from __future__ import annotations

import argparse
import json
from pathlib import Path

from docx import Document


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Extract paragraphs and tables from a DOCX for review."
    )
    parser.add_argument("docx", type=Path)
    args = parser.parse_args()

    document = Document(args.docx)
    payload = {
        "source": str(args.docx.resolve()),
        "paragraphs": [
            {
                "index": index,
                "style": paragraph.style.name if paragraph.style else None,
                "text": paragraph.text,
            }
            for index, paragraph in enumerate(document.paragraphs)
            if paragraph.text.strip()
        ],
        "tables": [
            {
                "index": table_index,
                "rows": [
                    [cell.text for cell in row.cells]
                    for row in table.rows
                ],
            }
            for table_index, table in enumerate(document.tables)
        ],
    }
    print(json.dumps(payload, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
