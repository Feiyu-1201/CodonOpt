"""Build the CodonOpt thesis DOCX and synchronize TOC page numbers.

Usage:
    python scripts/build_thesis.py            # build docx + pdf, update TOC pages
    python scripts/build_thesis.py --no-pdf   # build docx only
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

from docx import Document
from docx.enum.section import WD_SECTION
from docx.shared import Cm

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from paper import back, ch1, ch2, ch3, ch4, ch5, ch6, front  # noqa: E402
from paper.references import REFERENCES  # noqa: E402
from scripts.thesis_lib import (  # noqa: E402
    ThesisBuilder,
    add_header_text,
    add_page_number_footer,
    enable_even_odd_headers,
)

PAPER = ROOT / "paper"
TOC_FILE = PAPER / "toc_pages.json"
DOCX_NAME = "邱宇翔_102400326_基于多目标优化的密码子优化工具CodonOpt的设计与实现.docx"
DOCX = PAPER / DOCX_NAME
PDF = DOCX.with_suffix(".pdf")


def _setup_section(section) -> None:
    section.page_width = Cm(21.0)
    section.page_height = Cm(29.7)
    section.top_margin = Cm(2.5)
    section.bottom_margin = Cm(2.0)
    section.left_margin = Cm(2.5)
    section.right_margin = Cm(2.0)


def _run_content(doc, toc_pages: dict[str, str]):
    builder = ThesisBuilder(doc, toc_pages, [])
    front.build_cover(doc)

    section = doc.add_section(WD_SECTION.NEW_PAGE)
    _setup_section(section)
    add_page_number_footer(section, "upperRoman", 1)
    front.build_abstract(doc, builder)
    doc.add_page_break()
    front.build_toc(doc, builder, [h for h in builder_headings if h[0] <= 2])

    section = doc.add_section(WD_SECTION.NEW_PAGE)
    _setup_section(section)
    add_page_number_footer(section, "decimal", 1)
    enable_even_odd_headers(doc)
    add_header_text(section, front.TITLE_CN, "福州大学本科生毕业设计（论文）")

    builder.in_body = True
    for module in (ch1, ch2, ch3, ch4, ch5, ch6):
        module.build(builder)
    builder.in_body = False
    back.build_references(builder)
    back.build_acknowledgements(builder)
    back.build_appendix_a(builder)
    back.build_appendix_b(builder)
    return builder


def collect_headings() -> list[tuple[int, str]]:
    doc = Document()
    builder = ThesisBuilder(doc, {}, [])
    builder.in_body = True
    for module in (ch1, ch2, ch3, ch4, ch5, ch6):
        module.build(builder)
    builder.in_body = False
    back.build_references(builder)
    back.build_acknowledgements(builder)
    back.build_appendix_a(builder)
    back.build_appendix_b(builder)
    return builder.seen_headings


def build_docx(toc_pages: dict[str, str]) -> ThesisBuilder:
    doc = Document()
    doc.core_properties.title = front.TITLE_CN
    doc.core_properties.author = "邱宇翔"
    doc.core_properties.subject = "福州大学本科生毕业设计（论文）"
    builder = _run_content(doc, toc_pages)
    expected = [h for h in builder_headings if h[0] <= 2]
    actual = [h for h in builder.seen_headings if h[0] <= 2]
    if expected != actual:
        raise SystemExit(f"heading mismatch:\nexpected={expected}\nactual={actual}")
    if set(builder.ref_order) != set(REFERENCES):
        missing = sorted(set(REFERENCES) - set(builder.ref_order))
        raise SystemExit(f"uncited references: {missing}")
    doc.save(DOCX)
    return builder


def to_pdf() -> None:
    subprocess.run(
        ["soffice", "--headless", "--convert-to", "pdf", "--outdir", str(PAPER), str(DOCX)],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )


def _norm(text: str) -> str:
    return re.sub(r"\s+", "", text)


def extract_pages() -> dict[str, str]:
    out = subprocess.check_output(
        ["pdftotext", "-layout", str(PDF), "-"], text=True
    )
    pages = [_norm(p) for p in out.split("\f")]
    body_start = None
    for idx, page in enumerate(pages):
        if "第1章绪论" in page and page.count(".") < 20:
            body_start = idx
            break
    if body_start is None:
        raise SystemExit("cannot locate the first body page in PDF")
    print(f"body starts at PDF page {body_start + 1}; total pages {len([p for p in pages if p])}")

    toc: dict[str, str] = {}
    headings = [h for h in builder_headings if h[0] <= 2]
    for level, text in headings:
        needle = text if text != "参考文献" else "参考文献[1]"
        target = _norm(needle)
        found = None
        for idx in range(body_start, len(pages)):
            if target in pages[idx]:
                found = idx
                break
        if found is None and text == "参考文献":
            for idx in range(body_start, len(pages)):
                if "参考文献" in pages[idx] and "[1]" in pages[idx]:
                    found = idx
                    break
        if found is None:
            raise SystemExit(f"heading not found in PDF: {text}")
        toc[text] = str(found - body_start + 1)
    return toc


def main() -> None:
    global builder_headings
    builder_headings = collect_headings()
    print(f"collected {len(builder_headings)} headings "
          f"({sum(1 for h in builder_headings if h[0] == 1)} level-1)")

    toc_pages = {}
    if TOC_FILE.exists():
        toc_pages = json.loads(TOC_FILE.read_text(encoding="utf-8"))
    covered = {h[1] for h in builder_headings if h[0] <= 2}
    toc_pages = {k: v for k, v in toc_pages.items() if k in covered}
    for _, text in builder_headings:
        if text in covered:
            toc_pages.setdefault(text, "1")

    builder = build_docx(toc_pages)
    print(f"wrote {DOCX} ({DOCX.stat().st_size} bytes), body CJK chars = {builder.body_cjk}")

    if "--no-pdf" in sys.argv:
        TOC_FILE.write_text(json.dumps(toc_pages, ensure_ascii=False, indent=1), encoding="utf-8")
        return

    to_pdf()
    for attempt in range(3):
        new_pages = extract_pages()
        if new_pages == toc_pages:
            print("TOC page numbers are stable")
            break
        changed = {k: (toc_pages.get(k), v) for k, v in new_pages.items() if toc_pages.get(k) != v}
        print(f"iteration {attempt + 1}: {len(changed)} TOC entries changed, rebuilding")
        toc_pages = new_pages
        TOC_FILE.write_text(json.dumps(toc_pages, ensure_ascii=False, indent=1), encoding="utf-8")
        builder = build_docx(toc_pages)
        to_pdf()
    else:
        print("warning: TOC pages did not stabilize after 3 iterations")

    TOC_FILE.write_text(json.dumps(toc_pages, ensure_ascii=False, indent=1), encoding="utf-8")

    chars = []
    chars.append(f"docx={DOCX.name}")
    chars.append(f"pdf={PDF.name}")
    chars.append(f"body_cjk_chars={builder.body_cjk}")
    chars.append(f"headings_level1={sum(1 for h in builder_headings if h[0] == 1)}")
    chars.append(f"headings_level2={sum(1 for h in builder_headings if h[0] == 2)}")
    chars.append(f"references={len(builder.ref_order)}")
    chars.append("reference_order=" + ",".join(builder.ref_order))
    (PAPER / "body_chars.txt").write_text("\n".join(chars) + "\n", encoding="utf-8")
    print("\n".join(chars[:6]))


builder_headings: list[tuple[int, str]] = []

if __name__ == "__main__":
    main()
