"""Reusable python-docx helpers for the CodonOpt thesis."""
from __future__ import annotations

import re
from pathlib import Path

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING, WD_TAB_ALIGNMENT, WD_TAB_LEADER
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

from paper.references import REFERENCES

BODY_FONT = "宋体"
HEAD_FONT = "黑体"
ASCII_FONT = "Times New Roman"
CONTENT_WIDTH_CM = 16.5
CITATION_RE = re.compile(r"\[\[([a-z0-9_,\s]+)\]\]")
CJK_RE = re.compile(r"[\u4e00-\u9fff]")

SIZE = {
    "xiaoer": 18,
    "san": 16,
    "xiaosan": 15,
    "si": 14,
    "xiaosi": 12,
    "wu": 10.5,
    "xiaowu": 9,
}


def set_run_font(run, east: str = BODY_FONT, size: float = 12, *,
                 ascii_font: str = ASCII_FONT, bold: bool = False,
                 italic: bool = False, color: RGBColor | None = None) -> None:
    run.font.name = ascii_font
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.italic = italic
    rpr = run._element.get_or_add_rPr()
    rfonts = rpr.get_or_add_rFonts()
    rfonts.set(qn("w:ascii"), ascii_font)
    rfonts.set(qn("w:hAnsi"), ascii_font)
    rfonts.set(qn("w:eastAsia"), east)
    if color is not None:
        run.font.color.rgb = color


def para_format(p, *, line: float = 20, before: float = 0, after: float = 0,
                indent: float = 0, align=WD_ALIGN_PARAGRAPH.JUSTIFY,
                keep_next: bool = False, page_break: bool = False) -> None:
    pf = p.paragraph_format
    pf.line_spacing_rule = WD_LINE_SPACING.EXACTLY
    pf.line_spacing = Pt(line)
    pf.space_before = Pt(before)
    pf.space_after = Pt(after)
    pf.first_line_indent = Pt(indent)
    pf.alignment = align
    pf.keep_with_next = keep_next
    pf.page_break_before = page_break


def set_cell_border(cell, **kwargs) -> None:
    tc = cell._tc
    tc_pr = tc.get_or_add_tcPr()
    borders = tc_pr.first_child_found_in("w:tcBorders")
    if borders is None:
        borders = OxmlElement("w:tcBorders")
        tc_pr.append(borders)
    for edge in ("top", "left", "bottom", "right"):
        if edge not in kwargs:
            continue
        edge_data = kwargs.get(edge)
        tag = "w:{}".format(edge)
        element = borders.find(qn(tag))
        if element is None:
            element = OxmlElement(tag)
            borders.append(element)
        for key, value in edge_data.items():
            element.set(qn("w:{}".format(key)), str(value))


def set_table_borders(table) -> None:
    tbl_pr = table._tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for edge, sz in (("top", 12), ("bottom", 12), ("insideH", 4)):
        element = OxmlElement(f"w:{edge}")
        element.set(qn("w:val"), "single")
        element.set(qn("w:sz"), str(sz))
        element.set(qn("w:space"), "0")
        element.set(qn("w:color"), "000000")
        borders.append(element)
    for edge in ("left", "right", "insideV"):
        element = OxmlElement(f"w:{edge}")
        element.set(qn("w:val"), "nil")
        borders.append(element)
    tbl_pr.append(borders)


def shade_cell(cell, fill: str = "F2F2F2") -> None:
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), fill)
    tc_pr.append(shd)


def _add_field(paragraph, instruction: str, placeholder: str = "1") -> None:
    run = paragraph.add_run()
    fld_begin = OxmlElement("w:fldChar")
    fld_begin.set(qn("w:fldCharType"), "begin")
    instr = OxmlElement("w:instrText")
    instr.set(qn("xml:space"), "preserve")
    instr.text = instruction
    fld_sep = OxmlElement("w:fldChar")
    fld_sep.set(qn("w:fldCharType"), "separate")
    text = OxmlElement("w:t")
    text.text = placeholder
    fld_end = OxmlElement("w:fldChar")
    fld_end.set(qn("w:fldCharType"), "end")
    run._r.append(fld_begin)
    run._r.append(instr)
    run._r.append(fld_sep)
    run._r.append(text)
    run._r.append(fld_end)
    set_run_font(run, BODY_FONT, SIZE["wu"])


def add_page_number_footer(section, fmt: str, start: int) -> None:
    sect_pr = section._sectPr
    pg_type = sect_pr.find(qn("w:pgNumType"))
    if pg_type is None:
        pg_type = OxmlElement("w:pgNumType")
        sect_pr.append(pg_type)
    pg_type.set(qn("w:fmt"), fmt)
    pg_type.set(qn("w:start"), str(start))
    footer = section.footer
    footer.is_linked_to_previous = False
    p = footer.paragraphs[0]
    p.text = ""
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    _add_field(p, " PAGE ")
    even_footer = section.even_page_footer
    even_footer.is_linked_to_previous = False
    p = even_footer.paragraphs[0]
    p.text = ""
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    _add_field(p, " PAGE ")


def add_header_text(section, odd_text: str, even_text: str) -> None:
    for header, text in ((section.header, odd_text), (section.even_page_header, even_text)):
        header.is_linked_to_previous = False
        p = header.paragraphs[0]
        p.text = ""
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        pf = p.paragraph_format
        pf.space_after = Pt(0)
        pf.line_spacing_rule = WD_LINE_SPACING.SINGLE
        if text:
            run = p.add_run(text)
            set_run_font(run, BODY_FONT, SIZE["wu"], ascii_font="Times New Roman")
        p_pr = p._p.get_or_add_pPr()
        p_bdr = OxmlElement("w:pBdr")
        bottom = OxmlElement("w:bottom")
        bottom.set(qn("w:val"), "single")
        bottom.set(qn("w:sz"), "4")
        bottom.set(qn("w:space"), "1")
        bottom.set(qn("w:color"), "000000")
        p_bdr.append(bottom)
        p_pr.append(p_bdr)


def enable_even_odd_headers(doc) -> None:
    settings = doc.settings.element
    if settings.find(qn("w:evenAndOddHeaders")) is None:
        element = OxmlElement("w:evenAndOddHeaders")
        settings.append(element)


class ThesisBuilder:
    def __init__(self, doc: Document, toc_pages: dict[str, str], headings: list[tuple[int, str]]):
        self.doc = doc
        self.toc_pages = toc_pages
        self.expected_headings = headings
        self.seen_headings: list[tuple[int, str]] = []
        self.ref_numbers: dict[str, int] = {}
        self.ref_order: list[str] = []
        self.body_cjk = 0
        self.in_body = False
        self.notes: list[str] = []

    # ---------- citations ----------
    def _emit_text(self, p, text: str, size: float, east: str, *, bold: bool = False) -> None:
        pos = 0
        for match in CITATION_RE.finditer(text):
            if match.start() > pos:
                run = p.add_run(text[pos:match.start()])
                set_run_font(run, east, size, bold=bold)
            keys = [k.strip() for k in match.group(1).split(",") if k.strip()]
            numbers = []
            for key in keys:
                if key not in REFERENCES:
                    raise KeyError(f"unknown reference key: {key}")
                if key not in self.ref_numbers:
                    self.ref_numbers[key] = len(self.ref_order) + 1
                    self.ref_order.append(key)
                numbers.append(self.ref_numbers[key])
            sup = p.add_run("[" + ",".join(str(n) for n in numbers) + "]")
            set_run_font(sup, east, size, bold=bold)
            sup.font.superscript = True
            pos = match.end()
        if pos < len(text):
            run = p.add_run(text[pos:])
            set_run_font(run, east, size, bold=bold)

    # ---------- structure ----------
    def h1(self, text: str, *, numbered: bool = True, page_break: bool = True,
           toc: bool = True) -> None:
        p = self.doc.add_paragraph()
        para_format(p, line=24, before=0, after=30, align=WD_ALIGN_PARAGRAPH.CENTER,
                    keep_next=True, page_break=page_break)
        run = p.add_run(text)
        set_run_font(run, HEAD_FONT, SIZE["xiaoer"], bold=False)
        if toc:
            self.seen_headings.append((1, text))

    def h2(self, text: str, *, page_break: bool = False) -> None:
        p = self.doc.add_paragraph()
        para_format(p, line=22, before=10, after=18, align=WD_ALIGN_PARAGRAPH.LEFT,
                    keep_next=True, page_break=page_break)
        run = p.add_run(text)
        set_run_font(run, HEAD_FONT, SIZE["san"], bold=False)
        self.seen_headings.append((2, text))

    def h3(self, text: str) -> None:
        p = self.doc.add_paragraph()
        para_format(p, line=20, before=6, after=12, align=WD_ALIGN_PARAGRAPH.LEFT, keep_next=True)
        run = p.add_run(text)
        set_run_font(run, HEAD_FONT, SIZE["xiaosan"], bold=False)
        self.seen_headings.append((3, text))

    def h4(self, text: str) -> None:
        p = self.doc.add_paragraph()
        para_format(p, line=20, before=3, after=9, align=WD_ALIGN_PARAGRAPH.LEFT, keep_next=True)
        run = p.add_run(text)
        set_run_font(run, HEAD_FONT, SIZE["xiaosi"], bold=True)

    def p(self, text: str, *, indent: bool = True, bold: bool = False,
          align=WD_ALIGN_PARAGRAPH.LEFT, size: float = SIZE["xiaosi"],
          before: float = 0, after: float = 0, count: bool = True) -> None:
        p = self.doc.add_paragraph()
        para_format(p, line=20, before=before, after=after, indent=24 if indent else 0, align=align)
        self._emit_text(p, text, size, BODY_FONT, bold=bold)
        if count and self.in_body:
            self.body_cjk += len(CJK_RE.findall(CITATION_RE.sub("", text)))

    def bullets(self, items: list[str], *, numbered: bool = False) -> None:
        for idx, item in enumerate(items, start=1):
            prefix = f"（{idx}）" if numbered else "· "
            p = self.doc.add_paragraph()
            para_format(p, line=20, indent=24, align=WD_ALIGN_PARAGRAPH.LEFT)
            self._emit_text(p, prefix + item, SIZE["xiaosi"], BODY_FONT)
            if self.in_body:
                self.body_cjk += len(CJK_RE.findall(item))

    def fig(self, path: str | Path, caption: str, width_cm: float = 15.5,
            *, note: str | None = None) -> None:
        p = self.doc.add_paragraph()
        para_format(p, line=14, before=6, after=3, align=WD_ALIGN_PARAGRAPH.CENTER, keep_next=True)
        p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
        run = p.add_run()
        run.add_picture(str(path), width=Cm(width_cm))
        cap = self.doc.add_paragraph()
        para_format(cap, line=16, before=0, after=6, align=WD_ALIGN_PARAGRAPH.CENTER)
        self._emit_text(cap, caption, SIZE["wu"], BODY_FONT)
        if note:
            n = self.doc.add_paragraph()
            para_format(n, line=14, before=0, after=6, align=WD_ALIGN_PARAGRAPH.LEFT)
            self._emit_text(n, note, SIZE["xiaowu"], BODY_FONT)

    def table(self, caption: str, header: list[str], rows: list[list[str]],
              widths: list[float], *, font_size: float = 9, note: str | None = None,
              align: list[str] | None = None, header_align: str = "center") -> None:
        cap = self.doc.add_paragraph()
        para_format(cap, line=16, before=8, after=3, align=WD_ALIGN_PARAGRAPH.CENTER, keep_next=True)
        self._emit_text(cap, caption, SIZE["wu"], BODY_FONT)
        table = self.doc.add_table(rows=1, cols=len(header))
        table.alignment = WD_TABLE_ALIGNMENT.CENTER
        table.autofit = False
        for idx, width in enumerate(widths):
            table.columns[idx].width = Cm(width)
        set_table_borders(table)
        header_row = table.rows[0]
        tr_pr = header_row._tr.get_or_add_trPr()
        tbl_header = OxmlElement("w:tblHeader")
        tr_pr.append(tbl_header)
        for idx, text in enumerate(header):
            cell = header_row.cells[idx]
            cell.width = Cm(widths[idx])
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            p = cell.paragraphs[0]
            para_format(p, line=14, before=2, after=2, align=WD_ALIGN_PARAGRAPH.CENTER)
            run = p.add_run(text)
            set_run_font(run, BODY_FONT, font_size, bold=True)
        for row in rows:
            cells = table.add_row().cells
            for idx, text in enumerate(row):
                cell = cells[idx]
                cell.width = Cm(widths[idx])
                cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
                p = cell.paragraphs[0]
                a = WD_ALIGN_PARAGRAPH.CENTER
                if align and idx < len(align):
                    a = {"left": WD_ALIGN_PARAGRAPH.LEFT, "center": WD_ALIGN_PARAGRAPH.CENTER,
                         "right": WD_ALIGN_PARAGRAPH.RIGHT}[align[idx]]
                para_format(p, line=14, before=1, after=1, align=a)
                self._emit_text(p, text, font_size, BODY_FONT)
        if note:
            n = self.doc.add_paragraph()
            para_format(n, line=14, before=2, after=6, align=WD_ALIGN_PARAGRAPH.LEFT)
            self._emit_text(n, note, SIZE["xiaowu"], BODY_FONT)

    def formula(self, parts: list[tuple[str, bool]], number: str) -> None:
        p = self.doc.add_paragraph()
        para_format(p, line=20, before=4, after=4, align=WD_ALIGN_PARAGRAPH.LEFT)
        pf = p.paragraph_format
        pf.tab_stops.add_tab_stop(Cm(CONTENT_WIDTH_CM / 2), WD_TAB_ALIGNMENT.CENTER)
        pf.tab_stops.add_tab_stop(Cm(CONTENT_WIDTH_CM), WD_TAB_ALIGNMENT.RIGHT)
        run = p.add_run("\t")
        set_run_font(run, BODY_FONT, 11)
        for text, italic in parts:
            for token in re.split(r"(~[^~]*~|\^[^\^]*\^)", text):
                if not token:
                    continue
                base, sub, sup = token, False, False
                if token.startswith("~") and token.endswith("~") and len(token) > 1:
                    base, sub = token[1:-1], True
                elif token.startswith("^") and token.endswith("^") and len(token) > 1:
                    base, sup = token[1:-1], True
                run = p.add_run(base)
                set_run_font(run, BODY_FONT, 11, ascii_font="Cambria Math", italic=italic)
                run.font.subscript = sub
                run.font.superscript = sup
        run = p.add_run("\t(" + number + ")")
        set_run_font(run, BODY_FONT, SIZE["xiaosi"])

    def algo(self, caption: str, lines: list[str], *, width_cm: float = 15.8,
             font_size: float = 8.5) -> None:
        cap = self.doc.add_paragraph()
        para_format(cap, line=16, before=8, after=3, align=WD_ALIGN_PARAGRAPH.CENTER, keep_next=True)
        self._emit_text(cap, caption, SIZE["wu"], BODY_FONT)
        table = self.doc.add_table(rows=1, cols=1)
        table.alignment = WD_TABLE_ALIGNMENT.CENTER
        table.autofit = False
        set_table_borders(table)
        cell = table.rows[0].cells[0]
        cell.width = Cm(width_cm)
        shade_cell(cell, "F7F7F7")
        p = cell.paragraphs[0]
        para_format(p, line=12, before=4, after=4, align=WD_ALIGN_PARAGRAPH.LEFT)
        for idx, line in enumerate(lines):
            run = p.add_run(line)
            set_run_font(run, BODY_FONT, font_size, ascii_font="Consolas")
            if idx < len(lines) - 1:
                run.add_break()
        spacer = self.doc.add_paragraph()
        para_format(spacer, line=6, before=0, after=0)

    def code(self, text: str, *, caption: str | None = None, width_cm: float = 15.8,
             font_size: float = 8.5) -> None:
        if caption:
            cap = self.doc.add_paragraph()
            para_format(cap, line=16, before=6, after=3, align=WD_ALIGN_PARAGRAPH.CENTER, keep_next=True)
            self._emit_text(cap, caption, SIZE["wu"], BODY_FONT)
        table = self.doc.add_table(rows=1, cols=1)
        table.alignment = WD_TABLE_ALIGNMENT.CENTER
        table.autofit = False
        set_table_borders(table)
        cell = table.rows[0].cells[0]
        cell.width = Cm(width_cm)
        shade_cell(cell, "F7F7F7")
        p = cell.paragraphs[0]
        para_format(p, line=12, before=4, after=4, align=WD_ALIGN_PARAGRAPH.LEFT)
        lines = text.rstrip("\n").split("\n")
        for idx, line in enumerate(lines):
            run = p.add_run(line if line else " ")
            set_run_font(run, BODY_FONT, font_size, ascii_font="Consolas")
            if idx < len(lines) - 1:
                run.add_break()
        spacer = self.doc.add_paragraph()
        para_format(spacer, line=6, before=0, after=0)

    def page_break(self) -> None:
        p = self.doc.add_paragraph()
        para_format(p, line=1)
        from docx.enum.text import WD_BREAK
        p.add_run().add_break(WD_BREAK.PAGE)
