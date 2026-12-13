"""Build a clean, submission-ready Word (.docx) manuscript from sclazy_software_manuscript.md."""

from __future__ import annotations

import re
import sys
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_MD = ROOT / "manuscript" / "sclazy_software_manuscript.md"
DEFAULT_DOCX = Path(__file__).resolve().parent / "scLazy_manuscript_submission.docx"


def _clean_math_to_unicode(text: str) -> str:
    """Convert inline LaTeX math expressions to clean Unicode for Word readability."""
    sub_map = str.maketrans("0123456789+-=()aeijknoprsx", "₀₁₂₃₄₅₆₇₈₉₊₋₌₍₎ₐₑᵢⱼₖₙₒₚᵣₛₓ")
    sup_map = str.maketrans("0123456789+-=()", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁼⁽⁾")

    def _conv_math(expr: str) -> str:
        s = expr.strip()
        s = s.replace(r"\le", "≤").replace(r"\ge", "≥").replace(r"\times", "×")
        s = s.replace(r"\sum", "Σ").replace(r"\cdot", "·").replace(r"\frac{1}{2}", "1/2")
        s = s.replace(r"\tilde{X}", "X̃")
        s = re.sub(r"\\text\{([^}]*)\}", r"\1", s)
        s = re.sub(r"_\{([^}]*)\}", lambda m: m.group(1), s)
        s = re.sub(r"\^\{([^}]*)\}", lambda m: m.group(1).translate(sup_map), s)
        s = re.sub(r"\^(-?\d+)", lambda m: m.group(1).translate(sup_map), s)
        s = re.sub(r"_([A-Za-z0-9]+)", r"_\1", s)
        return s

    # Replace $...$ math spans cleanly
    text = re.sub(r"\$([^$]+)\$", lambda m: _conv_math(m.group(1)), text)
    # Also clean any plain-text exponent like 10^-13 inside prose/code
    text = re.sub(r"10\^(-?\d+)", lambda m: "10" + m.group(1).translate(sup_map), text)
    return text


def add_formatted_runs(p, text: str) -> None:
    """Render inline markdown (**bold**, *italic*, `code`, including nested `code` in bold) into Word runs."""
    text = _clean_math_to_unicode(text)

    def _emit_segment(seg: str, *, bold: bool = False, italic: bool = False) -> None:
        # Handle inline `code` and ^superscript (e.g., ^1,2,# or ^1,* or ^* or ^#)
        tok_pat = re.compile(r"(`[^`]+`|\^[0-9,#*]+)")
        pos = 0
        for cm in tok_pat.finditer(seg):
            if cm.start() > pos:
                r = p.add_run(seg[pos : cm.start()])
                if bold:
                    r.bold = True
                if italic:
                    r.italic = True
            t = cm.group(1)
            if t.startswith("`") and t.endswith("`"):
                r = p.add_run(t[1:-1])
                r.font.name = "Consolas"
                r.font.size = Pt(9.5)
            else:
                r = p.add_run(t[1:])
                r.font.superscript = True
            if bold:
                r.bold = True
            if italic:
                r.italic = True
            pos = cm.end()
        if pos < len(seg):
            r = p.add_run(seg[pos:])
            if bold:
                r.bold = True
            if italic:
                r.italic = True

    # Protect ^... superscripts (which may contain '*') from matching *italic* spans
    sup_placeholders: list[str] = []
    def _stash_sup(m):
        sup_placeholders.append(m.group(0))
        return f"\x00SUP{len(sup_placeholders) - 1}\x00"

    protected = re.sub(r"\^[0-9,#*]+", _stash_sup, text)

    def _restore(s: str) -> str:
        for idx_s, val_s in enumerate(sup_placeholders):
            s = s.replace(f"\x00SUP{idx_s}\x00", val_s)
        return s

    pattern = re.compile(r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`)")
    pos = 0
    for m in pattern.finditer(protected):
        if m.start() > pos:
            _emit_segment(_restore(protected[pos : m.start()]))
        tok = m.group(0)
        if tok.startswith("**") and tok.endswith("**"):
            _emit_segment(_restore(tok[2:-2]), bold=True)
        elif tok.startswith("*") and tok.endswith("*"):
            _emit_segment(_restore(tok[1:-1]), italic=True)
        elif tok.startswith("`") and tok.endswith("`"):
            _emit_segment(_restore(tok))
        pos = m.end()
    if pos < len(protected):
        _emit_segment(_restore(protected[pos:]))


def add_markdown_table(doc: Document, lines: list[str]) -> None:
    rows = []
    for line in lines:
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if all(re.fullmatch(r":?-+:?", c) for c in cells):
            continue
        rows.append(cells)
    if not rows:
        return
    ncols = max(len(r) for r in rows)
    from docx.oxml import OxmlElement

    tbl = doc.add_table(rows=len(rows), cols=ncols)
    tbl.style = "Light Grid Accent 1"
    for r_idx, row in enumerate(rows):
        trPr = tbl.rows[r_idx]._tr.get_or_add_trPr()
        trPr.append(OxmlElement("w:cantSplit"))
        if r_idx == 0:
            trPr.append(OxmlElement("w:tblHeader"))
        for c_idx, val in enumerate(row):
            cell = tbl.cell(r_idx, c_idx)
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(2)
            p.paragraph_format.space_after = Pt(2)
            add_formatted_runs(p, val)
            for run in p.runs:
                run.font.size = Pt(8.5)
                if r_idx == 0:
                    run.bold = True
    doc.add_paragraph()


def main() -> None:
    md_path = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else DEFAULT_MD
    out_docx = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else DEFAULT_DOCX
    md_text = md_path.read_text(encoding="utf-8")

    # Verify Abstract word count (English draft)
    abs_match = re.search(r"## Abstract\s+(.*?)\*\*Keywords:\*\*", md_text, flags=re.S)
    if abs_match:
        abs_clean = re.sub(r"[*`$]", "", abs_match.group(1))
        abs_words = len(abs_clean.split())
        print(f"Abstract word count: {abs_words} words")

    doc = Document()
    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
    normal.font.size = Pt(10.5)
    normal.paragraph_format.line_spacing = 1.2
    normal.paragraph_format.space_after = Pt(6)

    for sec in doc.sections:
        sec.top_margin = Inches(0.85)
        sec.bottom_margin = Inches(0.85)
        sec.left_margin = Inches(0.9)
        sec.right_margin = Inches(0.9)

    lines = md_text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].rstrip()
        if not line or line.strip() == "---":
            i += 1
            continue

        # Fenced code block (```python ... ```)
        if line.strip().startswith("```"):
            i += 1
            code_lines = []
            while i < len(lines) and not lines[i].strip().startswith("```"):
                code_lines.append(lines[i])
                i += 1
            i += 1  # consume closing ```
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.25)
            p.paragraph_format.space_before = Pt(3)
            p.paragraph_format.space_after = Pt(6)
            p.paragraph_format.line_spacing = 1.05
            r = p.add_run("\n".join(code_lines))
            r.font.name = "Consolas"
            r.font.size = Pt(8.5)
            continue

        # Table block
        if line.lstrip().startswith("|"):
            tlines = []
            while i < len(lines) and lines[i].lstrip().startswith("|"):
                tlines.append(lines[i])
                i += 1
            add_markdown_table(doc, tlines)
            continue

        # Image embed
        img_m = re.match(r"^!\[\]\(([^)]+)\)$", line.strip())
        if img_m:
            img_path = (md_path.parent / img_m.group(1)).resolve()
            if img_path.exists():
                p = doc.add_paragraph()
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p.add_run().add_picture(str(img_path), width=Inches(6.4))
            i += 1
            continue

        # Headings
        if line.startswith("# "):
            p = doc.add_paragraph()
            p.paragraph_format.space_after = Pt(8)
            r = p.add_run(line[2:].strip())
            r.bold = True
            r.font.size = Pt(14.5)
            r.font.color.rgb = RGBColor(0x11, 0x22, 0x44)
        elif line.startswith("## "):
            doc.add_heading(line[3:].strip().replace("`", ""), level=1)
        elif line.startswith("### "):
            doc.add_heading(line[4:].strip().replace("`", ""), level=2)
        elif re.match(r"^\d+\.\s+", line) or line.startswith("- "):
            p = doc.add_paragraph(style="List Bullet" if line.startswith("- ") else "Normal")
            add_formatted_runs(p, line[2:] if line.startswith("- ") else line)
        else:
            p = doc.add_paragraph()
            add_formatted_runs(p, line)
        i += 1

    doc.save(str(out_docx))
    print(f"Saved Word document: {out_docx} ({out_docx.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
