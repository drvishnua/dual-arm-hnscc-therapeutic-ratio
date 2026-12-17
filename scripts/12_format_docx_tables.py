"""Post-process outputs/manuscript_blinded_v48.docx: Times New Roman font, automatic page numbering, true landscape Tables 1-3, compact Table 3 single-page fit, cantSplit/tblHeader, blank author metadata."""

from pathlib import Path
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt


def set_table_formatting(
    table,
    widths_in: list[float],
    font_pt: float = 8.0,
    cell_pad_dxa: int = 25,
    space_pt: float = 0.5,
    line_spacing: float | None = None,
) -> None:
    table.autofit = False
    for r_idx, row in enumerate(table.rows):
        trPr = row._tr.get_or_add_trPr()
        trPr.append(OxmlElement("w:cantSplit"))
        if r_idx == 0:
            trPr.append(OxmlElement("w:tblHeader"))
        for c_idx, cell in enumerate(row.cells):
            if c_idx < len(widths_in):
                cell.width = Inches(widths_in[c_idx])
            tcPr = cell._tc.get_or_add_tcPr()
            tcMar = OxmlElement("w:tcMar")
            for side in ("top", "bottom"):
                el = OxmlElement(f"w:{side}")
                el.set(qn("w:w"), str(cell_pad_dxa))
                el.set(qn("w:type"), "dxa")
                tcMar.append(el)
            tcPr.append(tcMar)
            for para in cell.paragraphs:
                para.paragraph_format.space_before = Pt(space_pt)
                para.paragraph_format.space_after = Pt(space_pt)
                if line_spacing is not None:
                    para.paragraph_format.line_spacing = line_spacing
                for run in para.runs:
                    run.font.name = "Times New Roman"
                    run.font.size = Pt(font_pt)


def insert_section_break_before_or_after(element, landscape: bool) -> None:
    p = OxmlElement("w:p")
    pPr = OxmlElement("w:pPr")
    sectPr = OxmlElement("w:sectPr")
    pgSz = OxmlElement("w:pgSz")
    if landscape:
        pgSz.set(qn("w:w"), str(int(11.0 * 1440)))
        pgSz.set(qn("w:h"), str(int(8.5 * 1440)))
        pgSz.set(qn("w:orient"), "landscape")
    else:
        pgSz.set(qn("w:w"), str(int(8.5 * 1440)))
        pgSz.set(qn("w:h"), str(int(11.0 * 1440)))
        pgSz.set(qn("w:orient"), "portrait")
    pgMar = OxmlElement("w:pgMar")
    margin_twips = str(int(0.55 * 1440)) if landscape else str(int(0.85 * 1440))
    for side in ("top", "bottom", "left", "right"):
        pgMar.set(qn(f"w:{side}"), margin_twips)
    sectPr.append(pgSz)
    sectPr.append(pgMar)
    pPr.append(sectPr)
    p.append(pPr)
    element.addnext(p)


def _unwrap_data_table(tbl):
    if len(tbl.rows) == 1 and len(tbl.columns) == 1 and tbl.rows[0].cells[0].tables:
        return tbl.rows[0].cells[0].tables[0]
    return tbl


def add_page_number_footer(doc: Document) -> None:
    sec0 = doc.sections[0]
    footer = sec0.footer
    footer.is_linked_to_previous = False
    p = footer.paragraphs[0] if footer.paragraphs else footer.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    # Clear existing runs
    for r in list(p.runs):
        r._element.getparent().remove(r._element)
    fld = OxmlElement("w:fldSimple")
    fld.set(qn("w:instr"), "PAGE")
    r = OxmlElement("w:r")
    rPr = OxmlElement("w:rPr")
    rFonts = OxmlElement("w:rFonts")
    rFonts.set(qn("w:ascii"), "Times New Roman")
    rFonts.set(qn("w:hAnsi"), "Times New Roman")
    sz = OxmlElement("w:sz")
    sz.set(qn("w:val"), "20")
    rPr.append(rFonts)
    rPr.append(sz)
    r.append(rPr)
    t = OxmlElement("w:t")
    t.text = "1"
    r.append(t)
    fld.append(r)
    p._p.append(fld)

    # Propagate footerReference from final sectPr to all inline sectPr elements
    final_sectPr = doc.sections[-1]._sectPr
    frefs = final_sectPr.findall(qn("w:footerReference"))
    if not frefs:
        frefs = sec0._sectPr.findall(qn("w:footerReference"))
    if frefs:
        rid = frefs[0].get(qn("r:id"))
        for sectPr in doc.element.body.iter(qn("w:sectPr")):
            existing = sectPr.findall(qn("w:footerReference"))
            if not existing:
                fref = OxmlElement("w:footerReference")
                fref.set(qn("w:type"), "default")
                fref.set(qn("r:id"), rid)
                sectPr.append(fref)


def main() -> None:
    doc_path = Path("outputs/manuscript_blinded_v48.docx")
    doc = Document(doc_path)

    # Clear blinding metadata
    doc.core_properties.author = ""
    doc.core_properties.last_modified_by = ""
    doc.core_properties.comments = ""

    # Standardize font to plain Times New Roman across body paragraphs
    for i, para in enumerate(doc.paragraphs):
        style_name = (para.style.name or "") if para.style else ""
        for run in para.runs:
            run.font.name = "Times New Roman"
            if i == 0:
                run.font.size = Pt(16)
            elif "Heading" not in style_name and not run.font.size:
                run.font.size = Pt(10.5)
        if para.paragraph_format.space_after and para.paragraph_format.space_after > Pt(3):
            para.paragraph_format.space_after = Pt(2)
        if para.paragraph_format.space_before and para.paragraph_format.space_before > Pt(8):
            para.paragraph_format.space_before = Pt(6)

    for sec in doc.sections:
        sec.left_margin = Inches(0.85)
        sec.right_margin = Inches(0.85)

    # Format Table 1 in its own true Landscape section
    if len(doc.tables) >= 1:
        t1_el = doc.tables[0]._tbl
        t1_prev = t1_el.getprevious()
        if t1_prev is not None:
            insert_section_break_before_or_after(t1_prev, landscape=False)
        insert_section_break_before_or_after(t1_el, landscape=True)
        t1_data = _unwrap_data_table(doc.tables[0])
        set_table_formatting(t1_data, [1.15, 0.90, 0.72, 0.85, 0.88, 1.05, 0.95, 0.85, 0.85, 0.95, 0.75], font_pt=8.0, cell_pad_dxa=25)

    # Wrap Table 2 and Table 3 in a true Landscape section
    if len(doc.tables) >= 3:
        t2_el = doc.tables[1]._tbl
        t3_el = doc.tables[2]._tbl
        prev_el = t2_el.getprevious()
        if prev_el is not None:
            insert_section_break_before_or_after(prev_el, landscape=False)
        insert_section_break_before_or_after(t3_el, landscape=True)

        t2_data = _unwrap_data_table(doc.tables[1])
        t3_data = _unwrap_data_table(doc.tables[2])
        br_p = OxmlElement("w:p")
        br_r = OxmlElement("w:r")
        br_el = OxmlElement("w:br")
        br_el.set(qn("w:type"), "page")
        br_r.append(br_el)
        br_p.append(br_r)
        t3_el.addprevious(br_p)

        set_table_formatting(t2_data, [0.95, 1.85, 1.35, 1.85, 1.35, 2.55], font_pt=8.0, cell_pad_dxa=30)
        set_table_formatting(
            t3_data,
            [0.45, 1.65, 1.05, 0.95, 0.55, 1.15, 0.55, 0.55, 0.55, 0.78, 0.50, 0.90],
            font_pt=7.5,
            cell_pad_dxa=18,
            space_pt=0.0,
            line_spacing=1.0,
        )

    add_page_number_footer(doc)
    doc.save(doc_path)
    print(f"Formatted {len(doc.tables)} tables (Times New Roman, page numbering, landscape Tables 1-3) and cleared metadata in {doc_path}")


if __name__ == "__main__":
    main()
