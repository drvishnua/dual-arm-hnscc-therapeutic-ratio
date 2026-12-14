"""Post-process outputs/manuscript_blinded_v3.docx for clean table widths and 9pt font."""

from pathlib import Path
from docx import Document
from docx.shared import Inches, Pt


def set_col_widths(table, widths_in: list[float], font_pt: float = 8.5) -> None:
    table.autofit = False
    for row in table.rows:
        for idx, cell in enumerate(row.cells):
            if idx < len(widths_in):
                cell.width = Inches(widths_in[idx])
            for para in cell.paragraphs:
                for run in para.runs:
                    run.font.size = Pt(font_pt)


def main() -> None:
    doc_path = Path("outputs/manuscript_blinded_v3.docx")
    doc = Document(doc_path)

    # Widen page margins slightly (0.65 in) so 6.5 -> 7.2 in usable width
    for sec in doc.sections:
        sec.left_margin = Inches(0.65)
        sec.right_margin = Inches(0.65)

    # Table 1 (8 cols, total ~7.2 in)
    if len(doc.tables) >= 1:
        set_col_widths(doc.tables[0], [0.65, 0.75, 0.85, 1.15, 0.65, 1.05, 0.95, 1.15], font_pt=8.5)
    # Table 2 (7 cols, total ~7.2 in)
    if len(doc.tables) >= 2:
        set_col_widths(doc.tables[1], [0.95, 1.75, 0.55, 1.35, 0.65, 0.95, 1.00], font_pt=8.0)
    # Table 3 (8 cols, total ~7.2 in)
    if len(doc.tables) >= 3:
        set_col_widths(doc.tables[2], [0.40, 1.15, 0.95, 1.45, 0.60, 0.60, 1.15, 0.90], font_pt=8.0)

    doc.save(doc_path)
    print(f"Formatted {len(doc.tables)} tables in {doc_path}")


if __name__ == "__main__":
    main()
