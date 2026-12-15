"""Inspect full row/column shapes of all raw files and write processed/column_shapes_summary.md."""

from pathlib import Path
import pandas as pd


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    raw_dir = root / "raw"
    processed_dir = root / "processed"
    processed_dir.mkdir(parents=True, exist_ok=True)

    files = [
        ("radbionet_hnscc_radioresistance.csv", ","),
        ("radbionet_mucositis.csv", ","),
        ("radbionet_protectors.csv", ","),
        ("radioprotectors_org.csv", ","),
        ("HNSC_survival.txt", "\t"),
        ("HNSC_clinicalMatrix.tsv", "\t"),
        ("HiSeqV2.gz", "\t"),
        ("Model.csv", ","),
        ("PortalCompounds.csv", ","),
        ("primary-screen-replicate-collapsed-logfold-change.csv", ","),
    ]

    lines = [
        "# Raw Dataset Full Shape & Schema Summary\n",
        "| File | Rows | Columns | Status / Notes |",
        "|---|---:|---:|---|",
    ]

    for fname, sep in files:
        fpath = raw_dir / fname
        if not fpath.exists():
            lines.append(f"| `{fname}` | 0 | 0 | Missing |")
            print(f"{fname}: MISSING")
            continue

        df = pd.read_csv(fpath, sep=sep, low_memory=False)
        n_rows, n_cols = df.shape
        note = "Empty fallback template (radioprotectors.org is JS-rendered)" if n_rows == 0 else f"First cols: {', '.join(map(str, df.columns[:5]))}"
        lines.append(f"| `{fname}` | {n_rows:,} | {n_cols:,} | {note} |")
        print(f"{fname}: {n_rows:,} rows x {n_cols:,} cols ({note})")

    out_md = processed_dir / "column_shapes_summary.md"
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    print(f"\nSaved full shape summary to {out_md}")


if __name__ == "__main__":
    main()
