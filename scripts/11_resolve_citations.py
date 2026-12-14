"""Verify cited BibTeX keys in manuscript_blinded_v4.qmd against references.bib (--verify-only default)."""

import argparse
from pathlib import Path
import re
import sys


def verify_only(qmd_path: Path, bib_path: Path) -> int:
    qmd_txt = qmd_path.read_text(encoding="utf-8")
    bib_txt = bib_path.read_text(encoding="utf-8")
    cites = sorted(set(re.findall(r"@([A-Za-z0-9_]+)", qmd_txt)))
    bib_keys = sorted(set(re.findall(r"@\w+\{([^,]+),", bib_txt)))
    missing = [c for c in cites if c not in bib_keys]
    unused = [b for b in bib_keys if b not in cites]
    print(f"Verified {len(cites)} cited keys in {qmd_path.name} against {bib_path.name}. Missing: {missing} | Unused: {unused}")
    if missing or unused:
        print(f"ERROR: Missing={missing}, Unused={unused}", file=sys.stderr)
        return 1
    return 0


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true", default=True, help="Verify cited keys without modifying references.bib (default)")
    parser.add_argument("--live-resolve", action="store_true", help="Check for unresolved [CITE: ...] tags")
    parser.add_argument("--qmd", default="outputs/manuscript_blinded_v42.qmd")
    parser.add_argument("--bib", default="outputs/references.bib")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent.parent
    qmd_path = root / args.qmd
    bib_path = root / args.bib

    if args.live_resolve:
        tags = list(dict.fromkeys(re.findall(r"\[CITE: ([^\]]+)\]", qmd_path.read_text(encoding="utf-8"))))
        if not tags:
            print("No [CITE: ...] tags found; preserving existing outputs/references.bib")
            sys.exit(0)
        print(f"Found {len(tags)} unresolved [CITE: ...] tags: {tags}")
        sys.exit(1)

    sys.exit(verify_only(qmd_path, bib_path))


if __name__ == "__main__":
    main()
