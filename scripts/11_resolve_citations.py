"""Verify cited BibTeX keys & lint author metadata in manuscript_blinded_v44.qmd against references.bib."""

import argparse
from pathlib import Path
import re
import sys


def _extract_braced_field(entry_text: str, field_name: str) -> str | None:
    m = re.search(rf"\b{field_name}\s*=\s*\{{", entry_text, flags=re.IGNORECASE)
    if not m:
        return None
    start = m.end()
    depth = 1
    i = start
    while i < len(entry_text) and depth > 0:
        if entry_text[i] == "{":
            depth += 1
        elif entry_text[i] == "}":
            depth -= 1
        i += 1
    return entry_text[start : i - 1].strip() if depth == 0 else None


def lint_bib_authors(bib_txt: str, cited_keys: list[str]) -> list[str]:
    errors = []
    # Split entries by @type{key,
    entries = re.split(r"(?=@\w+\s*\{)", bib_txt)
    entry_map: dict[str, str] = {}
    for ent in entries:
        m = re.match(r"@\w+\s*\{\s*([^,\s]+)\s*,", ent)
        if m:
            entry_map[m.group(1)] = ent

    for key in cited_keys:
        ent = entry_map.get(key)
        if not ent:
            continue
        author_val = _extract_braced_field(ent, "author")
        if author_val is None:
            errors.append(f"{key}: missing author field")
            continue
        if re.match(r"^and\b", author_val, flags=re.IGNORECASE) or re.search(r"\band\s*$", author_val, flags=re.IGNORECASE):
            errors.append(f"{key}: leading or trailing 'and' in author field")
        if re.search(r"\band\s+and\b", author_val, flags=re.IGNORECASE):
            errors.append(f"{key}: empty 'and and' in author field")
        parts = [re.sub(r"\s+", " ", p.strip()) for p in re.split(r"\s+\band\b\s+", author_val, flags=re.IGNORECASE)]
        if any(p == "" for p in parts):
            errors.append(f"{key}: empty author token")
        seen = set()
        dups = []
        for p in parts:
            pl = p.lower()
            if pl in seen:
                dups.append(p)
            seen.add(pl)
        if dups:
            errors.append(f"{key}: duplicate author string(s): {dups}")
    return errors


def verify_only(qmd_path: Path, bib_path: Path) -> int:
    qmd_txt = qmd_path.read_text(encoding="utf-8")
    bib_txt = bib_path.read_text(encoding="utf-8")
    cites = sorted(set(re.findall(r"@([A-Za-z0-9_]+)", qmd_txt)))
    bib_keys = sorted(set(re.findall(r"@\w+\{([^,]+),", bib_txt)))
    missing = [c for c in cites if c not in bib_keys]
    unused = [b for b in bib_keys if b not in cites]
    author_errs = lint_bib_authors(bib_txt, cites)
    print(
        f"Verified {len(cites)} cited keys in {qmd_path.name} against {bib_path.name}. "
        f"Missing: {missing} | Unused: {unused} | Author linter errors: {len(author_errs)}"
    )
    if missing or unused or author_errs:
        print(f"ERROR: Missing={missing}, Unused={unused}, AuthorErrors={author_errs}", file=sys.stderr)
        return 1
    return 0


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true", default=True, help="Verify cited keys and author metadata (default)")
    parser.add_argument("--live-resolve", action="store_true", help="Check for unresolved [CITE: ...] tags")
    parser.add_argument("--qmd", default="outputs/manuscript_blinded_v47.qmd")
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
