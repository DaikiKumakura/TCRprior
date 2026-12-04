"""Inspect the DeWitt/Zenodo pubtcrs archive without trusting its contents.

Usage:
    python -I tools/inspect_dewitt.py <path-to-extracted-dir>

Reports, for the M occurrence matrix and companion files:
  - file inventory (name, size, line count, first lines)
  - inferred format of the occurrence matrix
  - number of unique TCRs and number of donors
  - distribution of per-TCR donor occurrence counts
Nothing is written outside the directory given on the command line.
"""
import os
import sys
import collections


def human(n):
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024 or unit == "GB":
            return f"{n:,.1f} {unit}" if unit != "B" else f"{n:,} B"
        n /= 1024


def head_bytes(path, n=400):
    with open(path, "rb") as fh:
        return fh.read(n)


def inventory(root):
    rows = []
    for dirpath, _dirnames, filenames in os.walk(root):
        for name in sorted(filenames):
            full = os.path.join(dirpath, name)
            rel = os.path.relpath(full, root)
            try:
                size = os.path.getsize(full)
            except OSError as exc:
                print(f"  !! {rel}: {exc}")
                continue
            rows.append((rel, size, full))
    rows.sort(key=lambda r: -r[1])
    print(f"=== file inventory ({len(rows)} files) ===")
    for rel, size, _full in rows:
        print(f"  {human(size):>12}  {rel}")
    return rows


def preview(rows, limit=25):
    print("\n=== previews (first 3 lines of the largest text files) ===")
    for rel, size, full in rows[:limit]:
        raw = head_bytes(full)
        if b"\x00" in raw:
            print(f"\n-- {rel} ({human(size)}): binary, first 60 bytes {raw[:60]!r}")
            continue
        text = raw.decode("utf-8", "replace")
        lines = text.splitlines()[:3]
        print(f"\n-- {rel} ({human(size)}):")
        for line in lines:
            print(f"     {line[:200]}")


def count_lines(path):
    n = 0
    with open(path, "rb") as fh:
        for _ in fh:
            n += 1
    return n


def occurrence_stats(path):
    """Assume one line per TCR; count donors per line under several guesses."""
    print(f"\n=== occurrence stats for {path} ===")
    hist = collections.Counter()
    n_lines = 0
    sep_guess = None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            n_lines += 1
            if sep_guess is None:
                sep_guess = "\t" if "\t" in line else (" " if " " in line else ",")
                print(f"  separator guess: {sep_guess!r}")
            parts = line.split(sep_guess)
            # heuristic: first field is the TCR id, the rest are donor ids / bits
            hist[len(parts) - 1] += 1
    print(f"  lines (candidate unique TCRs): {n_lines:,}")
    common = hist.most_common(15)
    print("  donors-per-TCR (field count) distribution, top 15:")
    for k, v in sorted(common):
        print(f"    {k:>6} -> {v:,}")
    if hist:
        keys = [k for k in hist if k >= 0]
        print(f"  min={min(keys)} max={max(keys)}")
        total = sum(k * v for k, v in hist.items())
        print(f"  total donor-TCR incidences: {total:,}")


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    root = os.path.abspath(sys.argv[1])
    if not os.path.isdir(root):
        print(f"not a directory: {root}")
        return 2
    rows = inventory(root)
    preview(rows)
    if len(sys.argv) > 2:
        occurrence_stats(os.path.abspath(sys.argv[2]))
    else:
        print("\n(pass a second argument -- the occurrence-matrix file -- for donor-count stats)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
