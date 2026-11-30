#!/usr/bin/env python3
"""panel_coverage.py — per-target coverage and coverage gaps for a gene panel.

Inputs
  --depth   per-base depth TSV: chrom  pos(1-based)  depth   (samtools depth -a output)
  --targets BED (0-based, half-open): chrom start end name
Outputs
  <prefix>.targets.tsv   one row per target: mean depth, % bases >= threshold
  <prefix>.gaps.bed      merged regions below threshold (BED, 0-based)
  <prefix>.provenance.json   tool version, parameters, input checksums, timestamp

Example
  python panel_coverage.py --depth data/S1.depth.tsv --targets data/panel.bed \\
         --min-depth 20 --out results/S1
Exit codes: 0 ok, 2 bad input.
"""
import argparse
import hashlib
import json
import logging
import sys
from datetime import datetime, timezone
from pathlib import Path

__version__ = "1.0.0"
log = logging.getLogger("panel_coverage")


class InputError(Exception):
    pass


# ---------------------------------------------------------------- pure functions (unit-tested)
def read_bed(path):
    targets = []
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                raise InputError(f"{path}:{n}: expected >= 4 columns (chrom start end name)")
            chrom, start, end, name = f[0], int(f[1]), int(f[2]), f[3]
            if start < 0 or end <= start:
                raise InputError(f"{path}:{n}: invalid interval {start}-{end}")
            targets.append((chrom, start, end, name))
    if not targets:
        raise InputError(f"{path}: no targets")
    return targets


def read_depth(path):
    """Returns {chrom: {pos1: depth}}."""
    depth = {}
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            f = line.split()
            if len(f) != 3:
                raise InputError(f"{path}:{n}: expected 3 columns")
            depth.setdefault(f[0], {})[int(f[1])] = int(f[2])
    return depth


def low_runs(positions_depths, min_depth):
    """Merge consecutive 1-based positions with depth < min_depth into BED intervals."""
    gaps, start, prev = [], None, None
    for pos, d in positions_depths:
        low = d < min_depth
        if low and start is None:
            start = pos
        if start is not None and (not low or (prev is not None and pos != prev + 1)):
            gaps.append((start - 1, prev))          # 1-based [start, prev] -> BED [start-1, prev)
            start = pos if low else None
        prev = pos
    if start is not None:
        gaps.append((start - 1, prev))
    return gaps


def merge_gaps(gaps, max_distance):
    """Merge BED gaps (chrom, start, end, name) closer than max_distance bp (like bedtools merge -d)."""
    merged = []
    for g in sorted(gaps):
        if merged and g[0] == merged[-1][0] and g[3] == merged[-1][3] and g[1] - merged[-1][2] <= max_distance:
            merged[-1] = (g[0], merged[-1][1], max(g[2], merged[-1][2]), g[3])
        else:
            merged.append(g)
    return merged


def target_stats(target, depth, min_depth):
    chrom, s, e, name = target
    chrom_depth = depth.get(chrom, {})
    # BED [s, e) covers 1-based positions s+1 .. e. Missing positions = depth 0.
    vals = [(p, chrom_depth.get(p, 0)) for p in range(s + 1, e + 1)]
    d = [v for _, v in vals]
    stats = {"chrom": chrom, "start": s, "end": e, "name": name, "length": e - s,
             "mean_depth": round(sum(d) / len(d), 1),
             f"pct_ge_{min_depth}x": round(100 * sum(x >= min_depth for x in d) / len(d), 1)}
    gaps = [(chrom, gs, ge, name) for gs, ge in low_runs(vals, min_depth)]
    return stats, gaps


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


# ---------------------------------------------------------------- CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--depth", required=True, type=Path)
    ap.add_argument("--targets", required=True, type=Path)
    ap.add_argument("--min-depth", type=int, default=20)
    ap.add_argument("--merge-distance", type=int, default=0,
                    help="merge gaps separated by <= N bp (default 0)")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("-v", "--verbose", action="store_true")
    ap.add_argument("--version", action="version", version=__version__)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s", stream=sys.stderr)
    try:
        for p in (args.depth, args.targets):
            if not p.is_file():
                raise InputError(f"missing input: {p}")
        targets = read_bed(args.targets)
        depth = read_depth(args.depth)
        missing = {t[0] for t in targets} - set(depth)
        if missing:
            log.warning("chromosomes in BED but not in depth file (treated as 0x): %s — check chr naming!",
                        sorted(missing))
    except InputError as e:
        log.error(str(e))
        return 2

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    rows, all_gaps = [], []
    for t in targets:
        st, gaps = target_stats(t, depth, args.min_depth)
        rows.append(st); all_gaps.extend(gaps)
    cols = list(rows[0])
    with open(f"{out}.targets.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    all_gaps = merge_gaps(all_gaps, args.merge_distance)
    with open(f"{out}.gaps.bed", "w") as fh:
        for g in all_gaps:
            fh.write("\t".join(map(str, g)) + "\n")
    prov = {"tool": "panel_coverage.py", "version": __version__, "python": sys.version.split()[0],
            "parameters": {"min_depth": args.min_depth, "merge_distance": args.merge_distance},
            "inputs": {str(args.depth): sha256(args.depth), str(args.targets): sha256(args.targets)},
            "utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    Path(f"{out}.provenance.json").write_text(json.dumps(prov, indent=2) + "\n")
    n_fail = sum(r[f"pct_ge_{args.min_depth}x"] < 100 for r in rows)
    log.info("%d targets, %d with gaps, %d gap intervals -> %s.*", len(rows), n_fail, len(all_gaps), out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
