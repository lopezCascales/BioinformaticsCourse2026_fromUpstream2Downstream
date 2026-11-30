"""Unit tests for panel_coverage.py.  Run: python -m pytest -q test_panel_coverage.py
(or without pytest: python test_panel_coverage.py)"""
import json
import tempfile
from pathlib import Path

import panel_coverage as pc


def test_low_runs_merges_consecutive_positions():
    vals = [(1, 30), (2, 5), (3, 5), (4, 30), (5, 2)]
    assert pc.low_runs(vals, 20) == [(1, 3), (4, 5)]        # BED: positions 2-3 and 5


def test_low_runs_all_good_and_all_bad():
    assert pc.low_runs([(1, 50), (2, 50)], 20) == []
    assert pc.low_runs([(10, 0), (11, 0), (12, 0)], 20) == [(9, 12)]


def test_low_runs_breaks_on_non_consecutive_positions():
    assert pc.low_runs([(1, 0), (2, 0), (10, 0)], 20) == [(0, 2), (9, 10)]


def test_threshold_is_inclusive():
    assert pc.low_runs([(1, 20), (2, 19)], 20) == [(1, 2)]   # 20x passes, 19x fails


def test_target_stats_uses_bed_half_open_and_missing_is_zero():
    depth = {"chr1": {p: 30 for p in range(101, 111)}}      # 1-based 101..110
    stats, gaps = pc.target_stats(("chr1", 100, 115, "T1"), depth, 20)   # covers 101..115
    assert stats["length"] == 15
    assert stats["pct_ge_20x"] == round(100 * 10 / 15, 1)
    assert gaps == [("chr1", 110, 115, "T1")]


def test_merge_gaps_distance():
    g = [("chr1", 0, 3, "T"), ("chr1", 5, 8, "T"), ("chr1", 20, 22, "T"), ("chr2", 23, 25, "T")]
    assert pc.merge_gaps(g, 0) == g
    assert pc.merge_gaps(g, 2) == [("chr1", 0, 8, "T"), ("chr1", 20, 22, "T"), ("chr2", 23, 25, "T")]


def test_bad_bed_raises():
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as fh:
        fh.write("chr1\t200\t100\tbad\n")
    try:
        pc.read_bed(fh.name)
        raise AssertionError("expected InputError")
    except pc.InputError:
        pass


def test_cli_end_to_end(tmp_path=None):
    tmp = Path(tmp_path or tempfile.mkdtemp())
    (tmp / "d.tsv").write_text("".join(f"chr1\t{p}\t{25 if p < 106 else 3}\n" for p in range(101, 111)))
    (tmp / "t.bed").write_text("chr1\t100\t110\tGENE1_ex1\n")
    assert pc.main(["--depth", str(tmp / "d.tsv"), "--targets", str(tmp / "t.bed"),
                    "--out", str(tmp / "out/S1")]) == 0
    assert (tmp / "out/S1.gaps.bed").read_text() == "chr1\t105\t110\tGENE1_ex1\n"
    prov = json.loads((tmp / "out/S1.provenance.json").read_text())
    assert prov["parameters"]["min_depth"] == 20 and len(prov["inputs"]) == 2


def test_cli_missing_input_returns_2():
    assert pc.main(["--depth", "nope.tsv", "--targets", "nope.bed", "--out", "x"]) == 2


if __name__ == "__main__":
    tests = [v for k, v in dict(globals()).items() if k.startswith("test_")]
    for t in tests:
        t()
    print(f"{len(tests)} tests passed")
