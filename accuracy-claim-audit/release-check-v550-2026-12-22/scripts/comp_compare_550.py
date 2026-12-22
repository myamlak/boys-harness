"""Compare a v5.5.0 re-run of the composition driver (MSVC Release) with the deposited
v5.3.3 cells (harness v1.0.50, composition-audit/v533-rerun/results-<route>/cells.csv.xz):
returned values, published figure and figure ratio per row."""
import csv, lzma, sys, collections
new_path, old_path = sys.argv[1], sys.argv[2]
with open(new_path) as fn, lzma.open(old_path, "rt") as fo:
    rn, ro = csv.DictReader(fn), csv.DictReader(fo)
    nrows = val_diff = fig_diff = 0
    worst = collections.defaultdict(float); fig_change = collections.Counter(); val_lane = collections.Counter()
    over = 0
    for a, b in zip(rn, ro):
        nrows += 1
        key = ("precision", "route", "scheme", "partition", "pack", "form", "exp", "n", "x")
        assert all(a[k] == b[k] for k in key), (a, b)
        if a["value"] != b["value"]:
            val_diff += 1; val_lane[a["precision"]] += 1
        if a["figure"] != b["figure"]:
            fig_diff += 1; fig_change[(a["precision"], a["form"], b["figure"], a["figure"])] += 1
        fr = float(a["figure_ratio"]); worst[a["precision"]] = max(worst[a["precision"]], fr)
        if fr > 1 + 1e-9: over += 1
print("rows", nrows, "returned values differing", val_diff, dict(val_lane))
print("figure differing", fig_diff)
for k, v in sorted(fig_change.items())[:20]: print("  ", k, v)
print("worst figure ratio per lane at v5.5.0:", {k: round(v, 6) for k, v in worst.items()}, "rows over:", over)
