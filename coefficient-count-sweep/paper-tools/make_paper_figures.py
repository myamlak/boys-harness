#!/usr/bin/env python3
"""Write the paper's plotted data from the deposited records.

    python tools/make_paper_figures.py [--harness-root PATH]

The two data figures of the main text and the residual figure of the
supplement read the CSV files written here.  Every value comes from a
deposited record: the Chebyshev counts from the corrected Chebyshev re-count,
the rational counts from the derived reported-count record, and the delivered
residuals from the 60-digit audit's blocks for the counted representation.  No
plotted value is typed in by hand.

The files are written under ``figures/`` and under ``supplement/figures/``;
the supplement is built from its own directory, so it needs its own copy.
"""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
sys.path.insert(0, str(HERE))
import check_paper_numbers as C  # noqa: E402 - beside this script by design

RECOUNT = "records/chebyshev_recount.json"
REPORTED = "results-corrected/reported-counts.json"
AUDIT = "results-corrected/corrected-counts-60dig.json"

TARGETS = [
    ("rel13", "rel:1e-13", 1e-13),
    ("abs", "abs:5e-14", 5e-14),
    ("rel14", "rel:1e-14", 1e-14),
]
# The Group A scaling grid, then the two named widths.  The first field is the
# corrected record's width_name, the second the re-count record's and the
# printed spelling, the third the width value.
WIDTHS = ([("m%d" % -p if p < 0 else "p%d" % p, "2^%d" % p, 2.0 ** p)
           for p in range(-7, 6)]
          + [("ship", "ship", 19.100151847891516),
             ("paper", "paper", 17.089489586712256)])

# The residual table prints the delivered error at the accepted count for the
# narrow end, the middle and the wide end of the grid and the ship width.  The
# two wide rational cells that carry a bracket or a later control (2^5 at
# 10^-13 and 10^-14 relative) are not part of that table and are not plotted.
RESIDUAL_WIDTHS = (("m7", "2^-7"), ("p0", "2^0"), ("p5", "2^5"),
                   ("ship", "ship"))
RESIDUAL_SKIP = {("p5", "rel13", "rat"), ("p5", "rel14", "rat")}


def _counted_error(reported_cell, audit_cell):
    """The binary64 delivered error of the representation the paper counts.

    The audit stores, for the recorded pair, the nominal truncation and the
    full stored witness separately, plus the re-solve at the control count.
    The reported mode selects which representation is counted, and the error
    plotted beside a count must be that representation's.
    """
    measurements = audit_cell["measurements"]
    fit = measurements["recorded_fit"]
    if reported_cell["count_mode"] == "nominal":
        return float(fit["nominal"]["grid_2001"]["e64"])
    if reported_cell["count_mode"] == "full":
        return float(fit["full"]["grid_2001"]["e64"])
    pair = reported_cell["reported_pair"]
    level = measurements["count60_level"]
    check = next(item for item in level["checks"]
                 if list(item["pair"]) == list(pair))
    return float(check["nominal"]["grid_2001"]["e64"])


def counts_rows(recount, reported):
    rows = []
    recount_cells = recount["cells"]
    reported_cells = reported["cells"]
    # After the numerator re-fits the reported count equals the nominal count
    # in every cell (Section S8); the record's ``reported_count`` is the
    # pre-refit diagnostic and is not plotted.
    total = 0
    for name, label, width in WIDTHS:
        row = {"name": label, "log2W": repr(math.log2(width))}
        for target, key, _ in TARGETS:
            cheb = next(cell for cell in recount_cells
                        if cell["target"] == key
                        and label in cell["width_names"])
            rat = next(cell for cell in reported_cells
                       if cell["target"] == key
                       and cell["width_name"] == name)
            total += rat["nominal_count"]
            row[target + "_cheb"] = cheb["new_stored"]
            row[target + "_rat"] = rat["nominal_count"]
            row["d_" + target] = (row[target + "_cheb"]
                                  - row[target + "_rat"])
        rows.append(row)
    expected = reported["summary"]["counts"]["nominal"]
    if total != expected:
        raise SystemExit(
            "the plotted rational total {} disagrees with the record's "
            "reported total {}".format(total, expected))
    return rows


def residual_rows(recount, reported, audit):
    rows = []
    recount_cells = recount["cells"]
    audit_cells = {(cell["target"], cell["width_name"]): cell
                   for cell in audit["cells"]}
    for short, label in RESIDUAL_WIDTHS:
        for target, key, value in TARGETS:
            for family in ("cheb", "rat"):
                if (short, target, family) in RESIDUAL_SKIP:
                    continue
                if family == "cheb":
                    cell = next(cell for cell in recount_cells
                                if cell["target"] == key
                                and label in cell["width_names"])
                    error = float(cell["delivered_abs"]
                                  if target == "abs"
                                  else cell["delivered_rel"])
                    stored = cell["new_stored"]
                else:
                    reported_cell = next(
                        cell for cell in reported["cells"]
                        if cell["target"] == key
                        and cell["width_name"] == short)
                    stored = reported_cell["reported_count"]
                    error = _counted_error(
                        reported_cell, audit_cells[(key, short)])
                rows.append({"width": label, "target": target,
                             "family": family, "stored": stored,
                             "ratio": repr(error / value)})
    return rows


def write_csv(path, fieldnames, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames,
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--harness-root", default=None,
                        help="papers-harness-repo checkout (default: the "
                             "checker's search path)")
    parser.add_argument("--paper-root", default=str(PAPER),
                        help="manuscript root (default: this paper)")
    args = parser.parse_args(argv)
    paper = Path(args.paper_root)
    records = C.Records(C._harness_root(args.harness_root), paper=paper)
    recount = json.loads(records.text(RECOUNT))
    reported = json.loads(records.text(REPORTED))
    audit = json.loads(records.text(AUDIT))

    counts = counts_rows(recount, reported)
    residual = residual_rows(recount, reported, audit)

    count_cols = ["name", "log2W", "rel13_cheb", "rel13_rat", "abs_cheb",
                  "abs_rat", "rel14_cheb", "rel14_rat", "d_rel13", "d_abs",
                  "d_rel14"]
    for root in (paper / "figures", paper / "supplement" / "figures"):
        write_csv(root / "counts.csv", count_cols, counts)
        write_csv(root / "residual.csv",
                  ["width", "target", "family", "stored", "ratio"], residual)
        for target, _, _ in TARGETS:
            for family in ("cheb", "rat"):
                series = [{"stored": row["stored"], "ratio": row["ratio"]}
                          for row in residual
                          if row["target"] == target
                          and row["family"] == family]
                if series:
                    write_csv(root / ("res_%s_%s.csv" % (target, family)),
                              ["stored", "ratio"], series)
    print("wrote {} count rows and {} residual rows under figures/ and "
          "supplement/figures/".format(len(counts), len(residual)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
