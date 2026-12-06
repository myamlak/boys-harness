"""Liveness of the exp and form axes in the measured cube (referee M1/M2 check).

For each key holding the other options and (n, x) fixed, count whether changing
the exp level (or the form level) changes the delivered double. Split by pack
and by region, fp64 only.
"""
import csv
import lzma
import sys
from collections import defaultdict

KX0 = 11.899848152108484
KFLAT = 31.0


def region(x):
    if x < KX0:
        return "A"
    if x < KFLAT:
        return "B"
    return "far"


def main():
    cells = sys.argv[1]
    groups_exp = defaultdict(dict)
    groups_form = defaultdict(dict)
    with lzma.open(cells, "rt") as fh:
        for row in csv.DictReader(fh):
            if row["precision"] != "fp32":
                continue
            n = int(row["n"])
            x = float(row["x"])
            base = (row["route"], row["scheme"], row["partition"], row["pack"], row["form"], n, x)
            groups_exp[base][row["exp"]] = float(row["value"])
            base2 = (row["route"], row["scheme"], row["partition"], row["pack"], row["exp"], n, x)
            groups_form[base2][row["form"]] = float(row["value"])

    def report(name, groups, axis):
        counts = defaultdict(lambda: [0, 0])
        for key, vals in groups.items():
            pack = key[3]
            reg = region(key[6])
            if len(vals) < 2:
                continue
            live = len(set(vals.values())) > 1
            counts[(pack, reg)][0] += 1
            counts[(pack, reg)][1] += 1 if live else 0
        print(name)
        for (pack, reg) in sorted(counts):
            total, live = counts[(pack, reg)]
            print("  pack=%-10s region=%-3s live %5d / %5d = %.1f%%"
                  % (pack, reg, live, total, 100.0 * live / total))

    report("exp axis liveness (fp32)", groups_exp, "exp")
    report("form axis liveness (fp32)", groups_form, "form")

    # uniform partition: is exp live?
    counts = defaultdict(lambda: [0, 0])
    for key, vals in groups_exp.items():
        if key[2] != "uniform" or len(vals) < 2:
            continue
        reg = region(key[6])
        counts[reg][0] += 1
        counts[reg][1] += 1 if len(set(vals.values())) > 1 else 0
    print("exp axis under partition=uniform")
    for reg in sorted(counts):
        total, live = counts[reg]
        print("  region=%-3s live %5d / %5d = %.1f%%" % (reg, live, total, 100.0 * live / total))


if __name__ == "__main__":
    main()
