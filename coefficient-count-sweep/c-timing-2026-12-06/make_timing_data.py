#!/usr/bin/env python3
"""Assemble Paper C's evaluation-time check: the five counted fits with deposited arrays.

Writes cases.json (readable data for the record) and cases.inc (the C++ input).
The four re-fit cells' arrays are the refit record's P_binary64/Q_binary64,
whose lengths are the counted fit (the reported count is #P + #Q - 1). The
certified cell's arrays are the certificate's stored_candidate_binary64. The
Chebyshev arrays are regenerated from the generator at the recorded count, and
every fit is re-checked against its requirement on the case's 2,001-node grid
before it is timed.

Run from a tree with mpmath and numpy:
    python make_timing_data.py --boys-root <v5.3.2 tree> --harness <coefficient-count-sweep>
"""

import argparse
import hashlib
import json
import sys
from pathlib import Path

CS_DEFAULT = Path(r"C:/Users/myaml/dev/papers-harness-repo/coefficient-count-sweep")
OUT = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boys-root", required=True)
    ap.add_argument("--harness", default=str(CS_DEFAULT))
    args = ap.parse_args()
    cs_dir = Path(args.harness)
    boys = Path(args.boys_root)
    sys.path.insert(0, str(cs_dir))
    import count_sweep as cs

    g = cs.load_generator(boys)

    cases = []

    refit = json.loads((cs_dir / "records/refit-2026-12-05/m2-refit-result.json").read_text(encoding="utf-8"))
    for c in refit["cases"]:
        a = g.mpf(c["x0"])
        w = g.mpf(c["width"])
        p = [float(v) for v in c["refit"]["P_binary64"]]
        q_entries = [float(v) for v in c["refit"]["Q_binary64"]]
        assert q_entries[0] == 1.0, q_entries[0]
        q = q_entries[1:]
        cases.append({
            "name": c["key"].replace("case", "refit"),
            "cell": c["label"],
            "a": a,
            "b": a + w,
            "kind": "rel",
            "target": float(c["requirement"]),
            "p": p,
            "q": q,
            "rat_count": len(p) + len(q),
            "cheb_count": int(c["chebyshev_count"]),
            "source": "records/refit-2026-12-05/m2-refit-result.json",
        })

    cert = json.loads((cs_dir / "results-optimality/certificate_rational_paper_cell.json").read_text(encoding="utf-8"))
    cell = json.loads((cs_dir / "records/core/paper_cell.json").read_text(encoding="utf-8"))
    stored = cert["stored_candidate_binary64"]
    q_entries = [float(v) for v in stored["Q"]]
    assert q_entries[0] == 1.0, q_entries[0]
    cases.append({
        "name": "certified",
        "cell": "published width, absolute 5e-14 (the certified case)",
        "a": g.mpf(cell["a"]),
        "b": g.mpf(cell["b"]),
        "kind": "abs",
        "target": 5e-14,
        "p": [float(v) for v in stored["P"]],
        "q": q_entries[1:],
        "rat_count": len(stored["P"]) + len(q_entries) - 1,
        "cheb_count": int(cell["cheb"]["stored"]),
        "source": "results-optimality/certificate_rational_paper_cell.json + records/core/paper_cell.json",
    })

    summary = []
    for case in cases:
        a, b = case["a"], case["b"]
        ts, xs = cs.make_nodes(g, a, b, 2000)
        ref = cs.reference(g, xs)
        tvals = [float(t) for t in ts]

        deg = case["cheb_count"] - 1
        cheb = [float(v) for v in g.cheb_coeffs(0, a, b, deg)]
        assert len(cheb) == case["cheb_count"], (len(cheb), case["cheb_count"])
        cheb_vals = [g.clenshaw_split_double(cheb, t) for t in tvals]
        cheb_err = cs.errors_from_values(g, cheb_vals, xs, ref)

        rat_vals = [g.rat_eval_double(case["p"], case["q"], t, True) for t in tvals]
        rat_err = cs.errors_from_values(g, rat_vals, xs, ref)

        def meets(err):
            rel, absolute = err[0], err[1]
            if case["kind"] == "rel":
                return rel <= g.mpf(case["target"])
            return absolute <= g.mpf(case["target"])

        case["cheb"] = cheb
        case["t"] = tvals
        case["ref"] = [float(v) for v in ref]
        case["x"] = [float(v) for v in xs]
        summary.append({
            "name": case["name"], "cell": case["cell"],
            "cheb_count": case["cheb_count"], "rat_count": case["rat_count"],
            "P_len": len(case["p"]), "Q_len": len(case["q"]),
            "cheb_rel": g.mp.nstr(cheb_err[0], 6), "cheb_abs": g.mp.nstr(cheb_err[1], 6),
            "rat_rel": g.mp.nstr(rat_err[0], 6), "rat_abs": g.mp.nstr(rat_err[1], 6),
            "cheb_meets": bool(meets(cheb_err)), "rat_meets": bool(meets(rat_err)),
            "target_kind": case["kind"], "target": case["target"],
        })
        if not meets(cheb_err) or not meets(rat_err):
            raise SystemExit("a fit does not meet its requirement: " + json.dumps(summary[-1]))

    data = {
        "source_generator": "tools/gen_boys_coefficients.py at the boys v5.3.2 tree",
        "harness": str(cs_dir),
        "cases": summary,
        "arrays": [
            {"name": c["name"], "a": float(c["a"]), "b": float(c["b"]),
             "t": c["t"], "ref": c["ref"], "cheb": c["cheb"], "p": c["p"], "q": c["q"]}
            for c in cases
        ],
    }
    (OUT / "cases.json").write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8", newline="\n")

    def cpp_array(values):
        return ", ".join(float(v).hex() for v in values)

    lines = ["// Generated by make_timing_data.py from the deposited records.",
             "#pragma once",
             "#include <vector>",
             "#include <string>",
             "struct CaseData {",
             "    std::string name;",
             "    std::string cell;",
             "    double a;",
             "    double b;",
             "    bool absolute;",
             "    double target;",
             "    std::vector<double> t;",
             "    std::vector<double> ref;",
             "    std::vector<double> cheb;",
             "    std::vector<double> p;",
             "    std::vector<double> q;",
             "};",
             "inline std::vector<CaseData> Cases() {",
             "    std::vector<CaseData> cases;"]
    for c in cases:
        lines += [
            "    cases.push_back(CaseData{",
            '        "' + c["name"] + '",',
            '        "' + c["cell"] + '",',
            "        " + float(c["a"]).hex() + ", " + float(c["b"]).hex() + ",",
            '        ' + ("true" if c["kind"] == "abs" else "false") + ", " + float(c["target"]).hex() + ",",
            "        {" + cpp_array(c["t"]) + "},",
            "        {" + cpp_array(c["ref"]) + "},",
            "        {" + cpp_array(c["cheb"]) + "},",
            "        {" + cpp_array(c["p"]) + "},",
            "        {" + cpp_array(c["q"]) + "},",
            "    });",
        ]
    lines += ["    return cases;", "}", ""]
    (OUT / "cases.inc").write_text("\n".join(lines), encoding="utf-8", newline="\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
