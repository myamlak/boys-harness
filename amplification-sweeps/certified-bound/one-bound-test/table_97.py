"""Write the LaTeX rows of the table of contested comparisons (main test set):
band, measure, order, winner, case, ratio of the loser's measured worst error to
the winner's upper end U, whether the one-bound test proves the winner, and
whether the advance-bound test (sampled method, from result-advance-main.txt)
proves the winner.
usage: python3 -I table_97.py cells_cert.csv [result-advance-main.txt] > comparisons-main.tex"""
import sys, io, contextlib, os, re
here = os.path.dirname(os.path.abspath(__file__))
advance_path = sys.argv[2] if len(sys.argv) > 2 else os.path.join(here, "result-advance-main.txt")
advance = set()
if os.path.exists(advance_path):
    text = open(advance_path, encoding="utf-8").read()
    if "method sampled" not in text or "method coef" not in text:
        raise SystemExit("table_97: advance result lacks the sampled/coef sections")
    sampled = text.split("method sampled", 1)[1].split("method coef", 1)[0]
    match = re.search(r"^\s*proved:\s*(.*)$", sampled, re.M)
    if match:
        advance = set(match.group(1).split())
elif len(sys.argv) > 2:
    raise SystemExit("table_97: no advance result file at " + advance_path)
src = open(os.path.join(here, "one_bound_test.py")).read()
g = {"__name__": "m"}
with contextlib.redirect_stdout(io.StringIO()): exec(src, g)
mx, same_fit, upper, srb = g["mx"], g["same_fit"], g["upper"], g["smallest_radius_band"]
code = {"larger": "L", "equal": "E", "sep": "S", "nosep": "N"}
for b in ("A1", "A2"):
    for met in ("absolute", "relative"):
        for n in range(33):
            es, ep = mx(b, n, met, "ship", "e"), mx(b, n, met, "product", "e")
            if es == ep or same_fit(b, n): continue
            win, lose = ("ship", "product") if es < ep else ("product", "ship")
            tw, tl = mx(b, n, met, win, "t"), mx(b, n, met, lose, "t")
            if tw > tl: c = "L"
            elif tw == tl: c = "E"
            else:
                _, hw = srb(b, n, met, win); ll, _ = srb(b, n, met, lose)
                c = "S" if hw < ll else "N"
            U, L = upper(b, n, met, win), (ep if win == "ship" else es)
            key = "%s/%s/%d" % (b, met, n)
            print("\\(B_%s\\) & %s & %d & %s & %s & %.3g & %s & %s\\\\" % (b[1], met, n, "R" if win == "ship" else "D", c, L / U, "yes" if U < L else "no", "yes" if key in advance else "no"))
