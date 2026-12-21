"""Write the LaTeX rows of the table of contested comparisons (main test set):
band, measure, order, winner, case, ratio of the loser's measured worst error to
the winner's upper end U, and whether the one-bound test proves the winner.
usage: python3 -I table_97.py cells_cert.csv > comparisons-main.tex"""
import sys, io, contextlib, os
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "one_bound_test.py")).read()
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
            print("\\(B_%s\\) & %s & %d & %s & %s & %.3g & %s\\\\" % (b[1], met, n, "R" if win == "ship" else "D", c, L / U, "yes" if U < L else "no"))
