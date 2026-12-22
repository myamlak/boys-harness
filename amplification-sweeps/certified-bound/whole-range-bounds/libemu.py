import math
import libtab
T = libtab.load()
DELTA = 1.0 / 7
OOD = 1 / DELTA
def eval_lib(x, m, fused=None):
    xo = x * OOD
    iv = int(xo)
    xd = xo - float(iv) - 0.5
    x2 = xd * xd; x3 = x2 * xd; x4 = x2 * x2; x5 = x2 * x3; x6 = x3 * x3; x7 = x3 * x4
    X0 = (1.0, xd, x2, x3); X1 = (x4, x5, x6, x7)
    d = T[iv][m]
    lanes = []
    for k in range(4):
        if fused == "a":      # fma(d0, x0, d1*x1)
            lanes.append(math.fma(d[k], X0[k], d[k + 4] * X1[k]))
        elif fused == "b":    # fma(d1, x1, d0*x0)
            lanes.append(math.fma(d[k + 4], X1[k], d[k] * X0[k]))
        else:
            lanes.append(d[k] * X0[k] + d[k + 4] * X1[k])
    return (lanes[0] + lanes[1]) + (lanes[2] + lanes[3])
