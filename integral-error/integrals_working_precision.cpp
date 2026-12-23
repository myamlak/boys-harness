// Two-electron integrals over four primitive shells of benzene with every step in double or in single
// precision, by the usual Hermite recurrence and by the form without amplification.
//
//   integrals_working_precision l COUNT SEED HIGH
//
// takes COUNT random quartets of angular momentum l with an argument up to HIGH and prints the largest
// error relative to the largest integral of the quartet and the geometric mean of these errors.
#include "hermite_forms.hpp"

template <class T>
void eri(const Sh &A, const Sh &B, const Sh &C, const Sh &D, const Q *Fq, int L, bool harm, int code,
         std::vector<T> &out) {
    Pair<T> P = mk<T>(A, B), K = mk<T>(C, D);
    T p = P.p, q = K.p, al = p * q / (p + q), R[3];
    T x = 0;
    for (int d = 0; d < 3; d++) {
        R[d] = P.P[d] - K.P[d];
        x += R[d] * R[d];
    }
    x *= al;
    T F[33];
    Q G[33];
    if (code < 0) {
        Reference(double(x), G);
        if (sizeof(T) == 16) {
            for (int n = 0; n <= L; n++) {
                F[n] = T(Fq[n]);
            }
        } else {
            for (int n = 0; n <= L; n++) {
                F[n] = T(G[n]);
            }
        }
    } else {
        double y[40];
        if (code == 0) {
            Libcint(L, double(x), y);
        } else {
            Libint2(double(x), y);
        }
        for (int n = 0; n <= L; n++) {
            F[n] = T(y[n]);
        }
    }
    std::vector<T> H;
    if (harm) {
        harmonic<T>(F, L, al, R, H);
    } else {
        usual<T>(F, L, al, R, H);
    }
    auto id = [&](int t, int u, int w) { return (t * (L + 1) + u) * (L + 1) + w; };
    int M = P.L;
    std::vector<std::array<int, 3>> hv;
    for (int t = 0; t <= M; t++) {
        for (int u = 0; t + u <= M; u++) {
            for (int w = 0; t + u + w <= M; w++) {
                hv.push_back({t, u, w});
            }
        }
    }
    int nh = hv.size(), nb = P.E.size(), nk = K.E.size();
    std::vector<T> tmp(nb * nh, T(0));
    out.assign(nb * nk, T(0));
    T pre = T(34.986836655249725693) / (p * q * Sqrt(p + q));
    for (int i = 0; i < nb; i++) {
        for (int a1 = 0; a1 < nh; a1++) {
            T e = P.E[i][a1];
            if (e == 0) {
                continue;
            }
            for (int b1 = 0; b1 < nh; b1++) {
                tmp[i * nh + b1] +=
                    e * H[id(hv[a1][0] + hv[b1][0], hv[a1][1] + hv[b1][1], hv[a1][2] + hv[b1][2])];
            }
        }
    }
    for (int b1 = 0; b1 < nh; b1++) {
        if ((hv[b1][0] + hv[b1][1] + hv[b1][2]) & 1) {
            for (int i = 0; i < nb; i++) {
                tmp[i * nh + b1] = -tmp[i * nh + b1];
            }
        }
    }
    for (int j = 0; j < nk; j++) {
        for (int b1 = 0; b1 < nh; b1++) {
            T e = K.E[j][b1] * pre;
            if (e == 0) {
                continue;
            }
            for (int i = 0; i < nb; i++) {
                out[i * nk + j] += tmp[i * nh + b1] * e;
            }
        }
    }
}
int main(int c, char **v) {
    if (c != 5) {
        puts("integrals_working_precision l COUNT SEED HIGH");
        return 1;
    }
    int l = atoi(v[1]);
    int count = atoi(v[2]);
    int seed = atoi(v[3]);
    double xmax = atof(v[4]);
    setup(4 * l);
    LoadCodes();
    const std::vector<Sh> sh = Shells(l);
    std::mt19937_64 g(seed);
    const int NC = 8;
    const char *nm[NC] = {"double usual rounded", "double harm rounded",  "double usual libint2",
                          "double harm libint2",  "double usual libcint", "double harm libcint",
                          "single usual rounded", "single harm rounded"};
    double re[NC] = {0}, gm[NC] = {0}, chk = 0;
    int n = 0, L = 4 * l;
    while (n < count) {
        Sh A = sh[g() % sh.size()], B = sh[g() % sh.size()], C = sh[g() % sh.size()], D = sh[g() % sh.size()];
        double p = A.a + B.a, q = C.a + D.a;
        double kab = A.a * B.a / p * (pow(A.R[0] - B.R[0], 2) + pow(A.R[1] - B.R[1], 2)),
               kcd = C.a * D.a / q * (pow(C.R[0] - D.R[0], 2) + pow(C.R[1] - D.R[1], 2));
        if (kab + kcd > 20) {
            continue;
        }
        Q pp = Q(A.a) + B.a, qq = Q(C.a) + D.a, x = 0;
        for (int d = 0; d < 3; d++) {
            Q z = (Q(A.a) * A.R[d] + Q(B.a) * B.R[d]) / pp - (Q(C.a) * C.R[d] + Q(D.a) * D.R[d]) / qq;
            x += z * z;
        }
        x *= pp * qq / (pp + qq);
        if (double(x) > xmax) {
            continue;
        }
        Q F[33], F2[33];
        Reference(double(x), F2);
        {
            Q dx = x - Q(double(x));
            for (int i = 0; i < 33; i++) {
                F[i] = F2[i] - (i < 32 ? F2[i + 1] * dx : 0);
            }
        }
        std::vector<Q> e, e2;
        eri<Q>(A, B, C, D, F, L, false, -1, e);
        Q mx = 0;
        for (Q z : e) {
            mx = fmaxq(mx, fabsq(z));
        }
        {
            eri<Q>(A, B, C, D, F, L, true, -1, e2);
            for (size_t i = 0; i < e.size(); i++) {
                chk = fmax(chk, double(fabsq(e[i] - e2[i]) / mx));
            }
        }
        for (int k = 0; k < NC; k++) {
            double m = 0;
            if (k < 6) {
                std::vector<double> o;
                eri<double>(A, B, C, D, nullptr, L, k & 1, k < 2 ? -1 : k < 4 ? 1 : 0, o);
                for (size_t i = 0; i < e.size(); i++) {
                    m = fmax(m, double(fabsq(Q(o[i]) - e[i]) / mx));
                }
            } else {
                std::vector<float> o;
                eri<float>(A, B, C, D, nullptr, L, k & 1, -1, o);
                for (size_t i = 0; i < e.size(); i++) {
                    m = fmax(m, double(fabsq(Q(o[i]) - e[i]) / mx));
                }
            }
            re[k] = fmax(re[k], m);
            gm[k] += log(m + 1e-30);
        }
        n++;
    }
    printf("l=%d quartets %d xmax %g identity %.1e\n", l, n, xmax, chk);
    for (int k = 0; k < NC; k++) {
        printf("  %d %-22s largest %.2e typical %.2e\n", l, nm[k], re[k], exp(gm[k] / n));
    }
}
