// Two-electron integrals over four primitive shells of benzene with every step in double or in single
// precision, by the usual Hermite recurrence and by the form without amplification.
//
//   integrals_working_precision l COUNT SEED HIGH
//
// takes COUNT random quartets of angular momentum l with an argument up to HIGH and prints the largest
// error relative to the largest integral of the quartet and the geometric mean of these errors.
#include "codes.hpp"

#include <array>
#include <cstring>
#include <map>
#include <random>
#include <vector>

template <class T>
struct Fn;
inline Q Exp(Q x) { return expq(x); }
inline double Exp(double x) { return exp(x); }
inline float Exp(float x) { return expf(x); }
inline Q Sqrt(Q x) { return sqrtq(x); }
inline double Sqrt(double x) { return sqrt(x); }
inline float Sqrt(float x) { return sqrtf(x); }
struct Sh {
    int l;
    double a;
    double R[3];
};
template <class T>
struct Pair {
    int L;
    T p;
    T P[3];
    std::vector<std::vector<T>> E;
};
template <class T>
Pair<T> mk(const Sh &A, const Sh &B) {
    Pair<T> r;
    r.L = A.l + B.l;
    T a = A.a, b = B.a, p = a + b;
    r.p = p;
    static thread_local T e[3][8][8][16];
    for (auto &q : e) {
        for (auto &w : q) {
            for (auto &z : w) {
                for (T &y : z) {
                    y = 0;
                }
            }
        }
    }
    T h = T(1) / (2 * p);
    for (int d = 0; d < 3; d++) {
        T RA = A.R[d], RB = B.R[d], AB = RA - RB;
        T PA = -b / p * AB, PB = a / p * AB;
        r.P[d] = (a * RA + b * RB) / p;
        e[d][0][0][0] = Exp(-a * b / p * AB * AB);
        for (int i = 0; i <= A.l; i++) {
            for (int j = 0; j <= B.l; j++) {
                if (i + j == 0) {
                    continue;
                }
                for (int t = 0; t <= i + j; t++) {
                    T z = 0;
                    if (i) {
                        z = PA * e[d][i - 1][j][t] + (t ? e[d][i - 1][j][t - 1] * h : T(0)) +
                            T(t + 1) * e[d][i - 1][j][t + 1];
                    } else {
                        z = PB * e[d][i][j - 1][t] + (t ? e[d][i][j - 1][t - 1] * h : T(0)) +
                            T(t + 1) * e[d][i][j - 1][t + 1];
                    }
                    e[d][i][j][t] = z;
                }
            }
        }
    }
    auto nrm = [](double a, int l, int x, int y, int z) {
        auto df = [](int n) {
            double r = 1;
            for (int i = 2 * n - 1; i > 1; i -= 2) {
                r *= i;
            }
            return r;
        };
        return pow(2 * a / M_PI, .75) * pow(4 * a, l / 2.) / sqrt(df(x) * df(y) * df(z));
    };
    for (int ax = 0; ax <= A.l; ax++) {
        for (int ay = 0; ax + ay <= A.l; ay++) {
            for (int bx = 0; bx <= B.l; bx++) {
                for (int by = 0; bx + by <= B.l; by++) {
                    int az = A.l - ax - ay, bz = B.l - bx - by;
                    std::vector<T> row;
                    T N = T(nrm(A.a, A.l, ax, ay, az) * nrm(B.a, B.l, bx, by, bz));
                    for (int t = 0; t <= r.L; t++) {
                        for (int u = 0; t + u <= r.L; u++) {
                            for (int v = 0; t + u + v <= r.L; v++) {
                                row.push_back(t <= ax + bx && u <= ay + by && v <= az + bz
                                                  ? N * e[0][ax][bx][t] * e[1][ay][by][u] * e[2][az][bz][v]
                                                  : T(0));
                            }
                        }
                    }
                    r.E.push_back(row);
                }
            }
        }
    }
    return r;
}
// usual route: Hermite integrals from orders 0..L by the McMurchie-Davidson recurrence
template <class T>
void usual(const T *F, int L, T al, const T *R, std::vector<T> &o) {
    static thread_local std::vector<std::vector<T>> r;
    int S = (L + 1) * (L + 1) * (L + 1);
    r.assign(L + 1, std::vector<T>(S, T(0)));
    auto id = [&](int t, int u, int v) { return (t * (L + 1) + u) * (L + 1) + v; };
    T s = 1;
    for (int m = 0; m <= L; m++) {
        r[m][0] = s * F[m];
        s *= -2 * al;
    }
    for (int N = 1; N <= L; N++) {
        for (int m = 0; m + N <= L; m++) {
            for (int t = 0; t <= N; t++) {
                for (int u = 0; t + u <= N; u++) {
                    int v = N - t - u;
                    T z;
                    if (t) {
                        z = R[0] * r[m + 1][id(t - 1, u, v)] +
                            (t > 1 ? T(t - 1) * r[m + 1][id(t - 2, u, v)] : T(0));
                    } else if (u) {
                        z = R[1] * r[m + 1][id(t, u - 1, v)] +
                            (u > 1 ? T(u - 1) * r[m + 1][id(t, u - 2, v)] : T(0));
                    } else {
                        z = R[2] * r[m + 1][id(t, u, v - 1)] +
                            (v > 1 ? T(v - 1) * r[m + 1][id(t, u, v - 2)] : T(0));
                    }
                    r[m][id(t, u, v)] = z;
                }
            }
        }
    }
    o = r[0];
}
// harmonic route: x^t y^u z^v = sum_j r^2j sum_m C S_lm, l = N-2j
struct Term {
    int o, j, l, m;
    double c;
};
static std::vector<Term> TM[17]; // index o into tuv of order N
static std::vector<std::array<int, 3>> TU[17];
static void setup(int LM) {
    typedef std::map<std::array<int, 3>, Q> Pol;
    auto mulm = [](const Pol &p, int d, Q c) {
        Pol o;
        for (auto &q : p) {
            auto k = q.first;
            k[d]++;
            o[k] += c * q.second;
        }
        return o;
    };
    auto addp = [](Pol &a, const Pol &b, Q c) {
        for (auto &q : b) {
            a[q.first] += c * q.second;
        }
    };
    auto r2 = [&](const Pol &p) {
        Pol o;
        for (int d = 0; d < 3; d++) {
            addp(o, mulm(mulm(p, d, 1), d, 1), 1);
        }
        return o;
    };
    std::vector<std::vector<Pol>> S(LM + 1);
    S[0].resize(1);
    S[0][0][{0, 0, 0}] = 1;
    auto G = [&](int l, int m) -> Pol & { return S[l][m + l]; };
    for (int l = 0; l < LM; l++) {
        S[l + 1].resize(2 * l + 3);
        Q c = sqrtq(Q(2 * l + 1) / (2 * l + 2)) * (l == 0 ? sqrtq(2.0Q) : 1);
        Pol a = mulm(G(l, l), 0, c);
        if (l) {
            addp(a, mulm(G(l, -l), 1, -c), 1);
        }
        G(l + 1, l + 1) = a;
        Pol b = mulm(G(l, l), 1, c);
        if (l) {
            addp(b, mulm(G(l, -l), 0, c), 1);
        }
        G(l + 1, -l - 1) = b;
        for (int m = -l; m <= l; m++) {
            Q d = 1 / sqrtq(Q((l + m + 1) * (l - m + 1)));
            Pol z = mulm(G(l, m), 2, (2 * l + 1) * d);
            if (l > 0 && abs(m) <= l - 1) {
                addp(z, r2(G(l - 1, m)), -sqrtq(Q((l + m) * (l - m))) * d);
            }
            G(l + 1, m) = z;
        }
    }
    for (int N = 0; N <= LM; N++) {
        auto &tu = TU[N];
        for (int t = 0; t <= N; t++) {
            for (int u = 0; t + u <= N; u++) {
                tu.push_back({t, u, N - t - u});
            }
        }
        int n = tu.size();
        std::map<std::array<int, 3>, int> ix;
        for (int i = 0; i < n; i++) {
            ix[tu[i]] = i;
        }
        std::vector<std::array<int, 3>> cols;
        std::vector<std::vector<Q>> A(n, std::vector<Q>(2 * n, 0));
        int c = 0;
        for (int j = 0; 2 * j <= N; j++) {
            int l = N - 2 * j;
            for (int m = -l; m <= l; m++) {
                Pol p = G(l, m);
                for (int k = 0; k < j; k++) {
                    p = r2(p);
                }
                for (auto &q : p) {
                    A[ix[q.first]][c] = q.second;
                }
                cols.push_back({j, l, m});
                c++;
            }
        }
        for (int i = 0; i < n; i++) {
            A[i][n + i] = 1;
        }
        for (int i = 0; i < n; i++) {
            int pv = i;
            for (int k = i; k < n; k++) {
                if (fabsq(A[k][i]) > fabsq(A[pv][i])) {
                    pv = k;
                }
            }
            std::swap(A[i], A[pv]);
            Q d = 1 / A[i][i];
            for (Q &z : A[i]) {
                z *= d;
            }
            for (int k = 0; k < n; k++) {
                if (k != i && A[k][i] != 0) {
                    Q g = A[k][i];
                    for (int z = i; z < 2 * n; z++) {
                        A[k][z] -= g * A[i][z];
                    }
                }
            }
        }
        for (int i = 0; i < n; i++) {
            for (int o = 0; o < n; o++) {
                double v = double(A[i][n + o]);
                if (fabs(v) > 1e-18) {
                    TM[N].push_back({o, cols[i][0], cols[i][1], cols[i][2], v});
                }
            }
        }
    }
}
template <class T>
void harmonic(const T *F, int L, T al, const T *R0, std::vector<T> &o) {
    T sa = Sqrt(al), R[3] = {sa * R0[0], sa * R0[1], sa * R0[2]};
    T x = R[0] * R[0] + R[1] * R[1] + R[2] * R[2], e = Exp(-x);
    static thread_local T S[17][33];
    S[0][0] = 1;
    static double cc[17], aa[17][33], bb[17][33];
    static bool in = false;
    if (!in) {
        for (int l = 0; l < 16; l++) {
            cc[l] = sqrt((2 * l + 1.) / (2 * l + 2)) * (l ? 1 : sqrt(2.));
            for (int m = -l; m <= l; m++) {
                aa[l][m + l] = (2 * l + 1) / sqrt((l + m + 1.) * (l - m + 1));
                bb[l][m + l] = sqrt(double((l + m) * (l - m))) / sqrt((l + m + 1.) * (l - m + 1));
            }
        }
        in = true;
    }
    for (int l = 0; l < L; l++) {
        T c = T(cc[l]);
        T p = S[l][2 * l], q = l ? S[l][0] : T(0);
        S[l + 1][2 * l + 2] = c * (R[0] * p - R[1] * q);
        S[l + 1][0] = c * (R[1] * p + R[0] * q);
        for (int m = -l; m <= l; m++) {
            T z = T(aa[l][m + l]) * R[2] * S[l][m + l];
            if (abs(m) <= l - 1) {
                z -= T(bb[l][m + l]) * x * S[l - 1][m + l - 1];
            }
            S[l + 1][m + l + 1] = z;
        }
    }
    o.assign((L + 1) * (L + 1) * (L + 1), T(0));
    T an = 1;
    for (int N = 0; N <= L; N++) {
        T g[9];
        T pw = 1;
        for (int i = 0; i < N; i++) {
            pw *= T(-2);
        }
        g[0] = pw * F[N];
        T f = -2;
        for (int j = 1; 2 * j <= N; j++) {
            int l = N - 2 * j;
            if (j > 1) {
                f *= T(-4 * (j - 1));
            }
            T p = 1;
            for (int i = 0; i < l; i++) {
                p *= T(-2);
            }
            T a = T(l) + T(0.5), L0 = 1, L1 = 1 + a - x, Lg = 1;
            if (j - 1 > 0) {
                for (int n = 1; n < j - 1; n++) {
                    T L2 = ((T(2 * n + 1) + a - x) * L1 - (T(n) + a) * L0) / T(n + 1);
                    L0 = L1;
                    L1 = L2;
                }
                Lg = L1;
            }
            g[j] = f * p * e * Lg;
        }
        for (auto &t : TM[N]) {
            auto &q = TU[N][t.o];
            o[(q[0] * (L + 1) + q[1]) * (L + 1) + q[2]] += an * T(t.c) * g[t.j] * S[t.l][t.m + t.l];
        }
        an *= sa;
    }
}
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
    FILE *f;
    std::vector<Sh> sh;
    f = fopen("exponents.txt", "r");
    char b[9];
    int Z, ll;
    double a;
    std::vector<std::pair<int, double>> ex;
    while (fscanf(f, "%8s %d %d %lf", b, &Z, &ll, &a) == 4) {
        if (ll == l) {
            ex.push_back({Z, a});
        }
    }
    for (auto &q : ex) {
        for (int i = 0; i < 6; i++) {
            double rr = (q.first == 6 ? 1.391 : 2.471) / 0.529177210903;
            Sh s;
            s.l = l;
            s.a = q.second;
            s.R[0] = rr * cos(i * M_PI / 3);
            s.R[1] = rr * sin(i * M_PI / 3);
            s.R[2] = 0;
            for (double &z : s.R) {
                z = (float)z;
            }
            s.a = (float)s.a;
            sh.push_back(s);
        }
    }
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
