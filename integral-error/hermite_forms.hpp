// Hermite integrals in any precision by two forms, the usual recurrence over the orders of the Boys function
// and the form without amplification, and products of two Cartesian Gaussian functions. Used by the programs
// that carry out every step in single or in double precision.
#pragma once
#include "codes.hpp"

#include <array>
#include <cstring>
#include <map>
#include <random>
#include <vector>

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
// The shells of angular momentum l of benzene, with single precision exponents and coordinates.
inline std::vector<Sh> Shells(int l) {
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
    return sh;
}
