// Changes of contracted integrals over real solid harmonics when the Boys function is computed without
// the exponential above a given argument. Used through energy.py.
//
// Without the exponential the error of order n is e_n = G_n - F_n. These errors follow from
//   e_0 = sqrt(pi/x)/2 erfc(sqrt x),   2x e_n = (2n-1) e_(n-1) + exp(-x),
// where all terms are positive. The integrals are linear in the Boys function, so the change of an integral
// is the same sum with e_n in place of F_n. It is computed directly and not as a difference.
// With a negative limit the exact F_n are used everywhere, which gives the integrals themselves.
#include <array>
#include <cmath>
#include <cstring>
#include <map>
#include <vector>

namespace {

typedef std::map<std::array<int, 3>, double> Polynomial;
typedef std::vector<std::pair<std::array<int, 3>, double>> Terms;

Polynomial Times(const Polynomial &p, int axis, double factor) {
    Polynomial r;
    for (const auto &[power, c] : p) {
        auto q = power;
        ++q[axis];
        r[q] += factor * c;
    }
    return r;
}

void Add(Polynomial &a, const Polynomial &b) {
    for (const auto &[power, c] : b) {
        a[power] += c;
    }
}

// Real solid harmonics of degree l, m = -l..l, normalised on the unit sphere (p functions as x, y, z).
std::vector<Terms> Harmonics(int l) {
    std::vector<std::vector<Polynomial>> S(l + 1);
    S[0] = {{{{0, 0, 0}, 1}}};
    for (int k = 0; k < l; ++k) {
        S[k + 1].resize(2 * k + 3);
        const double c = std::sqrt(double(2 * k + 1) / (2 * k + 2)) * (k == 0 ? std::sqrt(2.0) : 1);
        Polynomial &plus = S[k + 1][2 * k + 2];
        Polynomial &minus = S[k + 1][0];
        plus = Times(S[k][2 * k], 0, c);
        minus = Times(S[k][2 * k], 1, c);
        if (k > 0) {
            Add(plus, Times(S[k][0], 1, -c));
            Add(minus, Times(S[k][0], 0, c));
        }
        for (int m = -k; m <= k; ++m) {
            const double d = std::sqrt(double((k + m + 1) * (k - m + 1)));
            Polynomial &p = S[k + 1][m + k + 1];
            Add(p, Times(S[k][m + k], 2, (2 * k + 1) / d));
            if (std::abs(m) <= k - 1) {
                const double b = -std::sqrt(double((k + m) * (k - m))) / d;
                for (int axis = 0; axis < 3; ++axis) {
                    Add(p, Times(Times(S[k - 1][m + k - 1], axis, b), axis, 1));
                }
            }
        }
    }
    std::vector<Terms> r;
    const double norm = std::sqrt((2 * l + 1) / (4 * M_PI));
    for (int i = 0; i <= 2 * l; ++i) {
        const Polynomial &p = S[l][l == 1 ? (i + 2) % 3 : i];
        Terms t;
        for (const auto &[power, c] : p) {
            if (std::abs(c) > 1e-14) {
                t.push_back({power, norm * c});
            }
        }
        r.push_back(t);
    }
    return r;
}

const std::vector<Terms> &GetHarmonics(int l) {
    static const std::vector<std::vector<Terms>> all = [] {
        std::vector<std::vector<Terms>> a;
        for (int k = 0; k <= 7; ++k) {
            a.push_back(Harmonics(k));
        }
        return a;
    }();
    return all[l];
}

int Count(int L) { return (L + 1) * (L + 2) * (L + 3) / 6; }

struct Shell {
    int l, first, primitives;
    const double *exponents, *coefficients, *centre;
};

struct PrimitivePair {
    double p, P[3], size;
    std::vector<double> E; // products of functions x Hermite functions
};

struct Pair {
    int a, b, L, products;
    std::vector<PrimitivePair> primitives;
};

Pair MakePair(const std::vector<Shell> &shells, int a, int b) {
    const Shell &A = shells[a], &B = shells[b];
    const auto &first = GetHarmonics(A.l), &second = GetHarmonics(B.l);
    Pair r{a, b, A.l + B.l, (2 * A.l + 1) * (2 * B.l + 1), {}};
    for (int i = 0; i < A.primitives; ++i) {
        for (int j = 0; j < B.primitives; ++j) {
            const double x = A.exponents[i], y = B.exponents[j], p = x + y;
            PrimitivePair q;
            q.p = p;
            double e[3][8][8][16];
            std::memset(e, 0, sizeof e);
            double exponent = 0;
            for (int d = 0; d < 3; ++d) {
                const double AB = A.centre[d] - B.centre[d];
                q.P[d] = (x * A.centre[d] + y * B.centre[d]) / p;
                exponent += x * y / p * AB * AB;
                const double PA = q.P[d] - A.centre[d], PB = q.P[d] - B.centre[d];
                e[d][0][0][0] = std::exp(-x * y / p * AB * AB);
                for (int k = 0; k <= A.l; ++k) {
                    for (int m = 0; m <= B.l; ++m) {
                        if (k + m == 0) {
                            continue;
                        }
                        const double *lower = k ? e[d][k - 1][m] : e[d][k][m - 1];
                        const double shift = k ? PA : PB;
                        for (int t = 0; t <= k + m; ++t) {
                            e[d][k][m][t] =
                                shift * lower[t] + (t ? lower[t - 1] / (2 * p) : 0) + (t + 1) * lower[t + 1];
                        }
                    }
                }
            }
            if (exponent > 30) {
                continue;
            }
            const double c = A.coefficients[i] * B.coefficients[j];
            q.size = 0;
            for (const Terms &f : first) {
                for (const Terms &g : second) {
                    for (int t = 0; t <= r.L; ++t) {
                        for (int u = 0; t + u <= r.L; ++u) {
                            for (int v = 0; t + u + v <= r.L; ++v) {
                                double sum = 0;
                                for (const auto &[m, cm] : f) {
                                    for (const auto &[n, cn] : g) {
                                        if (t <= m[0] + n[0] && u <= m[1] + n[1] && v <= m[2] + n[2]) {
                                            sum += cm * cn * e[0][m[0]][n[0]][t] * e[1][m[1]][n[1]][u] *
                                                   e[2][m[2]][n[2]][v];
                                        }
                                    }
                                }
                                q.E.push_back(c * sum);
                                q.size =
                                    std::fmax(q.size, std::abs(c * sum) * std::pow(p, 0.5 * (t + u + v)));
                            }
                        }
                    }
                }
            }
            r.primitives.push_back(q);
        }
    }
    return r;
}

// Values used in place of F_0..F_L. Returns false if they are all zero.
bool Values(int L, double x, double limit, double *f) {
    if (limit < 0) {
        if (x < L + 20) // series for the highest order, then downwards
        {
            double term = 1 / (2 * L + 1.0), sum = term;
            for (int k = 1; term > 1e-17 * sum; ++k) {
                sum += term *= 2 * x / (2 * L + 2 * k + 1);
            }
            const double e = std::exp(-x);
            f[L] = e * sum;
            for (int n = L; n > 0; --n) {
                f[n - 1] = (2 * x * f[n] + e) / (2 * n - 1);
            }
            return true;
        }
        const double e = std::exp(-x);
        f[0] = 0.5 * std::sqrt(M_PI / x) * std::erf(std::sqrt(x));
        for (int n = 1; n <= L; ++n) {
            f[n] = ((2 * n - 1) * f[n - 1] - e) / (2 * x);
        }
        return true;
    }
    if (x <= limit || x > 80) {
        return false;
    }
    const double e = std::exp(-x);
    f[0] = 0.5 * std::sqrt(M_PI / x) * std::erfc(std::sqrt(x));
    for (int n = 1; n <= L; ++n) {
        f[n] = ((2 * n - 1) * f[n - 1] + e) / (2 * x);
    }
    return true;
}

// Hermite integrals R[t][u][v], total order up to L, of the values f.
struct Hermite {
    int L = 0;
    std::vector<double> r;
    int Index(int t, int u, int v) const { return (t * (L + 1) + u) * (L + 1) + v; }
    void Build(int highest, double alpha, const double *R, const double *f) {
        L = highest;
        const int size = (L + 1) * (L + 1) * (L + 1);
        r.resize(size);
        double s[34];
        double power = 1;
        for (int m = 0; m <= L; ++m, power *= -2 * alpha) {
            s[m] = power * f[m];
        }
        // level[N] of auxiliary order m overwrites that of m + 1, from the highest m down
        static thread_local std::vector<double> next;
        next.assign(size, 0);
        for (int m = L; m >= 0; --m) {
            r.swap(next);
            r[0] = s[m];
            for (int t = 0; t <= L - m; ++t) {
                for (int u = 0; t + u <= L - m; ++u) {
                    for (int v = 0; t + u + v <= L - m; ++v) {
                        if (t + u + v == 0) {
                            continue;
                        }
                        double z;
                        if (t) {
                            z = R[0] * next[Index(t - 1, u, v)] +
                                (t > 1 ? (t - 1) * next[Index(t - 2, u, v)] : 0);
                        } else if (u) {
                            z = R[1] * next[Index(t, u - 1, v)] +
                                (u > 1 ? (u - 1) * next[Index(t, u - 2, v)] : 0);
                        } else {
                            z = R[2] * next[Index(t, u, v - 1)] +
                                (v > 1 ? (v - 1) * next[Index(t, u, v - 2)] : 0);
                        }
                        r[Index(t, u, v)] = z;
                    }
                }
            }
        }
    }
};

// Integrals (A|B) or their changes. Returns false if all are zero.
bool Block(const Pair &A, const Pair &B, double limit, std::vector<double> &value) {
    const int L = A.L + B.L, nA = Count(A.L), nB = Count(B.L);
    static thread_local std::vector<double> half, block;
    static thread_local Hermite R;
    value.assign(A.products * B.products, 0);
    bool any = false;
    for (const PrimitivePair &a : A.primitives) {
        half.assign(nA * B.products, 0);
        bool some = false;
        for (const PrimitivePair &b : B.primitives) {
            const double alpha = a.p * b.p / (a.p + b.p);
            const double d[3] = {a.P[0] - b.P[0], a.P[1] - b.P[1], a.P[2] - b.P[2]};
            const double x = alpha * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
            double f[33];
            if (!Values(L, x, limit, f)) {
                continue;
            }
            const double front = 2 * std::pow(M_PI, 2.5) / (a.p * b.p * std::sqrt(a.p + b.p));
            if (limit >= 0 && front * a.size * b.size * std::pow(4 * x, 0.5 * L) * f[0] < 1e-19) {
                continue;
            }
            some = true;
            R.Build(L, alpha, d, f);
            block.resize(nB);
            int row = 0;
            for (int t = 0; t <= A.L; ++t) {
                for (int u = 0; t + u <= A.L; ++u) {
                    for (int v = 0; t + u + v <= A.L; ++v, ++row) {
                        int k = 0;
                        for (int t2 = 0; t2 <= B.L; ++t2) {
                            for (int u2 = 0; t2 + u2 <= B.L; ++u2) {
                                const double *line = &R.r[R.Index(t + t2, u + u2, v)];
                                double sign = (t2 + u2) % 2 ? -front : front;
                                for (int v2 = 0; t2 + u2 + v2 <= B.L; ++v2, sign = -sign) {
                                    block[k++] = sign * line[v2];
                                }
                            }
                        }
                        for (int c = 0; c < B.products; ++c) {
                            const double *E = &b.E[c * nB];
                            double sum = 0;
                            for (int m = 0; m < nB; ++m) {
                                sum += E[m] * block[m];
                            }
                            half[row * B.products + c] += sum;
                        }
                    }
                }
            }
        }
        if (!some) {
            continue;
        }
        any = true;
        for (int r = 0; r < A.products; ++r) {
            for (int m = 0; m < nA; ++m) {
                const double e = a.E[r * nA + m];
                if (e != 0) {
                    for (int c = 0; c < B.products; ++c) {
                        value[r * B.products + c] += e * half[m * B.products + c];
                    }
                }
            }
        }
    }
    return any;
}

std::vector<Shell> Shells(int count, const int *table, const double *data, const double *centres,
                          int &functions) {
    std::vector<Shell> s;
    functions = 0;
    for (int i = 0; i < count; ++i) // l, number of primitives, start of exponents, start of coefficients
    {
        const int *t = table + 4 * i;
        s.push_back({t[0], functions, t[1], data + t[2], data + t[3], centres + 3 * i});
        functions += 2 * t[0] + 1;
    }
    return s;
}

} // namespace

extern "C" {

// Two-electron integrals or their changes. If out is given, it receives the 8-fold packed list. If density is
// given, energy receives the Hartree-Fock energy of these integrals for a closed shell density.
// largest receives the largest size of an integral.
void TwoElectron(int count, const int *table, const double *data, const double *centres, double limit,
                 double *out, const double *density, double *energy, double *largest) {
    int N;
    const std::vector<Shell> shells = Shells(count, table, data, centres, N);
    GetHarmonics(0);
    std::vector<Pair> pairs;
    for (int a = 0; a < count; ++a) {
        for (int b = 0; b <= a; ++b) {
            Pair p = MakePair(shells, a, b);
            if (!p.primitives.empty()) {
                pairs.push_back(std::move(p));
            }
        }
    }
    double total = 0, top = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : total) reduction(max : top)
    for (int i = int(pairs.size()) - 1; i >= 0; --i) {
        for (int j = 0; j <= i; ++j) {
            const Pair &A = pairs[i], &B = pairs[j];
            static thread_local std::vector<double> value;
            if (!Block(A, B, limit, value)) {
                continue;
            }
            const Shell &a = shells[A.a], &b = shells[A.b], &c = shells[B.a], &d = shells[B.b];
            const double weight = (A.a == A.b ? 1 : 2) * (B.a == B.b ? 1 : 2) * (i == j ? 1 : 2);
            int n = 0;
            for (int p = a.first; p <= a.first + 2 * a.l; ++p) {
                for (int q = b.first; q <= b.first + 2 * b.l; ++q) {
                    for (int r = c.first; r <= c.first + 2 * c.l; ++r) {
                        for (int s = d.first; s <= d.first + 2 * d.l; ++s, ++n) {
                            const double z = value[n];
                            top = std::fmax(top, std::abs(z));
                            if (density) {
                                const auto D = [&](int m, int k) { return density[size_t(m) * N + k]; };
                                total += weight * z *
                                         (0.5 * D(p, q) * D(r, s) -
                                          0.125 * (D(p, r) * D(q, s) + D(p, s) * D(q, r)));
                            }
                            if (out && p >= q && r >= s) {
                                const size_t pq = size_t(p) * (p + 1) / 2 + q,
                                             rs = size_t(r) * (r + 1) / 2 + s;
                                out[pq >= rs ? pq * (pq + 1) / 2 + rs : rs * (rs + 1) / 2 + pq] = z;
                            }
                        }
                    }
                }
            }
        }
    }
    if (energy) {
        *energy = total;
    }
    *largest = top;
}

// Two-centre integrals (P|Q) and three-centre integrals (P|mn) with the fitting functions P, Q, or their
// changes. two: M x M, three: M x N(N+1)/2 with m >= n. Either may be null.
void Fitting(int count, const int *table, const double *data, const double *centres, int fitCount,
             const int *fitTable, const double *fitData, const double *fitCentres, double limit, double *two,
             double *three) {
    int N, M;
    const std::vector<Shell> shells = Shells(count, table, data, centres, N);
    std::vector<Shell> fit = Shells(fitCount, fitTable, fitData, fitCentres, M);
    // the constant function 1 as a second factor
    const double zero = 0, one = std::sqrt(4 * M_PI), origin[3] = {0, 0, 0};
    fit.push_back({0, 0, 1, &zero, &one, origin});
    GetHarmonics(0);
    std::vector<Pair> single, pairs;
    for (int p = 0; p < fitCount; ++p) {
        fit.back().centre = fit[p].centre;
        single.push_back(MakePair(fit, p, fitCount));
    }
    for (int a = 0; a < count; ++a) {
        for (int b = 0; b <= a; ++b) {
            pairs.push_back(MakePair(shells, a, b));
        }
    }
    const size_t packed = size_t(N) * (N + 1) / 2;
#pragma omp parallel for schedule(dynamic, 1)
    for (int p = fitCount - 1; p >= 0; --p) {
        std::vector<double> value;
        const int first = fit[p].first;
        for (int q = 0; two && q <= p; ++q) {
            if (Block(single[p], single[q], limit, value)) {
                for (int i = 0; i < single[p].products; ++i) {
                    for (int j = 0; j < single[q].products; ++j) {
                        two[size_t(first + i) * M + fit[q].first + j] =
                            two[size_t(fit[q].first + j) * M + first + i] = value[i * single[q].products + j];
                    }
                }
            }
        }
        if (!three) {
            continue;
        }
        for (const Pair &P : pairs) {
            if (P.primitives.empty() || !Block(single[p], P, limit, value)) {
                continue;
            }
            const Shell &a = shells[P.a], &b = shells[P.b];
            int n = 0;
            for (int i = 0; i < single[p].products; ++i) {
                for (int m = a.first; m <= a.first + 2 * a.l; ++m) {
                    for (int k = b.first; k <= b.first + 2 * b.l; ++k, ++n) {
                        if (m >= k) {
                            three[(first + i) * packed + size_t(m) * (m + 1) / 2 + k] = value[n];
                        }
                    }
                }
            }
        }
    }
}

// Potential of a unit charge at the given point (derivatives = 0), or its second derivatives without their
// trace, in the order zz, yz, yy, xz, xy, xx (derivatives = 2). out: components x N x N.
void OneElectron(int count, const int *table, const double *data, const double *centres, double limit,
                 int derivatives, const double *point, double *out) {
    int N;
    const std::vector<Shell> shells = Shells(count, table, data, centres, N);
    const int components = derivatives == 2 ? 6 : 1;
    std::memset(out, 0, sizeof(double) * components * N * N);
    Hermite R;
    for (int a = 0; a < count; ++a) {
        for (int b = 0; b <= a; ++b) {
            const Pair P = MakePair(shells, a, b);
            const int L = P.L + derivatives, n = Count(P.L);
            for (const PrimitivePair &q : P.primitives) {
                const double d[3] = {q.P[0] - point[0], q.P[1] - point[1], q.P[2] - point[2]};
                const double x = q.p * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
                double f[33];
                if (!Values(L, x, limit, f)) {
                    continue;
                }
                R.Build(L, q.p, d, f);
                for (int k = 0; k < P.products; ++k) {
                    double z[6] = {0};
                    int component = 0;
                    for (int t0 = 0; t0 <= derivatives; ++t0) {
                        for (int u0 = 0; t0 + u0 <= derivatives; ++u0, ++component) {
                            const int w0 = derivatives - t0 - u0;
                            const double *E = &q.E[k * n];
                            for (int t = 0; t <= P.L; ++t) {
                                for (int u = 0; t + u <= P.L; ++u) {
                                    for (int w = 0; t + u + w <= P.L; ++w) {
                                        z[component] += *E++ * R.r[R.Index(t + t0, u + u0, w + w0)];
                                    }
                                }
                            }
                        }
                    }
                    if (derivatives == 2) {
                        const double third = (z[0] + z[2] + z[5]) / 3;
                        z[0] -= third;
                        z[2] -= third;
                        z[5] -= third;
                    }
                    const int i = shells[a].first + k / (2 * shells[b].l + 1),
                              j = shells[b].first + k % (2 * shells[b].l + 1);
                    for (int c = 0; c < components; ++c) {
                        const double add = 2 * M_PI / q.p * z[c];
                        out[(size_t(c) * N + i) * N + j] += add;
                        if (a != b) {
                            out[(size_t(c) * N + j) * N + i] += add;
                        }
                    }
                }
            }
        }
    }
}
}
