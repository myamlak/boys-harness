// Nuclear attraction integrals and electric field gradient integrals over two shells of benzene, with
// inexact Boys function values.
//
//   nuclear l DERIVATIVES COUNT SEED LOW HIGH
//
// takes COUNT random triples of two shells of angular momentum l and one nucleus whose argument lies in
// (LOW, HIGH). DERIVATIVES = 0 gives the attraction by a unit charge at the nucleus, and 2 its second
// derivatives with respect to the position of the nucleus without their trace (electric field gradient). 4
// gives the second derivatives of the electric field gradient with respect to this position. The output has
// the form of the output of integrals.cpp. With PRINT_INTEGRALS set, the exact integrals are printed too.
#include "codes.hpp"

#include <array>
#include <cstring>
#include <map>
#include <random>
#include <vector>

// Boys function values and their errors are formed in quadruple precision. The integrals are linear in
// them and are summed in extended precision (64 bits).
typedef long double Real;
typedef std::vector<Real> V;

struct Sh {
    int Z, l;
    double a;
    double R[3];
};

struct Pair {
    int L;
    double p;
    Real P[3];
    std::vector<V> E;
}; // rows: products of two functions, columns: hermite tuv

// Real solid harmonics of degree l as polynomials in x, y, z: gTerms[m] lists the powers and coefficients.
typedef std::map<std::array<int, 3>, Real> Polynomial;
typedef std::vector<std::pair<std::array<int, 3>, Real>> Terms;
static std::vector<Terms> gTerms;

static Polynomial Times(const Polynomial &p, int axis, Real factor) {
    Polynomial r;
    for (const auto &[power, c] : p) {
        auto q = power;
        ++q[axis];
        r[q] += factor * c;
    }
    return r;
}

static void Add(Polynomial &a, const Polynomial &b) {
    for (const auto &[power, c] : b) {
        a[power] += c;
    }
}

static void MakeHarmonics(int l) {
    // recurrences in l, from S_00 = 1 with the normalisation of Racah
    std::vector<std::vector<Polynomial>> S(l + 1);
    S[0] = {{{{0, 0, 0}, 1}}};
    for (int k = 0; k < l; ++k) {
        S[k + 1].resize(2 * k + 3);
        const Real c = sqrtl(Real(2 * k + 1) / (2 * k + 2)) * (k == 0 ? sqrtl(2.0L) : 1);
        Polynomial &plus = S[k + 1][2 * k + 2];
        Polynomial &minus = S[k + 1][0];
        plus = Times(S[k][2 * k], 0, c);
        minus = Times(S[k][2 * k], 1, c);
        if (k > 0) {
            Add(plus, Times(S[k][0], 1, -c));
            Add(minus, Times(S[k][0], 0, c));
        }
        for (int m = -k; m <= k; ++m) {
            const Real d = 1 / sqrtl(Real((k + m + 1) * (k - m + 1)));
            S[k + 1][m + k + 1] = Times(S[k][m + k], 2, (2 * k + 1) * d);
            if (std::abs(m) < k) {
                for (int axis = 0; axis < 3; ++axis) {
                    Add(S[k + 1][m + k + 1], Times(Times(S[k - 1][m + k - 1], axis, 1), axis,
                                                   -sqrtl(Real((k + m) * (k - m))) * d));
                }
            }
        }
    }
    for (const Polynomial &p : S[l]) {
        gTerms.emplace_back();
        for (const auto &[power, c] : p) {
            if (c != 0) {
                gTerms.back().push_back({power, c});
            }
        }
    }
}

static Pair mk(const Sh &A, const Sh &B) {
    Pair r;
    r.L = A.l + B.l;
    Real p = Real(A.a) + B.a;
    r.p = double(p);
    static thread_local Real e[3][8][8][16];
    memset(e, 0, sizeof e);
    for (int d = 0; d < 3; d++) {
        Real AB = Real(A.R[d]) - B.R[d];
        r.P[d] = (Real(A.a) * A.R[d] + Real(B.a) * B.R[d]) / p;
        Real PA = r.P[d] - A.R[d], PB = r.P[d] - B.R[d];
        e[d][0][0][0] = expl(-Real(A.a) * B.a / p * AB * AB);
        for (int i = 0; i <= A.l; i++) {
            for (int j = 0; j <= B.l; j++) {
                if (i + j == 0) {
                    continue;
                }
                for (int t = 0; t <= i + j; t++) {
                    Real z = 0;
                    if (i) {
                        z = PA * e[d][i - 1][j][t] + (t ? e[d][i - 1][j][t - 1] / (2 * p) : 0) +
                            (t + 1) * e[d][i - 1][j][t + 1];
                    } else {
                        z = PB * e[d][i][j - 1][t] + (t ? e[d][i][j - 1][t - 1] / (2 * p) : 0) +
                            (t + 1) * e[d][i][j - 1][t + 1];
                    }
                    e[d][i][j][t] = z;
                }
            }
        }
    }
    const auto norm = [](double a, int l) { // of exp(-a r^2) times a solid harmonic of degree l
        double doubleFactorial = 1;
        for (int i = 2 * l - 1; i > 1; i -= 2) {
            doubleFactorial *= i;
        }
        return std::pow(2 * a / M_PI, 0.75) * std::pow(4 * a, l / 2.0) / std::sqrt(doubleFactorial);
    };
    const Real N = Real(norm(A.a, A.l)) * norm(B.a, B.l);
    for (const Terms &first : gTerms) {
        for (const Terms &second : gTerms) {
            V row;
            for (int t = 0; t <= r.L; t++) {
                for (int u = 0; t + u <= r.L; u++) {
                    for (int v = 0; t + u + v <= r.L; v++) {
                        Real sum = 0;
                        for (const auto &[a, ca] : first) {
                            for (const auto &[b, cb] : second) {
                                if (t <= a[0] + b[0] && u <= a[1] + b[1] && v <= a[2] + b[2]) {
                                    sum += ca * cb * e[0][a[0]][b[0]][t] * e[1][a[1]][b[1]][u] *
                                           e[2][a[2]][b[2]][v];
                                }
                            }
                        }
                        row.push_back(N * sum);
                    }
                }
            }
            r.E.push_back(row);
        }
    }
    return r;
}

static void hall(const Real *F, int L, Real al, const Real *R, std::vector<Real> &o) {
    static thread_local std::vector<std::vector<Real>> r;
    int S = (L + 1) * (L + 1) * (L + 1);
    r.assign(L + 1, std::vector<Real>(S, 0));
    auto id = [&](int t, int u, int v) { return (t * (L + 1) + u) * (L + 1) + v; };
    Real s = 1;
    for (int m = 0; m <= L; m++) {
        r[m][0] = s * F[m];
        s *= -2 * al;
    }
    for (int N = 1; N <= L; N++) {
        for (int m = 0; m + N <= L; m++) {
            for (int t = 0; t <= N; t++) {
                for (int u = 0; t + u <= N; u++) {
                    int v = N - t - u;
                    Real z;
                    if (t) {
                        z = R[0] * r[m + 1][id(t - 1, u, v)] +
                            (t > 1 ? (t - 1) * r[m + 1][id(t - 2, u, v)] : 0);
                    } else if (u) {
                        z = R[1] * r[m + 1][id(t, u - 1, v)] +
                            (u > 1 ? (u - 1) * r[m + 1][id(t, u - 2, v)] : 0);
                    } else {
                        z = R[2] * r[m + 1][id(t, u, v - 1)] +
                            (v > 1 ? (v - 1) * r[m + 1][id(t, u, v - 2)] : 0);
                    }
                    r[m][id(t, u, v)] = z;
                }
            }
        }
    }
    o = r[0];
}

// The second derivatives of the field gradient, from the fourth derivatives of the potential. The components
// of the field gradient are the second derivatives ab without their trace, and each has the six second
// derivatives cd.
static V FieldGradientDerivatives(const V &fourth) {
    const int kComponents = 15;
    const auto index = [](std::array<int, 4> axes) { // position of a fourth derivative in the loops of main
        int powers[3] = {0, 0, 0}, i = 0;
        for (int axis : axes) {
            ++powers[axis];
        }
        for (int t = 0; t < powers[0]; ++t) {
            i += 5 - t;
        }
        return i + powers[1];
    };
    V out;
    for (size_t i = 0; i < fourth.size(); i += kComponents) {
        for (int a = 0; a < 3; ++a) {
            for (int b = a; b < 3; ++b) {
                for (int c = 0; c < 3; ++c) {
                    for (int d = c; d < 3; ++d) {
                        Real value = fourth[i + index({a, b, c, d})];
                        if (a == b) {
                            for (int e = 0; e < 3; ++e) {
                                value -= fourth[i + index({e, e, c, d})] / 3;
                            }
                        }
                        out.push_back(value);
                    }
                }
            }
        }
    }
    return out;
}

// The error of an integral I = sum a_n F_n is at most b |e_L| / F_L + m d, where e_L is the error of the
// highest order and d the largest relative mismatch. b and m follow from the identity for the error with the
// asymptotic values G_n.
struct Factors {
    double highest = 0, mismatch = 0;
};

void AddFactors(const std::vector<V> &res, int first, int L, double x, const Q *F, Real largest,
                Factors &factors) {
    std::vector<Real> ratio(L + 1); // G_n / F_n
    Q g = sqrtq(M_PIq / Q(x)) / 2;
    for (int n = 0; n <= L; ++n) {
        ratio[n] = Real(g / F[n]);
        g *= Q(2 * n + 1) / (2 * Q(x));
    }
    Real highest = 0, mismatch = 0;
    for (size_t i = 0; i < res[first].size(); ++i) {
        Real partial = 0, sum = 0;
        for (int n = 0; n <= L; ++n) {
            partial += res[first + n][i] * ratio[n];
            if (n < L) {
                sum += fabsl(partial) / ratio[n];
            }
        }
        highest = fmaxl(highest, fabsl(partial) / ratio[L]);
        mismatch = fmaxl(mismatch, sum);
    }
    factors.highest = fmax(factors.highest, double(highest / largest));
    factors.mismatch = fmax(factors.mismatch, double(mismatch / largest));
}

int main(int c, char **v) {
    if (c != 7 && c != 8) {
        std::puts("nuclear l DERIVATIVES COUNT SEED LOW HIGH [LIMIT]");
        return 1;
    }
    const int l = atoi(v[1]), derivatives = atoi(v[2]), count = atoi(v[3]), seed = atoi(v[4]);
    // charge distributions with exp(-LIMIT) and less are left out
    const double low = atof(v[5]), high = atof(v[6]), limit = c == 8 ? atof(v[7]) : 20, bohr = 0.529177210903;
    LoadCodes();
    MakeHarmonics(l);
    std::vector<Sh> sh;
    std::vector<std::array<double, 3>> nuclei;
    for (double radius : {1.391, 2.471}) {
        for (int i = 0; i < 6; ++i) {
            nuclei.push_back({radius / bohr * cos(i * M_PI / 3), radius / bohr * sin(i * M_PI / 3), 0});
        }
    }
    FILE *f = fopen("exponents.txt", "r");
    char b[9];
    int Z, ll;
    double a;
    while (fscanf(f, "%8s %d %d %lf", b, &Z, &ll, &a) == 4) {
        if (ll == l) {
            for (int i = 0; i < 6; ++i) {
                const auto &R = nuclei[i + (Z == 6 ? 0 : 6)];
                sh.push_back({Z, l, a, {R[0], R[1], R[2]}});
            }
        }
    }
    std::mt19937_64 g(seed), sign(seed + 1000);
    Factors factors;
    const int W = 7, L = 2 * l + derivatives;
    const char *nm[W] = {"libcint",
                         "libint2",
                         "boys-recurrence",
                         "boys-separate-fits",
                         "boys-no-exponential",
                         "exact-rounded",
                         "libcint-random-signs"};
    double ab[W] = {0}, re[W] = {0}, gm[W] = {0}, amplification = 0, logs = 0;
    int used[W] = {0};
    for (int n = 0; n < count;) {
        const Sh A = sh[g() % sh.size()], B = sh[g() % sh.size()];
        const auto C = nuclei[g() % nuclei.size()];
        const double p = A.a + B.a;
        double x2 = 0;
        for (int d = 0; d < 3; d++) {
            x2 += std::pow((A.a * A.R[d] + B.a * B.R[d]) / p - C[d], 2);
        }
        const double kab = A.a * B.a / p * (pow(A.R[0] - B.R[0], 2) + pow(A.R[1] - B.R[1], 2));
        if (p * x2 < low || p * x2 > high || kab > limit) {
            continue;
        }
        const Pair P = mk(A, B);
        const Real alpha = Real(A.a) + B.a;
        Real R[3], x = 0;
        for (int d = 0; d < 3; d++) {
            R[d] = P.P[d] - C[d];
            x += R[d] * R[d];
        }
        const double xd = double(x * alpha);
        Q F[33];
        Reference(xd, F);
        const Real pre = 2 * M_PIl / alpha;
        std::vector<V> res;
        for (int k = -1; k < W + L + 1; k++) // -1: exact values, from W on: one order alone
        {
            if ((k == 3 && xd >= kSeparateFitsEnd) || (k == 4 && xd <= kPublishedLimit)) {
                res.push_back(V());
                continue;
            }
            double y[64];
            if (k == 0 || k == 6) {
                Libcint(L, xd, y);
            }
            if (k == 1) {
                Libint2(xd, y);
            }
            if (k == 2) {
                boys::BoysAllOrders(L, xd, y);
            }
            if (k == 3) {
                SeparateFits(xd, y);
            }
            if (k == 4 && xd <= 31) {
                WithoutExponential(L, xd, y);
            }
            if (k == 4 && xd > 31) {
                boys::BoysAllOrdersWithFarRepresentation<boys::FarRepresentation::kAsymptoticRecurrence>(
                    L, xd, y);
            }
            Real G[33];
            for (int i = 0; i <= L; i++) {
                if (k == 5) {
                    y[i] = double(F[i]);
                }
                G[i] = Real(k < 0 ? F[i] : k >= W ? (i == k - W ? F[i] : 0) : Q(y[i]) - F[i]);
                if (k == 6 && (sign() & 1)) {
                    G[i] = -G[i];
                }
            }
            V H, out;
            hall(G, L, alpha, R, H);
            const auto id = [&](int t, int u, int w) { return (t * (L + 1) + u) * (L + 1) + w; };
            for (const V &row : P.E) {
                for (int t0 = 0; t0 <= derivatives; ++t0) {
                    for (int u0 = 0; t0 + u0 <= derivatives; ++u0) {
                        const int w0 = derivatives - t0 - u0;
                        Real sum = 0;
                        int i = 0;
                        for (int t = 0; t <= P.L; t++) {
                            for (int u = 0; t + u <= P.L; u++) {
                                for (int w = 0; t + u + w <= P.L; w++) {
                                    sum += row[i++] * H[id(t + t0, u + u0, w + w0)];
                                }
                            }
                        }
                        out.push_back(pre * sum);
                    }
                }
            }
            if (derivatives ==
                2) { // the field gradient has no trace: take a third of the trace from xx, yy and zz
                for (size_t i = 0; i < out.size(); i += 6) {
                    const Real third = (out[i] + out[i + 2] + out[i + 5]) / 3;
                    out[i] -= third;
                    out[i + 2] -= third;
                    out[i + 5] -= third;
                }
            }
            if (derivatives == 4) {
                out = FieldGradientDerivatives(out);
            }
            res.push_back(out);
        }
        if (getenv("PRINT_INTEGRALS")) // for check_nuclear.py
        {
            printf("shells %.17g %.17g", A.a, B.a);
            for (int d = 0; d < 3; ++d) {
                printf(" %.17g %.17g %.17g", A.R[d], B.R[d], C[d]);
            }
            printf("\nvalues");
            for (Real z : res[0]) {
                printf(" %.17Lg", z);
            }
            printf("\n");
        }
        Real mx = 0, sizes = 0;
        for (size_t i = 0; i < res[0].size(); i++) {
            mx = std::max(mx, std::abs(res[0][i]));
            Real sum = 0;
            for (int k = 0; k <= L; k++) {
                sum += std::abs(res[W + 1 + k][i]);
            }
            sizes = std::max(sizes, sum);
        }
        amplification = fmax(amplification, double(sizes / mx));
        logs += log(double(sizes / mx));
        AddFactors(res, W + 1, L, xd, F, mx, factors);
        for (int k = 0; k < W; k++) {
            if (res[k + 1].empty()) {
                continue;
            }
            Real m = 0;
            for (Real z : res[k + 1]) {
                m = std::max(m, std::abs(z));
            }
            used[k]++;
            ab[k] = fmax(ab[k], double(m));
            re[k] = fmax(re[k], double(m / mx));
            gm[k] += log(double(m / mx) + 1e-30);
        }
        n++;
    }
    printf("l %d derivatives %d triples %d seed %d from %g to %g\n", l, derivatives, count, seed, low, high);
    printf("amplification largest %.3g typical %.3g count %d\n", amplification, exp(logs / count), count);
    printf("highest-order-factor largest %.3g\n", factors.highest);
    printf("mismatch-factor largest %.3g\n", factors.mismatch);
    for (int k = 0; k < W; k++) {
        if (used[k]) {
            printf("%s absolute %.3g relative %.3g typical %.3g count %d\n", nm[k], ab[k], re[k],
                   exp(gm[k] / used[k]), used[k]);
        }
    }
}
