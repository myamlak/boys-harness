// Two-electron integrals over four primitive shells of benzene, with inexact Boys function values
// and every other step in quadruple precision.
//
//   integrals l COUNT SEED LOW HIGH
//
// takes COUNT random quartets of shells of angular momentum l whose argument lies in (LOW, HIGH)
// and prints, for every way of computing the Boys function, the largest absolute error, the
// largest error relative to the largest integral of the quartet, and the geometric mean of the
// latter. The line "amplification" gives the largest value and the geometric mean of the factor
// max sum_n |a_n F_n| / max |sum_n a_n F_n|, where an integral is sum_n a_n F_n and both maxima run
// over the integrals of the quartet. The functions are normalised real solid harmonics. The primitive exponents are read from exponents.txt (basis set, Z, l, exponent).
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

static Polynomial Times(const Polynomial& p, int axis, Real factor) {
    Polynomial r;
    for (const auto& [power, c] : p)
    {
        auto q = power;
        ++q[axis];
        r[q] += factor * c;
    }
    return r;
}

static void Add(Polynomial& a, const Polynomial& b) {
    for (const auto& [power, c] : b) a[power] += c;
}

static void MakeHarmonics(int l) {
    // recurrences in l, from S_00 = 1 with the normalisation of Racah
    std::vector<std::vector<Polynomial>> S(l + 1);
    S[0] = {{{{0, 0, 0}, 1}}};
    for (int k = 0; k < l; ++k)
    {
        S[k + 1].resize(2 * k + 3);
        const Real c = sqrtl(Real(2 * k + 1) / (2 * k + 2)) * (k == 0 ? sqrtl(2.0L) : 1);
        Polynomial& plus = S[k + 1][2 * k + 2];
        Polynomial& minus = S[k + 1][0];
        plus = Times(S[k][2 * k], 0, c);
        minus = Times(S[k][2 * k], 1, c);
        if (k > 0)
        {
            Add(plus, Times(S[k][0], 1, -c));
            Add(minus, Times(S[k][0], 0, c));
        }
        for (int m = -k; m <= k; ++m)
        {
            const Real d = 1 / sqrtl(Real((k + m + 1) * (k - m + 1)));
            S[k + 1][m + k + 1] = Times(S[k][m + k], 2, (2 * k + 1) * d);
            if (std::abs(m) < k)
                for (int axis = 0; axis < 3; ++axis)
                    Add(S[k + 1][m + k + 1],
                        Times(Times(S[k - 1][m + k - 1], axis, 1), axis, -sqrtl(Real((k + m) * (k - m))) * d));
        }
    }
    for (const Polynomial& p : S[l])
    {
        gTerms.emplace_back();
        for (const auto& [power, c] : p)
            if (c != 0) gTerms.back().push_back({power, c});
    }
}

static Pair mk(const Sh& A, const Sh& B) {
    Pair r;
    r.L = A.l + B.l;
    Real p = Real(A.a) + B.a;
    r.p = double(p);
    static thread_local Real e[3][8][8][16];
    memset(e, 0, sizeof e);
    for (int d = 0; d < 3; d++)
    {
        Real AB = Real(A.R[d]) - B.R[d];
        r.P[d] = (Real(A.a) * A.R[d] + Real(B.a) * B.R[d]) / p;
        Real PA = r.P[d] - A.R[d], PB = r.P[d] - B.R[d];
        e[d][0][0][0] = expl(-Real(A.a) * B.a / p * AB * AB);
        for (int i = 0; i <= A.l; i++)
        {
            for (int j = 0; j <= B.l; j++)
            {
                if (i + j == 0)
                {
                    continue;
                }
                for (int t = 0; t <= i + j; t++)
                {
                    Real z = 0;
                    if (i)
                    {
                        z = PA * e[d][i - 1][j][t] + (t ? e[d][i - 1][j][t - 1] / (2 * p) : 0) +
                            (t + 1) * e[d][i - 1][j][t + 1];
                    } else
                    {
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
        for (int i = 2 * l - 1; i > 1; i -= 2) doubleFactorial *= i;
        return std::pow(2 * a / M_PI, 0.75) * std::pow(4 * a, l / 2.0) / std::sqrt(doubleFactorial);
    };
    const Real N = Real(norm(A.a, A.l)) * norm(B.a, B.l);
    for (const Terms& first : gTerms)
        for (const Terms& second : gTerms)
        {
            V row;
            for (int t = 0; t <= r.L; t++)
                for (int u = 0; t + u <= r.L; u++)
                    for (int v = 0; t + u + v <= r.L; v++)
                    {
                        Real sum = 0;
                        for (const auto& [a, ca] : first)
                            for (const auto& [b, cb] : second)
                                if (t <= a[0] + b[0] && u <= a[1] + b[1] && v <= a[2] + b[2])
                                    sum += ca * cb * e[0][a[0]][b[0]][t] * e[1][a[1]][b[1]][u] * e[2][a[2]][b[2]][v];
                        row.push_back(N * sum);
                    }
            r.E.push_back(row);
        }
    return r;
}

static void hall(const Real* F, int L, Real al, const Real* R, std::vector<Real>& o) {
    static thread_local std::vector<std::vector<Real>> r;
    int S = (L + 1) * (L + 1) * (L + 1);
    r.assign(L + 1, std::vector<Real>(S, 0));
    auto id = [&](int t, int u, int v) { return (t * (L + 1) + u) * (L + 1) + v; };
    Real s = 1;
    for (int m = 0; m <= L; m++)
    {
        r[m][0] = s * F[m];
        s *= -2 * al;
    }
    for (int N = 1; N <= L; N++)
    {
        for (int m = 0; m + N <= L; m++)
        {
            for (int t = 0; t <= N; t++)
            {
                for (int u = 0; t + u <= N; u++)
                {
                    int v = N - t - u;
                    Real z;
                    if (t)
                    {
                        z = R[0] * r[m + 1][id(t - 1, u, v)] +
                            (t > 1 ? (t - 1) * r[m + 1][id(t - 2, u, v)] : 0);
                    } else if (u)
                    {
                        z = R[1] * r[m + 1][id(t, u - 1, v)] +
                            (u > 1 ? (u - 1) * r[m + 1][id(t, u - 2, v)] : 0);
                    } else
                    {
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

// The error of an integral I = sum a_n F_n is at most b |e_L| / F_L + m d, where e_L is the error of the highest order
// and d the largest relative mismatch. b and m follow from the identity for the error with the asymptotic values G_n.
struct Factors {
    double highest = 0, mismatch = 0;
};

void AddFactors(const std::vector<V> &res, int first, int L, double x, const Q *F, Real largest, Factors &factors) {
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

int main(int c, char** v) {
    if (c != 6 && c != 7)
    {
        std::puts("integrals l COUNT SEED LOW HIGH [LIMIT]");
        return 1;
    }
    int l = atoi(v[1]);
    int count = atoi(v[2]);
    int seed = atoi(v[3]);
    double low = atof(v[4]), high = atof(v[5]);
    double limit = c == 7 ? atof(v[6]) : 20; // charge distributions with exp(-limit) and less are left out
    LoadCodes();
    MakeHarmonics(l);
    FILE* f;
    std::vector<Sh> sh;
    f = fopen("exponents.txt", "r");
    char b[9];
    int Z, ll;
    double a;
    std::vector<std::pair<int, double>> ex;
    while (fscanf(f, "%8s %d %d %lf", b, &Z, &ll, &a) == 4)
    {
        if (ll == l)
        {
            ex.push_back({Z, a});
        }
    }
    for (auto& q : ex)
    {
        for (int i = 0; i < 6; i++)
        {
            double rr = (q.first == 6 ? 1.391 : 2.471) / 0.529177210903;
            Sh s;
            s.Z = q.first;
            s.l = l;
            s.a = q.second;
            s.R[0] = rr * cos(i * M_PI / 3);
            s.R[1] = rr * sin(i * M_PI / 3);
            s.R[2] = 0;
            sh.push_back(s);
        }
    }
    std::mt19937_64 g(seed), sign(seed + 1000);
    Factors factors;
    const int W = 7;
    const char* nm[W] = {"libcint",
                         "libint2",
                         "boys-recurrence",
                         "boys-separate-fits",
                         "boys-no-exponential",
                         "exact-rounded",
                         "libcint-random-signs"};
    double ab[W] = {0}, re[W] = {0}, gm[W] = {0}, big = 0;
    double amplification = 0, logs = 0;
    int used[W] = {0};
    int n = 0;
    int L = 4 * l;
    while (n < count)
    {
        Sh A = sh[g() % sh.size()], B = sh[g() % sh.size()], C = sh[g() % sh.size()],
           D = sh[g() % sh.size()];
        double p = A.a + B.a, q = C.a + D.a, al = p * q / (p + q);
        double x2 = 0;
        for (int d = 0; d < 3; d++)
        {
            double z = (A.a * A.R[d] + B.a * B.R[d]) / p - (C.a * C.R[d] + D.a * D.R[d]) / q;
            x2 += z * z;
        }
        if (al * x2 < low || al * x2 > high)
        {
            continue;
        }
        double kab = A.a * B.a / p * (pow(A.R[0] - B.R[0], 2) + pow(A.R[1] - B.R[1], 2)),
               kcd = C.a * D.a / q * (pow(C.R[0] - D.R[0], 2) + pow(C.R[1] - D.R[1], 2));
        if (kab + kcd > limit)
        {
            continue;
        }
        Pair P = mk(A, B), K = mk(C, D);
        Real pp = Real(A.a) + B.a, qq = Real(C.a) + D.a, alp = pp * qq / (pp + qq), R[3], x = 0;
        for (int d = 0; d < 3; d++)
        {
            R[d] = P.P[d] - K.P[d];
            x += R[d] * R[d];
        }
        x *= alp;
        double xd = double(x);
        Q F[33];
        Reference(xd, F);
        Real pre = 2 * powl(M_PIl, 2.5L) / (pp * qq * sqrtl(pp + qq));
        std::vector<V> res;
        for (int k = -1; k < W + L + 1; k++) // -1: exact values, from W on: one order alone
        {
            double y[64];
            Real G[33];
            if ((k == 3 && xd >= kSeparateFitsEnd) || (k == 4 && xd <= kPublishedLimit))
            {
                res.push_back(V());
                continue;
            }
            if (k == 0 || k == 6)
            {
                Libcint(L, xd, y);
            }
            if (k == 1)
            {
                Libint2(xd, y);
            }
            if (k == 2)
            {
                boys::BoysAllOrders(L, xd, y);
            }
            if (k == 3)
            {
                SeparateFits(xd, y);
            }
            if (k == 4 && xd <= 31) WithoutExponential(L, xd, y);
            if (k == 4 && xd > 31)
            {
                boys::BoysAllOrdersWithFarRepresentation<
                    boys::FarRepresentation::kAsymptoticRecurrence>(L, xd, y);
            }
            if (k == 5)
            {
                for (int i = 0; i <= L; i++)
                {
                    y[i] = double(F[i]);
                }
            }
            for (int i = 0; i <= L; i++)
            {
                G[i] = Real(k < 0 ? F[i] : k >= W ? (i == k - W ? F[i] : 0) : Q(y[i]) - F[i]);
                if (k == 6 && (sign() & 1))
                {
                    G[i] = -G[i];
                }
            }
            V H;
            hall(G, L, alp, R, H);
            auto id = [&](int t, int u, int w) { return (t * (L + 1) + u) * (L + 1) + w; };
            int M = P.L;
            std::vector<std::array<int, 3>> hv;
            for (int t = 0; t <= M; t++)
            {
                for (int u = 0; t + u <= M; u++)
                {
                    for (int w = 0; t + u + w <= M; w++)
                    {
                        hv.push_back({t, u, w});
                    }
                }
            }
            int nh = hv.size(), nb = P.E.size(), nk = K.E.size();
            V tmp(nb * nh, 0), out(nb * nk, 0);
            for (int i = 0; i < nb; i++)
            {
                for (int a1 = 0; a1 < nh; a1++)
                {
                    Real e = P.E[i][a1];
                    if (e == 0)
                    {
                        continue;
                    }
                    for (int b1 = 0; b1 < nh; b1++)
                    {
                        tmp[i * nh + b1] += e * H[id(hv[a1][0] + hv[b1][0],
                                                     hv[a1][1] + hv[b1][1],
                                                     hv[a1][2] + hv[b1][2])];
                    }
                }
            }
            for (int b1 = 0; b1 < nh; b1++)
            {
                if ((hv[b1][0] + hv[b1][1] + hv[b1][2]) & 1)
                {
                    for (int i = 0; i < nb; i++)
                    {
                        tmp[i * nh + b1] = -tmp[i * nh + b1];
                    }
                }
            }
            for (int j = 0; j < nk; j++)
            {
                for (int b1 = 0; b1 < nh; b1++)
                {
                    Real e = K.E[j][b1] * pre;
                    if (e == 0)
                    {
                        continue;
                    }
                    for (int i = 0; i < nb; i++)
                    {
                        out[i * nk + j] += tmp[i * nh + b1] * e;
                    }
                }
            }
            res.push_back(out);
        }
        Real mx = 0;
        for (Real z : res[0])
        {
            mx = fmaxl(mx, fabsl(z));
        }
        big = fmax(big, double(mx));
        Real sizes = 0;
        for (size_t i = 0; i < res[0].size(); i++)
        {
            Real sum = 0;
            for (int k = 0; k <= L; k++)
            {
                sum += fabsl(res[W + 1 + k][i]);
            }
            sizes = fmaxl(sizes, sum);
        }
        amplification = fmax(amplification, double(sizes / mx));
        logs += log(double(sizes / mx));
        AddFactors(res, W + 1, L, xd, F, mx, factors);
        for (int k = 0; k < W; k++)
        {
            if (res[k + 1].empty())
            {
                continue;
            }
            used[k]++;
            Real m = 0;
            for (Real z : res[k + 1])
            {
                m = fmaxl(m, fabsl(z));
            }
            ab[k] = fmax(ab[k], double(m));
            re[k] = fmax(re[k], double(m / mx));
            gm[k] += log(double(m / mx) + 1e-30);
        }
        n++;
    }
    printf("l %d quartets %d seed %d from %g to %g largest integral %.3g\n",
           l,
           n,
           seed,
           low,
           high,
           big);
    printf("amplification largest %.3g typical %.3g count %d\n", amplification, exp(logs / n), n);
    printf("highest-order-factor largest %.3g\n", factors.highest);
    printf("mismatch-factor largest %.3g\n", factors.mismatch);
    for (int k = 0; k < W; k++)
    {
        if (used[k])
        {
            printf("%s absolute %.3g relative %.3g typical %.3g count %d\n",
                   nm[k],
                   ab[k],
                   re[k],
                   exp(gm[k] / used[k]),
                   used[k]);
        }
    }
}
