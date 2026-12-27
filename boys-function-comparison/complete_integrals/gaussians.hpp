#pragma once
// The parts that electron_repulsion.cpp and field_gradients.cpp share: Gaussian functions with real solid harmonics,
// their products, and the statistics of the errors.
#include "methods.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <random>
#include <utility>
#include <vector>

// Boys function values and their errors are formed in quadruple precision. The integrals are linear in
// them and are summed in extended precision (64 bits).
using Real = long double;
using V = std::vector<Real>;

/// A shell of primitive functions: atomic number, angular momentum, exponent, position.
struct Shell {
    int Z, l;
    double a;
    double R[3];
};

struct Pair {
    int L;
    double p;
    Real P[3];
    std::vector<V> E;
}; // rows of E: products of two functions, columns: powers t, u, v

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

/// The expansion of all products of two shells in Hermite functions.
static Pair MakePair(const Shell& A, const Shell& B) {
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

/// The derivatives of F_0(al |R|^2) with respect to R up to order L, from the values F of the Boys function.
static void HermiteIntegrals(const Real* F, int L, Real al, const Real* R, std::vector<Real>& o) {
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

/// The shells of angular momentum l of benzene. exponents.txt has a line "basis, atomic number, l, exponent" for each.
static std::vector<Shell> BenzeneShells(int l) {
    std::FILE* file = std::fopen("exponents.txt", "r");
    if (!file)
    {
        std::puts("exponents.txt is missing");
        std::exit(1);
    }
    char basis[9];
    int Z, of;
    double a;
    std::vector<Shell> shells;
    while (std::fscanf(file, "%8s %d %d %lf", basis, &Z, &of, &a) == 4)
    {
        for (int i = 0; of == l && i < 6; ++i)
        {
            const double radius = (Z == 6 ? 1.391 : 2.471) / 0.529177210903;
            shells.push_back({Z, l, a, {radius * std::cos(i * M_PI / 3), radius * std::sin(i * M_PI / 3), 0}});
        }
    }
    std::fclose(file);
    return shells;
}

/// The largest errors that the values of each method cause.
struct Statistics {
    std::array<double, kMethods.size()> absolute{}, relative{};
    double amplification = 0;

    /// \p exact: the integrals of one combination of shells. \p errors: for each method, the errors of these integrals.
    /// \p terms: for each order n, the integrals with F_n alone.
    void Add(const V& exact, const std::vector<V>& errors, const std::vector<V>& terms) {
        Real largest = 0, sizes = 0;
        for (std::size_t i = 0; i < exact.size(); ++i)
        {
            largest = std::fmax(largest, std::fabs(exact[i]));
            Real sum = 0;
            for (const V& term : terms) sum += std::fabs(term[i]);
            sizes = std::fmax(sizes, sum);
        }
        amplification = std::fmax(amplification, double(sizes / largest));
        for (std::size_t k = 0; k < errors.size(); ++k)
            for (Real e : errors[k])
            {
                absolute[k] = std::fmax(absolute[k], double(std::fabs(e)));
                relative[k] = std::fmax(relative[k], double(std::fabs(e) / largest));
            }
    }

    void Print() const {
        std::printf("amplification %.3g\n", amplification);
        for (std::size_t k = 0; k < kMethods.size(); ++k)
            std::printf("%-36s absolute %.3e  relative %.3e\n", kMethods[k].name, absolute[k], relative[k]);
    }
};

/// Calls integrals(G) with the exact values of F_0 to F_L at x, with the errors of each method, and with each order alone.
template <typename Integrals> void Test(int L, double x, Statistics& statistics, const Integrals& integrals) {
    Q exact[33];
    Reference(x, exact);
    Real G[33];
    for (int n = 0; n <= L; ++n) G[n] = Real(exact[n]);
    const V reference = integrals(G);
    std::vector<V> errors, terms;
    for (const Method& method : kMethods)
    {
        double y[33];
        method.values(L, x, exact, y);
        for (int n = 0; n <= L; ++n) G[n] = Real(Q(y[n]) - exact[n]);
        errors.push_back(integrals(G));
    }
    for (int only = 0; only <= L; ++only)
    {
        for (int n = 0; n <= L; ++n) G[n] = n == only ? Real(exact[n]) : 0;
        terms.push_back(integrals(G));
    }
    statistics.Add(reference, errors, terms);
}
