// The ways of computing the Boys function that are compared, and the quadruple precision reference.
//
// Environment:
//   LIBCINT_SO    path of libcint.so (6.2.0, from the PySCF 2.15.1 wheel for x86-64 Linux)
//   LIBINT2_TABLE path of the coefficient table of FmEval_Chebyshev7 (Libint2 2.13.1), written by
//                 libint2_table.py: 819 intervals, 41 orders, 8 coefficients, raw doubles
#pragma once

#include <boys/boys.hpp>
#include <boys/fit_tables/fp64_coarsest_chebyshev.hpp>
#include <boys/fit_tables/fp64_narrow_powers.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <dlfcn.h>
#include <quadmath.h>

using Q = __float128;

inline double gLibint2[819][41][8];
inline void (*gLibcint)(double*, double, int);

inline void LoadCodes() {
    const char* library = std::getenv("LIBCINT_SO");
    const char* table = std::getenv("LIBINT2_TABLE");
    void* handle = library ? dlopen(library, RTLD_NOW) : nullptr;
    gLibcint = handle ? reinterpret_cast<void (*)(double*, double, int)>(dlsym(handle, "gamma_inc_like"))
                      : nullptr;
    std::FILE* file = table ? std::fopen(table, "rb") : nullptr;
    if (!gLibcint || !file || std::fread(gLibint2, sizeof gLibint2, 1, file) != 1)
    {
        std::puts("set LIBCINT_SO and LIBINT2_TABLE");
        std::exit(1);
    }
    std::fclose(file);
}

// F_0..F_32: the highest order by its series of positive terms, the others by downward recurrence.
inline void Reference(Q x, Q* F) {
    const Q e = expq(-x);
    Q sum = 0, term = 1.0Q / 65;
    for (int k = 1;; ++k)
    {
        sum += term;
        term *= 2 * x / (2 * (32 + k) + 1);
        if (term < sum * 1e-36Q && 2 * x < 2 * (32 + k) + 1) break;
    }
    F[32] = sum * e;
    for (int n = 32; n > 0; --n) F[n - 1] = (2 * x * F[n] + e) / (2 * n - 1);
}

inline void Libcint(int top, double x, double* f) { gLibcint(f, x, top); }

// The libcint routine with a free limit between its two branches. With the stored limits it returns
// the bits of the library.
inline void LibcintWithLimit(int m, double t, double limit, double* f) {
    if (t == 0)
    {
        for (int i = 0; i <= m; ++i) f[i] = 1.0 / (2 * i + 1);
    }
    else if (t < limit)
    {
        double b = m + 0.5;
        const double e = 0.5 * std::exp(-t);
        double term = e, sum = e;
        const double tolerance = 0x1p-53 * e;
        for (double bi = b + 1; term > tolerance; bi += 1) { term *= t / bi; sum += term; }
        f[m] = sum / b;
        for (int i = m; i > 0; --i) { b -= 1; f[i - 1] = (e + t * f[i]) / b; }
    }
    else
    {
        const double root = std::sqrt(t), e = std::exp(-t), b = 0.5 / t;
        f[0] = 0.886226925452758 / root * std::erf(root);
        for (int i = 1; i <= m; ++i) f[i] = b * ((2 * i - 1) * f[i - 1] - e);
    }
}

// FmEval_Chebyshev7 of Libint2 without fused operations: one polynomial of degree 7 per order and
// interval of length 1/7 up to 117, and the formula without the exponential above.
inline void Libint2(double x, double* f) {
    if (x > 117)
    {
        const double inverse = 1 / x;
        f[0] = 0.88622692545275801365 * std::sqrt(inverse);
        for (int i = 1; i <= 32; ++i) f[i] = f[i - 1] * (i - 0.5) * inverse;
        return;
    }
    const double scaled = x * (1 / (1. / 7));
    const int interval = std::min(818, int(scaled));
    const double z = scaled - interval - 0.5;
    const double z2 = z * z, z3 = z2 * z, z4 = z2 * z2, z5 = z2 * z3, z6 = z3 * z3, z7 = z3 * z4;
    for (int m = 0; m <= 32; ++m)
    {
        const double* d = gLibint2[interval][m];
        const double a = d[0] * 1. + d[4] * z4, b = d[1] * z + d[5] * z5;
        const double c = d[2] * z2 + d[6] * z6, g = d[3] * z3 + d[7] * z7;
        f[m] = (a + b) + (c + g);
    }
}

// Three methods of boys: the default, a fit for the highest order with the recursion to the lower
// ones, and a separate fit for every order.
inline void FunctionTable(int highest, double x, double* f) {
    boys::AllOrders<boys::FunctionTable>(highest, x, f);
}

inline void Recurrence(int highest, double x, double* f) {
    using Option = boys::Option<boys::Route::kChebyshev, boys::Partition::kNarrow,
                                boys::Scheme::kHorner, boys::Pack::kArguments>;
    boys::AllN<Option>(highest, &x, f, 1, boys::ByOrder{});
}

inline void SeparateFits(int highest, double x, double* f) {
    using Option = boys::Option<boys::Route::kChebyshev, boys::Partition::kCoarsest,
                                boys::Scheme::kSplitClenshaw, boys::Pack::kOrders>;
    boys::AllOrders<Option>(highest, x, f);
}

inline Q PowerOf(Q base, int exponent) {
    Q p = 1;
    for (int i = 0; i < exponent; ++i) p *= base;
    return p;
}

// L! / (k! (L-2k)! 2^k) (-2)^(L-k)
inline Q SumCoefficient(int L, int k) {
    Q c = 1;
    for (int i = 2; i <= L; ++i) c *= i;
    for (int i = 2; i <= k; ++i) c /= i;
    for (int i = 2; i <= L - 2 * k; ++i) c /= i;
    for (int i = 0; i < k; ++i) c /= 2;
    for (int i = 0; i < L - k; ++i) c *= -2;
    return c;
}

// The formula without the exponential. boys uses it only from x = 106 on. The limit 28.98934 is that of a published method for orders up to 32 and an absolute error of 5e-14.
constexpr double kPublishedLimit = 28.98934;
inline void WithoutExponential(int highest, double x, double* y) {
    y[0] = 0.5 * std::sqrt(M_PI / x);
    for (int n = 1; n <= highest; ++n) y[n] = (2 * n - 1) * y[n - 1] / (2 * x);
}
