#pragma once
// The ways of computing the Boys function that are compared, and the reference values in quadruple precision.
#include "../sources/libint2.hpp"
#include "../sources/published.hpp"

#include <array>
#include <boys/all_options.hpp>
#include <boys/boys.hpp>
#include <cstdio>
#include <cstdlib>
#include <quadmath.h>

using Q = __float128;

/// F_0 to F_32: the highest order by its series of positive terms, the others by the recursion downwards.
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

struct Method {
    const char* name;
    void (*values)(int L, double x, const Q* exact, double* out); ///< F_0(x) to F_L(x)
};

template <typename Option> void Boys(int L, double x, const Q*, double* out) { boys::AllOrders<Option>(L, x, out); }

/// The same with the call for many arguments, for which options with the recursion are made.
template <typename Option> void BoysMany(int L, double x, const Q*, double* out) {
    boys::AllN<Option>(L, &x, out, 1, boys::ByOrder{});
}

/// The default in single precision. Rounding x to single precision is an error of the argument and not of the function,
/// so its effect is removed to first order with F_n' = -F_(n+1).
inline void BoysSingle(int L, double x, const Q* exact, double* out) {
    float values[33];
    const float rounded = static_cast<float>(x);
    const double change = static_cast<double>(rounded) - x;
    boys::AllOrders<boys::FunctionTable>(L, rounded, values);
    for (int n = 0; n <= L; ++n) out[n] = values[n] + change * static_cast<double>(exact[n + 1]);
}

template <typename Other> void Of(int L, double x, const Q*, double* out) { Other::AllOrders(L, x, out); }

inline void VikhamarSandberg(int L, double x, const Q*, double* out) {
    if (L == 10)
        compare::VikhamarRepisky<10>::AllOrders(10, x, out);
    else if (L == 12)
        compare::VikhamarRepisky<12>::AllOrders(12, x, out);
    else
        std::abort(); // add the order here
}

inline void Rounded(int L, double, const Q* exact, double* out) {
    for (int n = 0; n <= L; ++n) out[n] = static_cast<double>(exact[n]);
}

using FitWithRecursion = boys::Option<boys::Route::kChebyshev, boys::Partition::kNarrow, boys::Scheme::kHorner,
                                      boys::Pack::kArguments>;
using FitForEveryOrder = boys::Option<boys::Route::kChebyshev, boys::Partition::kCoarsest,
                                      boys::Scheme::kSplitClenshaw, boys::Pack::kOrders>;

inline constexpr std::array<Method, 9> kMethods = {{
    {"exact values, rounded", Rounded},
    {"boys, default option", Boys<boys::FunctionTable>},
    {"boys, fit with recursion", BoysMany<FitWithRecursion>},
    {"boys, fit for every order", Boys<FitForEveryOrder>},
    {"boys::MostDigits", Boys<boys::MostDigits>},
    {"Libint, default", Of<compare::Libint2<32>>},
    {"Libint, Taylor", Of<compare::Libint2Taylor<32>>},
    {"Vikhamar-Sandberg and Repisky", VikhamarSandberg},
    {"boys, default option, single", BoysSingle},
}};
