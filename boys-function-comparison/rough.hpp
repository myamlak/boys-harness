// The sum of the function table with three corrections and the plain factors 1/k!, as a short example of a user's own
// method. It keeps seven digits. The loop is plain C++, without the vector registers of the library, which
// fewer_corrections.hpp uses.
#pragma once

#include <boys/own_method.hpp>

struct Rough {
    static constexpr const char* kName = "Rough";
    static constexpr double kEnd = 106.0;

    static void AllOrders(int nmax, double x, double* out) noexcept {
        const int i = static_cast<int>(16.0 * x);
        const double* f = boys::kSeriesTable + 40 * i;
        const double t = (i + 0.5) / 16.0 - x;

        for (int n = 0; n <= nmax; ++n)
        {
            out[n] = f[n] + t * (f[n + 1] + t / 2.0 * (f[n + 2] + t / 3.0 * f[n + 3]));
        }
    }
};
