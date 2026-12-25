// The function table of boys 6.0.1 with three, four or five corrections instead of six, as methods of a user.
// They show what the accuracy of the default costs, and price_of_accuracy.cpp measures it.
#pragma once

#include <boys/boys.hpp>
#include <boys/own_method.hpp>
#include <cstddef>

namespace boys {
inline namespace BOYS_ISA {
namespace table {

// The library has the constants for three and for six corrections. These make the largest error of the others small.
template <> constexpr double Step<4>(int k) noexcept {
    constexpr double kSteps[] = {0.999999997771, 0.500000000294, 0.333352632797, 0.249998573534};
    return kSteps[k - 1] / 16.0;
}

template <> constexpr double Step<5>(int k) noexcept {
    constexpr double kSteps[] = {
        1.000000000000, 0.499999999483, 0.333333333359, 0.250010790548, 0.199999480991};
    return kSteps[k - 1] / 16.0;
}

} // namespace table
} // namespace BOYS_ISA
} // namespace boys

template <int kCorrections> struct FewerCorrections {
    static constexpr const char* kName = kCorrections == 3   ? "three corrections"
                                         : kCorrections == 4 ? "four corrections"
                                                             : "five corrections";
    static constexpr double kEnd = boys::kSeriesEnd;

    static BOYS_FORCE_INLINE void AllOrders(int nmax, double x, double* out) noexcept {
        boys::table::AllOrdersNear<kCorrections>(nmax, x, out);
    }

    static BOYS_FORCE_INLINE double Single(int n, double x) noexcept {
        return boys::table::SumAt<kCorrections>(boys::table::CellAt(boys::kSeriesTable, x), n);
    }

    static BOYS_FORCE_INLINE void
    AllN(int nmax, const double* x, double* out, std::size_t count, boys::ByOrder) noexcept {
        using V = boys::vec::Wide;
        std::size_t i = 0;

        for (; i + V::kWidth <= count; i += V::kWidth)
        {
            bool near = true;

            for (int j = 0; j < V::kWidth; ++j)
            {
                near = near && x[i + j] < kEnd;
            }

            if (near)
            {
                boys::table::ArgumentsNear<kCorrections, V>(
                    nmax, V::Load(x + i), [&](int n, typename V::Value value) {
                        V::Store(out + static_cast<std::size_t>(n) * count + i, value);
                    });
            } else
            {
                for (int j = 0; j < V::kWidth; ++j)
                {
                    One(nmax, x[i + j], out + i + j, count);
                }
            }
        }

        for (; i < count; ++i)
        {
            One(nmax, x[i], out + i, count);
        }
    }

private:
    static void One(int nmax, double x, double* out, std::size_t stride) noexcept {
        double values[boys::kMaxOrder + 1];

        if (x < kEnd)
        {
            AllOrders(nmax, x, values);
        } else
        {
            boys::AllOrders<boys::FunctionTable>(nmax, x, values);
        }

        for (int n = 0; n <= nmax; ++n)
        {
            out[static_cast<std::size_t>(n) * stride] = values[n];
        }
    }
};

using Three = FewerCorrections<3>;
using Four = FewerCorrections<4>;
using Five = FewerCorrections<5>;
