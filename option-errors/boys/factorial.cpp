// All 432 settings of the boys library: every order 0..32 for a list of arguments.
#include <boys/all_options.hpp>
#include <boys/boys.hpp>
#include <cstdio>
#include <utility>
#include <vector>

using namespace boys;

// The values of each option. The first one is the default of the library.
constexpr Route kRoutes[] = {Route::kFunctionTable, Route::kChebyshev, Route::kRational};
constexpr Scheme kSchemes[] = {Scheme::kHorner, Scheme::kSplitClenshaw};
constexpr Pack kPacks[] = {Pack::kOrders, Pack::kArguments};
constexpr Partition kPartitions[] = {Partition::kUniform, Partition::kNarrow, Partition::kCoarsest};
constexpr Division kDivisions[] = {Division::kReciprocal, Division::kExact, Division::kRefinedReciprocal};
constexpr Exponential kExponentials[] = {Exponential::kFast, Exponential::kLibrary};
constexpr Digits kDigits[] = {Digits::kGuaranteed, Digits::kMost};

// The setting with a number from 0 to 431, the last option running fastest.
template <int I>
using Setting = Option<kRoutes[I / 144], kPartitions[I / 12 % 3], kSchemes[I / 72 % 2], kPacks[I / 36 % 2],
                       kDivisions[I / 4 % 3], kExponentials[I / 2 % 2], kDigits[I % 2]>;

template <typename O, typename Real> void Write(const std::vector<Real>& x, std::FILE* file) {
    std::vector<Real> f(33 * x.size());
    AllN<O>(32, x.data(), f.data(), x.size(), ByOrder{});
    std::fwrite(f.data(), sizeof(Real), f.size(), file);
}

int main(int, char** names) {
    std::vector<double> x;
    std::FILE* file = std::fopen(names[1], "rb");
    for (double value; std::fread(&value, 8, 1, file) == 1;) x.push_back(value);
    const std::vector<float> single(x.begin(), x.end());
    std::FILE* f = std::fopen(names[2], "wb");
    std::FILE* g = std::fopen(names[3], "wb");
    [&]<int... I>(std::integer_sequence<int, I...>) {
        ((Write<Setting<I>>(x, f), Write<Setting<I>>(single, g)), ...);
    }(std::make_integer_sequence<int, 432>{});
}
