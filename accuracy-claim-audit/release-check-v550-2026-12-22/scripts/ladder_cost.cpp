// Cost of a 33-order double ladder at v5.5.0, every output consumed (no dead-code elimination).
#include <boys/boys.hpp>
#include <chrono>
#include <cstdio>
#include <vector>
#include <random>
using namespace boys;
template <class F> double run(const std::vector<double>& xv, F f, double* acc) {
    double out[33];
    auto t0 = std::chrono::steady_clock::now();
    for (double x : xv) { f(x, out); for (int k = 0; k < 33; ++k) acc[k] += out[k]; }
    auto t1 = std::chrono::steady_clock::now();
    return std::chrono::duration<double, std::nano>(t1 - t0).count() / xv.size();
}
int main() {
    double acc[33] = {};
    struct R { double lo, hi; const char* name; } rs[] = {{0, 11.9, "A [0,11.9)"}, {11.9, 29, "B [11.9,29)"}, {29, 31, "[29,31]"}, {31.000001, 200, "C (31,200)"}};
    for (int rep = 0; rep < 3; ++rep) for (auto r : rs) {
        std::mt19937_64 g(1); std::uniform_real_distribution<double> u(r.lo, r.hi);
        std::vector<double> xv(200000); for (auto& v : xv) v = u(g);
        double d = run(xv, [](double x, double* o){ BoysAllOrders(32, x, o); }, acc);
        if (r.lo < 31) { if (rep) std::printf("rep %d %-12s default %.1f ns\n", rep, r.name, d); continue; }
        double a = run(xv, [](double x, double* o){ BoysAllOrdersWithFarRepresentation<FarRepresentation::kAsymptoticRecurrence>(32, x, o); }, acc);
        double c = run(xv, [](double x, double* o){ BoysAllOrdersWithFarRepresentation<FarRepresentation::kCorrectedSeed>(32, x, o); }, acc);
        if (rep) std::printf("rep %d %-12s default %.1f  asymptotic %.1f  corrected seed %.1f ns\n", rep, r.name, d, a, c);
    }
    double s = 0; for (double v : acc) s += v; std::printf("sink %g\n", s);
}
