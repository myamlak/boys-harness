// Far-region arms at v5.5.0: values at the running-example cell and the cost of each arm.
#include <boys/boys.hpp>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>
#include <random>
using namespace boys;
int main() {
    const double xs[] = {31.0, std::nextafter(31.0, 100.0), 31.5, 35.0, 50.0};
    for (double x : xs) {
        double d[33], a[33], c[33];
        BoysAllOrders(32, x, d);
        BoysAllOrdersWithFarRepresentation<FarRepresentation::kAsymptoticRecurrence>(32, x, a);
        BoysAllOrdersWithFarRepresentation<FarRepresentation::kCorrectedSeed>(32, x, c);
        std::printf("x=%.17g  F32: default=%.17g asym=%.17g corrected=%.17g  single=%.17g\n", x, d[32], a[32], c[32], BoysSingle(32, x));
    }
    // timing: all-orders ladder n=32 over many far arguments
    std::mt19937_64 g(1); std::uniform_real_distribution<double> u(31.000001, 200.0);
    std::vector<double> xv(200000); for (auto& v : xv) v = u(g);
    double out[33]; double sink = 0;
    for (int rep = 0; rep < 3; ++rep) {
        auto t0 = std::chrono::steady_clock::now();
        for (double x : xv) { BoysAllOrdersWithFarRepresentation<FarRepresentation::kAsymptoticRecurrence>(32, x, out); sink += out[32]; }
        auto t1 = std::chrono::steady_clock::now();
        for (double x : xv) { BoysAllOrdersWithFarRepresentation<FarRepresentation::kCorrectedSeed>(32, x, out); sink += out[32]; }
        auto t2 = std::chrono::steady_clock::now();
        for (double x : xv) { BoysAllOrders(32, x, out); sink += out[32]; }
        auto t3 = std::chrono::steady_clock::now();
        auto ns = [&](auto a, auto b){ return std::chrono::duration<double, std::nano>(b - a).count() / xv.size(); };
        std::printf("rep %d ns/argument (n=0..32 ladder): asymptotic %.2f  corrected %.2f  default BoysAllOrders %.2f\n", rep, ns(t0,t1), ns(t1,t2), ns(t2,t3));
    }
    std::printf("sink %g\n", sink);
}
