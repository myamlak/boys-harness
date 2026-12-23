// Errors of single orders of the Boys function and of the integral that is built from them.
//
//   integral_error L COUNT LOW HIGH SEED
//
// draws COUNT random arguments from (LOW, HIGH) and prints, for every way of computing the Boys
// function, the largest value of
//   absolute   error of a single order n = L/2..L
//   relative   error of a single order
//   highest    relative error of order L
//   mismatch   relative mismatch of two orders, |2x e_n - (2n-1) e_(n-1)| / ((2n-1) F_(n-1))
//   integral   E_L = max_theta |error of D_L| / max_theta |D_L|
//   bound      B_L * highest + kappa_L * mismatch, formed at each argument
//   ratio      integral / bound, formed at each argument
// and then, in 60 equal intervals, the largest relative error of an order, mismatch and E_L.
// References and sums use quadruple precision. The result depends only on the arguments.
#include "codes.hpp"

#include <functional>
#include <random>
#include <string>
#include <vector>

struct Way {
    std::string name;
    double low, high;
    std::function<void(int, double, const Q*, double*)> values;
    bool randomSigns = false;
};

struct Largest {
    double absolute = 0, relative = 0, highest = 0, mismatch = 0, integral = 0, at = 0, bound = 0,
           ratio = 0, logs = 0;
    long count = 0;
    std::vector<double> orderBins = std::vector<double>(60), mismatchBins = orderBins,
                        integralBins = orderBins;
};

int main(int argc, char** argv) {
    if (argc != 6) { std::puts("integral_error L COUNT LOW HIGH SEED"); return 1; }
    const int L = std::atoi(argv[1]);
    const long count = std::atol(argv[2]);
    const double low = std::atof(argv[3]), high = std::atof(argv[4]);
    std::mt19937_64 generator(1000 * L + std::atoi(argv[5]));
    std::uniform_real_distribution<double> uniform(0, 1);
    LoadCodes();

    const double inf = 1e300;
    std::vector<Way> ways = {
        {"libcint", 0, inf, [](int n, double x, const Q*, double* f) { Libcint(n, x, f); }},
        {"libcint-moved-limit", 0, inf,
         [](int n, double x, const Q*, double* f) { LibcintWithLimit(n, x, n + 0.5, f); }},
        {"libint2", 0, inf, [](int, double x, const Q*, double* f) { Libint2(x, f); }},
        {"boys-recurrence", 0, inf,
         [](int n, double x, const Q*, double* f) { boys::BoysAllOrders(n, x, f); }},
        {"boys-separate-fits", 0, kSeparateFitsEnd,
         [](int, double x, const Q*, double* f) { SeparateFits(x, f); }},
        {"boys-no-exponential", 31, inf,
         [](int n, double x, const Q*, double* f) {
             boys::BoysAllOrdersWithFarRepresentation<
                 boys::FarRepresentation::kAsymptoticRecurrence>(n, x, f);
         }},
        {"exact-rounded", 0, inf,
         [](int n, double, const Q* F, double* f) {
             for (int i = 0; i <= n; ++i) f[i] = double(F[i]);
         }},
        {"libcint-random-signs", 0, inf,
         [](int n, double x, const Q*, double* f) { Libcint(n, x, f); }, true},
    };
    std::vector<Largest> results(ways.size());

    const int K = L / 2, angles = 91;
    std::vector<Q> coefficient(K + 1), cosine(angles);
    for (int k = 0; k <= K; ++k) coefficient[k] = SumCoefficient(L, k);
    for (int i = 0; i < angles; ++i) cosine[i] = cosq(M_PI_2q * i / (angles - 1));
    std::vector<std::vector<Q>> weight(K + 1, std::vector<Q>(angles));

    Q leading = 1; // L! / (2L-1)!!, the inverse of the leading coefficient of P_L
    for (int i = 1; i <= L; ++i) leading *= Q(i) / (2 * i - 1);

    for (long sample = 0; sample < count; ++sample)
    {
        const double x = low + (high - low) * uniform(generator);
        Q F[33];
        Reference(x, F);
        for (int k = 0; k <= K; ++k)
            for (int i = 0; i < angles; ++i)
                weight[k][i] = coefficient[k] * PowerOf(sqrtq(Q(x)) * cosine[i], L - 2 * k);
        const auto largestSum = [&](const Q* f) {
            Q largest = 0;
            for (int i = 0; i < angles; ++i)
            {
                Q sum = 0;
                for (int k = 0; k <= K; ++k) sum += weight[k][i] * f[L - k];
                largest = fmaxq(largest, fabsq(sum));
            }
            return largest;
        };
        const Q exact = largestSum(F);
        Q terms = 0; // largest at theta = 0
        for (int k = 0; k <= K; ++k) terms += fabsq(weight[k][0]) * F[L - k];
        const double kappa = double(terms / exact);
        // the term n = L at theta = 0 is c_L F_L, and B_L = |c_L| F_L L! / ((2L-1)!! max|D_L|)
        const double B = double(fabsq(weight[0][0]) * F[L] * leading / exact);

        for (std::size_t w = 0; w < ways.size(); ++w)
        {
            if (x < ways[w].low || x >= ways[w].high) continue;
            double f[64];
            ways[w].values(L, x, F, f);
            Q e[33];
            for (int n = 0; n <= L; ++n)
            {
                e[n] = Q(f[n]) - F[n];
                if (ways[w].randomSigns && (generator() & 1)) e[n] = -e[n];
            }
            Largest& r = results[w];
            double relative = 0, mismatch = 0;
            for (int n = L - K; n <= L; ++n)
            {
                r.absolute = std::fmax(r.absolute, double(fabsq(e[n])));
                relative = std::fmax(relative, double(fabsq(e[n]) / F[n]));
                if (n > L - K)
                    mismatch = std::fmax(mismatch, double(fabsq(2 * Q(x) * e[n] - (2 * n - 1) * e[n - 1]) /
                                                          ((2 * n - 1) * F[n - 1])));
            }
            const double top = double(fabsq(e[L]) / F[L]);
            const double integral = double(largestSum(e) / exact);
            const double bound = B * top + kappa * mismatch;
            r.relative = std::fmax(r.relative, relative);
            r.highest = std::fmax(r.highest, top);
            r.mismatch = std::fmax(r.mismatch, mismatch);
            if (integral > r.integral) { r.integral = integral; r.at = x; }
            r.bound = std::fmax(r.bound, bound);
            if (bound > 0) r.ratio = std::fmax(r.ratio, integral / bound);
            const int bin = std::min(59, int((x - low) / (high - low) * 60));
            r.orderBins[bin] = std::fmax(r.orderBins[bin], relative);
            r.mismatchBins[bin] = std::fmax(r.mismatchBins[bin], mismatch);
            r.integralBins[bin] = std::fmax(r.integralBins[bin], integral);
            r.logs += std::log(integral + 1e-30);
            ++r.count;
        }
    }

    std::printf("L %d arguments %ld from %g to %g\n", L, count, low, high);
    for (std::size_t w = 0; w < ways.size(); ++w)
        if (const Largest& r = results[w]; r.count)
            std::printf("%s absolute %.3g relative %.3g highest %.3g mismatch %.3g integral %.3g at %.4f "
                        "typical %.3g bound %.3g ratio %.3f count %ld\n",
                        ways[w].name.c_str(), r.absolute, r.relative, r.highest, r.mismatch, r.integral,
                        r.at, std::exp(r.logs / r.count), r.bound, r.ratio, r.count);
    for (std::size_t w = 0; w < ways.size(); ++w)
        for (int b = 0; b < 60; ++b)
            if (results[w].integralBins[b] > 0)
                std::printf("bin %s %.4f %.3g %.3g %.3g\n", ways[w].name.c_str(), low + (b + 0.5) * (high - low) / 60,
                            results[w].orderBins[b], results[w].mismatchBins[b], results[w].integralBins[b]);
}
