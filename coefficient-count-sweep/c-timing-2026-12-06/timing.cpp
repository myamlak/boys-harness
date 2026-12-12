// Paper C's evaluation-time check: the stored fit of each case, evaluated in
// binary64 by the form its family's count scores it in, at the same nodes.
//
// Chebyshev: the split Clenshaw, operation for operation with the generator's
// clenshaw_split_double. Rational: monomial Horner of P and of Q (q1..qk, the
// normalisation added back by the final step), one division, with the fused
// multiply-add route both scorings carry.
//
// Build: cl /nologo /O2 /fp:precise /arch:AVX2 /std:c++17 timing.cpp
// Run:   timing.exe > results.txt

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "cases.inc"

namespace {

inline double MulAdd(double a, double b, double c) { return std::fma(a, b, c); }

double Horner(const std::vector<double>& cs, double t) {
    double acc = cs.back();
    for (std::size_t i = cs.size() - 1; i-- > 0;) {
        acc = MulAdd(acc, t, cs[i]);
    }
    return acc;
}

double RatEval(const std::vector<double>& p, const std::vector<double>& q, double t) {
    const double num = Horner(p, t);
    double den = Horner(q, t);
    den = MulAdd(den, t, 1.0);
    return num / den;
}

double ChebSplit(const std::vector<double>& cs, double t) {
    const int deg = static_cast<int>(cs.size()) - 1;
    if (deg == 0) {
        return cs[0];
    }
    if (deg == 1) {
        return MulAdd(t, cs[1], cs[0]);
    }
    const double v = MulAdd(2.0, t * t, -1.0);
    const double two_v = v + v;
    if (deg == 2) {
        return MulAdd(t, cs[1], MulAdd(v, cs[2], cs[0]));
    }
    const int m = deg / 2;
    double b1 = cs[2 * m];
    double b2 = 0.0;
    for (int k = m - 1; k > 0; --k) {
        const double b0 = MulAdd(two_v, b1, cs[2 * k] - b2);
        b2 = b1;
        b1 = b0;
    }
    const double even = MulAdd(v, b1, cs[0] - b2);
    const int mo = (deg + 1) / 2;
    double o1 = cs[2 * mo - 1];
    double o2 = 0.0;
    for (int k = mo - 2; k > 0; --k) {
        const double o0 = MulAdd(two_v, o1, cs[2 * k + 1] - o2);
        o2 = o1;
        o1 = o0;
    }
    const double odd = MulAdd(two_v - 1.0, o1, cs[1] - o2);
    return MulAdd(t, odd, even);
}

volatile double g_sink = 0.0;

double Median(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

} // namespace

int main() {
    const std::vector<CaseData> cases = Cases();
    const int kPasses = 5;
    const std::size_t kTargetArgs = std::size_t(1) << 20;

    std::printf("Paper C evaluation-time check\n");
    std::printf("  each case: the counted fit's arrays, evaluated at the case's 2,001 nodes\n\n");
    std::printf("%-10s %-46s %5s %5s %11s %11s %11s %11s\n", "case", "cell", "cheb", "rat",
                "cheb rel", "cheb abs", "rat rel", "rat abs");

    bool ok = true;
    for (const CaseData& c : cases) {
        double cheb_rel = 0.0, cheb_abs = 0.0, rat_rel = 0.0, rat_abs = 0.0;
        for (std::size_t i = 0; i < c.t.size(); ++i) {
            const double ref = c.ref[i];
            const double ce = std::abs(ChebSplit(c.cheb, c.t[i]) - ref);
            const double re = std::abs(RatEval(c.p, c.q, c.t[i]) - ref);
            cheb_abs = std::max(cheb_abs, ce);
            rat_abs = std::max(rat_abs, re);
            cheb_rel = std::max(cheb_rel, ce / std::abs(ref));
            rat_rel = std::max(rat_rel, re / std::abs(ref));
        }
        std::printf("%-10s %-46s %5zu %5zu %11.3e %11.3e %11.3e %11.3e\n",
                    c.name.c_str(), c.cell.c_str(),
                    c.cheb.size(), c.p.size() + c.q.size(),
                    cheb_rel, cheb_abs, rat_rel, rat_abs);
        const double cheb_err = c.absolute ? cheb_abs : cheb_rel;
        const double rat_err = c.absolute ? rat_abs : rat_rel;
        if (!(cheb_err <= c.target) || !(rat_err <= c.target)) {
            ok = false;
            std::printf("  MISS: cheb %.3e rat %.3e target %.3e\n", cheb_err, rat_err, c.target);
        }
    }
    if (!ok) {
        std::printf("a fit does not meet its requirement; no timing run\n");
        return 1;
    }

    std::printf("\ntiming, ns per argument (median of %d passes; %zu arguments per pass;\n"
                "the x -> t map is a common step and is excluded)\n",
                kPasses, kTargetArgs);
    std::printf("%-10s %6s %6s %14s %14s %10s\n", "case", "cheb", "rat",
                "cheb ns", "rat ns", "rat/cheb");

    for (const CaseData& c : cases) {
        std::vector<double> args;
        args.reserve(kTargetArgs);
        while (args.size() < kTargetArgs) {
            for (double t : c.t) {
                if (args.size() == kTargetArgs) {
                    break;
                }
                args.push_back(t);
            }
        }

        // Warm-up: one pass of each form over the whole array.
        double warm = 0.0;
        for (double t : args) {
            warm += ChebSplit(c.cheb, t);
        }
        for (double t : args) {
            warm += RatEval(c.p, c.q, t);
        }
        g_sink = warm;

        std::vector<double> cheb_ns, rat_ns;
        double checksum = 0.0;
        for (int pass = 0; pass < kPasses; ++pass) {
            auto one = [&](bool cheb) {
                double acc = 0.0;
                const auto start = std::chrono::steady_clock::now();
                if (cheb) {
                    for (double t : args) {
                        acc += ChebSplit(c.cheb, t);
                    }
                } else {
                    for (double t : args) {
                        acc += RatEval(c.p, c.q, t);
                    }
                }
                const auto stop = std::chrono::steady_clock::now();
                const double ns = std::chrono::duration<double, std::nano>(stop - start).count() /
                                  static_cast<double>(args.size());
                checksum += acc;
                return ns;
            };
            cheb_ns.push_back(one(true));
            rat_ns.push_back(one(false));
        }
        g_sink = checksum;
        const double cheb_med = Median(cheb_ns);
        const double rat_med = Median(rat_ns);
        std::printf("%-10s %6zu %6zu %14.3f %14.3f %10.3f\n", c.name.c_str(),
                    c.cheb.size(), c.p.size() + c.q.size(), cheb_med, rat_med, rat_med / cheb_med);
        std::printf("  passes cheb:");
        for (double v : cheb_ns) {
            std::printf(" %.2f", v);
        }
        std::printf("  rat:");
        for (double v : rat_ns) {
            std::printf(" %.2f", v);
        }
        std::printf("  checksum %.17g\n", checksum);
    }
    std::printf("\nchecksum-sink %.17g\n", static_cast<double>(g_sink));
    return 0;
}
