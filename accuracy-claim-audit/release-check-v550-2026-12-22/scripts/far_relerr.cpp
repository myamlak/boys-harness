// Relative error of the default far arm (corrected seed at v5.5.0), the named bare
// asymptotic ladder and the named corrected seed against the committed far grid
// tests/data/boys_far_gate_reference.csv (25 digits), v5.5.0.
#include <boys/boys.hpp>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>

using namespace boys;

struct Acc {
    long cells = 0, normal = 0, equal_default_named_corrected = 0;
    long d_gt1e13 = 0, d_gt1e6 = 0, d_gt1pc = 0, d_gt10pc = 0, d_gt100pc = 0;
    long a_gt1e13 = 0, a_gt1e6 = 0, a_gt1pc = 0, a_gt10pc = 0, a_gt100pc = 0;
    double dworst = 0, dwx = 0, aworst = 0, awx = 0, cworst = 0, cwx = 0;
};

int main(int argc, char** argv) {
    FILE* f = std::fopen(argv[1], "r");
    if (!f) { std::perror("open"); return 2; }
    char line[4096];
    if (!std::fgets(line, sizeof line, f)) return 2;
    std::map<int, Acc> acc;
    while (std::fgets(line, sizeof line, f)) {
        int n = std::atoi(std::strtok(line, ","));
        double x = std::strtod(std::strtok(nullptr, ","), nullptr);
        long double ref = std::strtold(std::strtok(nullptr, ","), nullptr);
        if (!(x > 31.0)) continue;
        double out[33], bare[33], cor[33];
        BoysAllOrders(n, x, out);
        BoysAllOrdersWithFarRepresentation<FarRepresentation::kAsymptoticRecurrence>(n, x, bare);
        BoysAllOrdersWithFarRepresentation<FarRepresentation::kCorrectedSeed>(n, x, cor);
        Acc& a = acc[n];
        a.cells++;
        if (std::memcmp(&out[n], &cor[n], sizeof(double)) == 0) a.equal_default_named_corrected++;
        if (ref < 2.2250738585072014e-308L) continue;
        a.normal++;
        long double drel = std::fabs((long double)out[n] - ref) / ref;
        long double arel = std::fabs((long double)bare[n] - ref) / ref;
        long double crel = std::fabs((long double)cor[n] - ref) / ref;
        if (drel > 1e-13L) a.d_gt1e13++;
        if (drel > 1e-6L) a.d_gt1e6++;
        if (drel > 1e-2L) a.d_gt1pc++;
        if (drel > 0.1L) a.d_gt10pc++;
        if (drel > 1.0L) a.d_gt100pc++;
        if (arel > 1e-13L) a.a_gt1e13++;
        if (arel > 1e-6L) a.a_gt1e6++;
        if (arel > 1e-2L) a.a_gt1pc++;
        if (arel > 0.1L) a.a_gt10pc++;
        if (arel > 1.0L) a.a_gt100pc++;
        if ((double)drel > a.dworst) { a.dworst = (double)drel; a.dwx = x; }
        if ((double)arel > a.aworst) { a.aworst = (double)arel; a.awx = x; }
        if ((double)crel > a.cworst) { a.cworst = (double)crel; a.cwx = x; }
    }
    long tot = 0, td13 = 0, td6 = 0, td1 = 0, td10 = 0, td100 = 0;
    long ta13 = 0, ta6 = 0, ta1 = 0, ta10 = 0, ta100 = 0, eq = 0;
    std::printf("n cells normal equal_def_named_corr | default(corr): >1e-13 >1e-6 >1%% >10%% >100%% worst(at x) | bare(named): >1e-13 >1e-6 >1%% >10%% >100%% worst(at x) | corrected(named) worst(at x)\n");
    for (auto& [n, a] : acc) {
        std::printf("%2d %5ld %5ld %5ld | %5ld %5ld %5ld %5ld %5ld %.4g (%.6g) | %5ld %5ld %5ld %5ld %5ld %.4g (%.6g) | %.4g (%.6g)\n",
                    n, a.cells, a.normal, a.equal_default_named_corrected,
                    a.d_gt1e13, a.d_gt1e6, a.d_gt1pc, a.d_gt10pc, a.d_gt100pc, a.dworst, a.dwx,
                    a.a_gt1e13, a.a_gt1e6, a.a_gt1pc, a.a_gt10pc, a.a_gt100pc, a.aworst, a.awx,
                    a.cworst, a.cwx);
        tot += a.normal; eq += a.equal_default_named_corrected;
        td13 += a.d_gt1e13; td6 += a.d_gt1e6; td1 += a.d_gt1pc; td10 += a.d_gt10pc; td100 += a.d_gt100pc;
        ta13 += a.a_gt1e13; ta6 += a.a_gt1e6; ta1 += a.a_gt1pc; ta10 += a.a_gt10pc; ta100 += a.a_gt100pc;
    }
    std::printf("all orders: normal-reference cells above 31: %ld; default==named corrected bits: %ld\n", tot, eq);
    std::printf("default(corrected seed): rel>1e-13: %ld; >1e-6: %ld; >1%%: %ld; >10%%: %ld; >100%%: %ld\n", td13, td6, td1, td10, td100);
    std::printf("bare asymptotic ladder:   rel>1e-13: %ld; >1e-6: %ld; >1%%: %ld; >10%%: %ld; >100%%: %ld\n", ta13, ta6, ta1, ta10, ta100);
    return 0;
}
