// Relative error of the default far arm (bare asymptotic ladder) and the corrected seed
// against the committed far grid tests/data/boys_far_gate_reference.csv (25 digits), v5.4.0.
#include <boys/boys.hpp>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <map>
#include <string>
#include <vector>
using namespace boys;
int main(int argc, char** argv) {
    FILE* f = std::fopen(argv[1], "r"); char line[4096]; std::fgets(line, sizeof line, f);
    struct Acc { long cells=0, normal=0, gt1e13=0, gt1e6=0, gt1pc=0, gt10pc=0, gt100pc=0; double worst=0, wx=0; double maxx_gt1pc=0; double cworst=0, cwx=0; double absratio=0; };
    std::map<int, Acc> acc;
    while (std::fgets(line, sizeof line, f)) {
        int n = std::atoi(std::strtok(line, ","));
        double x = std::strtod(std::strtok(nullptr, ","), nullptr);
        long double ref = std::strtold(std::strtok(nullptr, ","), nullptr);
        if (!(x > 31.0)) continue;
        double out[33], cor[33], f0[1];
        BoysAllOrders(n, x, out);
        BoysAllOrdersWithFarRepresentation<FarRepresentation::kCorrectedSeed>(n, x, cor);
        Acc& a = acc[n]; a.cells++;
        if (ref < 2.2250738585072014e-308L) continue;
        a.normal++;
        long double rel = std::fabs((long double)out[n] - ref) / ref;
        long double crel = std::fabs((long double)cor[n] - ref) / ref;
        if (std::getenv("DUMP") && rel > 0.01L) std::fprintf(stderr, "%d %.17g %.6Lg %.17g\n", n, x, rel, out[n]);
        if (rel > 1e-13L) a.gt1e13++; if (rel > 1e-6L) a.gt1e6++; if (rel > 1e-2L) { a.gt1pc++; if (x > a.maxx_gt1pc) a.maxx_gt1pc = x; }
        if (rel > 0.1L) a.gt10pc++; if (rel > 1.0L) a.gt100pc++;
        if (rel > a.worst) { a.worst = (double)rel; a.wx = x; }
        if (crel > a.cworst) { a.cworst = (double)crel; a.cwx = x; }
    }
    long tot=0, t13=0, t6=0, t1=0, t10=0, t100=0;
    std::printf("n cells normal  rel>1e-13 rel>1e-6 rel>1%% rel>10%% rel>100%%  worst_rel(at x)   largest x with rel>1%%   corrected worst_rel(at x)\n");
    for (auto& [n, a] : acc) {
        std::printf("%2d %5ld %5ld %6ld %6ld %6ld %6ld %6ld  %.4g (%.6g)  %.6g  %.3g (%.6g)\n", n, a.cells, a.normal, a.gt1e13, a.gt1e6, a.gt1pc, a.gt10pc, a.gt100pc, a.worst, a.wx, a.maxx_gt1pc, a.cworst, a.cwx);
        tot+=a.normal; t13+=a.gt1e13; t6+=a.gt1e6; t1+=a.gt1pc; t10+=a.gt10pc; t100+=a.gt100pc;
    }
    std::printf("all orders: normal-reference cells above 31: %ld; rel>1e-13: %ld; >1e-6: %ld; >1%%: %ld; >10%%: %ld; >100%%: %ld\n", tot, t13, t6, t1, t10, t100);
}
