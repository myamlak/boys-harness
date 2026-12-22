// Worst absolute error and F0-scaled ratio of BoysAllOrders and BoysAllN at v5.5.0 on the committed
// gate grid (normal-reference cells) and on the 45-digit grid; the libint2 table's Boys rows.
#include <boys/boys.hpp>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <vector>
using namespace boys;
struct Cell { int n; double x; long double ref; };
static std::vector<Cell> Load(const char* p, int ncol_ref) {
    std::vector<Cell> v; FILE* f = std::fopen(p, "r"); char line[8192];
    if (!std::fgets(line, sizeof line, f)) return v;
    while (std::fgets(line, sizeof line, f)) {
        char* t = std::strtok(line, ","); int n = std::atoi(t);
        double x = std::strtod(std::strtok(nullptr, ","), nullptr);
        long double r = std::strtold(std::strtok(nullptr, ","), nullptr);
        v.push_back({n, x, r});
    }
    return v;
}
int main(int argc, char** argv) {
    for (int g = 1; g < argc; ++g) {
        auto cells = Load(argv[g], 2);
        std::map<double, long double> f0;
        for (auto& c : cells) if (c.n == 0) f0[c.x] = c.ref;
        double worst = 0, wr = 0, wx = 0, rx = 0; int wn = 0, rn = 0; long cnt = 0, bad = 0, ident = 0;
        for (auto& c : cells) {
            if (c.ref < 2.2250738585072014e-308L) continue;
            double a[33], b[33]; BoysAllOrders(c.n, c.x, a); BoysAllN(c.n, &c.x, b, 1);
            if (std::memcmp(&a[c.n], &b[c.n], 8) == 0) ident++;
            long double err = std::fabs((long double)a[c.n] - c.ref);
            long double bound = 1e-13L * f0[c.x];
            ++cnt; if (err > bound) ++bad;
            if ((double)err > worst) { worst = (double)err; wn = c.n; wx = c.x; }
            if ((double)(err / bound) > wr) { wr = (double)(err / bound); rn = c.n; rx = c.x; }
        }
        std::printf("%s: normal-ref cells %ld, over 1e-13 F0: %ld, worst abs %.4g at (n=%d, x=%.17g), worst ratio %.4f at (n=%d, x=%.17g), BoysAllN bit-identical %ld\n",
                    argv[g], cnt, bad, worst, wn, wx, wr, rn, rx, ident);
    }
}
