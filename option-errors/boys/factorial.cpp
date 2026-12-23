// All 144 settings of the boys library: errors of every order 0..32 over a list of arguments.
#include <boys/boys_all.hpp>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace boys;
static std::vector<double> X;
template <int R, int S, int P, int G, int D, int E>
void one(FILE* f, FILE* g) {
    using Pol = SeamPolicy<static_cast<FitRoute>(R), static_cast<EvalScheme>(S), BoysBudget::kFloat, static_cast<PackAxis>(P),
                           static_cast<FitGranularity>(G), static_cast<DivisionForm>(D), static_cast<RegionBExp>(E)>;
    double o[33]; float q[33];
    for (double x : X) {
        BoysAllOrders<Pol>(32, x, o); std::fwrite(o, 8, 33, f);
        BoysAllOrdersF32<Pol>(32, static_cast<float>(x), q); std::fwrite(q, 4, 33, g);
    }
}
template <int R, int S, int P, int G, int D> void e(FILE* f, FILE* g) { one<R, S, P, G, D, 0>(f, g); one<R, S, P, G, D, 1>(f, g); }
template <int R, int S, int P, int G> void d(FILE* f, FILE* g) { e<R, S, P, G, 0>(f, g); e<R, S, P, G, 1>(f, g); e<R, S, P, G, 2>(f, g); }
template <int R, int S, int P> void c(FILE* f, FILE* g) { d<R, S, P, 0>(f, g); d<R, S, P, 1>(f, g); d<R, S, P, 2>(f, g); }
template <int R, int S> void b(FILE* f, FILE* g) { c<R, S, 0>(f, g); c<R, S, 1>(f, g); }
int main(int, char** v) {
    FILE* h = std::fopen(v[1], "rb"); double x; while (std::fread(&x, 8, 1, h) == 1) X.push_back(x);
    FILE* f = std::fopen(v[2], "wb"); FILE* g = std::fopen(v[3], "wb");
    b<0, 0>(f, g); b<0, 1>(f, g); b<1, 0>(f, g); b<1, 1>(f, g);
}
