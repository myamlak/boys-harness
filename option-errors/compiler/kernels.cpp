// Kernels compiled with every combination of the optimisation flags.
#include <cstddef>
#include <qd/dd_real.h>
extern "C" {
// Kahan's compensated sum.
void kahan(const double* a, const double*, std::size_t n, double* o) {
    double s = 0, c = 0;
    for (std::size_t i = 0; i < n; ++i) { double y = a[i] - c, t = s + y; c = (t - s) - y; s = t; }
    o[0] = s; o[1] = 0;
}
// The double-double arithmetic of the QD library.
static void put(const dd_real& r, double* o) { o[0] = r.x[0]; o[1] = r.x[1]; }
void dd_sum(const double* a, const double*, std::size_t n, double* o) { dd_real s = 0.0; for (std::size_t i = 0; i < n; ++i) s += dd_real(a[i]); put(s, o); }
void dd_dot(const double* a, const double* b, std::size_t n, double* o) { dd_real s = 0.0; for (std::size_t i = 0; i < n; ++i) s += dd_real(a[i]) * dd_real(b[i]); put(s, o); }
void dd_sqrtsum(const double* a, const double*, std::size_t, double* o) { dd_real s = 0.0; for (int i = 0; i < 100; ++i) s += sqrt(dd_real(a[i])); put(s, o); }
void dd_expsum(const double*, const double* b, std::size_t, double* o) { dd_real s = 0.0; for (int i = 0; i < 100; ++i) s += exp(dd_real(b[i])); put(s, o); }
}
