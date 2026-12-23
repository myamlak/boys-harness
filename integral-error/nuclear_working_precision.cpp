// Electric field gradient integrals over two primitive shells of benzene, or their second derivatives with
// respect to the position of the nucleus, with every step in double or in single precision, by the usual
// Hermite recurrence and by the form without amplification.
//
//   nuclear_working_precision l DERIVATIVES COUNT SEED HIGH
//
// DERIVATIVES is 2 for the electric field gradient and 4 for its second derivatives. Takes COUNT random
// triples of two shells of angular momentum l and a nucleus with an argument up to HIGH, and prints the
// largest error relative to the largest integral of the triple and the geometric mean of these errors.
#include "hermite_forms.hpp"

// Removes the trace of the electric field gradient: values holds all derivatives of the given order of one
// integral.
template <class T>
void AppendTraceless(const std::vector<T> &values, int derivatives, std::vector<T> &out) {
    const auto at = [&](std::array<int, 4> axes) {
        int powers[3] = {0, 0, 0}, i = 0;
        for (int k = 0; k < derivatives; k++) {
            powers[axes[k]]++;
        }
        for (int t = 0; t < powers[0]; t++) {
            i += derivatives + 1 - t;
        }
        return values[i + powers[1]];
    };
    for (int a = 0; a < 3; a++) {
        for (int b = a; b < 3; b++) {
            for (int c = 0; c < (derivatives == 4 ? 3 : 1); c++) {
                for (int d = c; d < (derivatives == 4 ? 3 : 1); d++) {
                    T value = at({a, b, c, d});
                    if (a == b) {
                        value -= (at({0, 0, c, d}) + at({1, 1, c, d}) + at({2, 2, c, d})) / 3;
                    }
                    out.push_back(value);
                }
            }
        }
    }
}

// exact != nullptr: the given Boys function values, otherwise the exact ones rounded to T (code < 0) or those
// of libcint
template <class T>
std::vector<T> Integrals(const Sh &A, const Sh &B, const double *C, const Q *exact, int derivatives,
                         bool harm, int code) {
    const Pair<T> P = mk<T>(A, B);
    const int L = P.L + derivatives;
    T R[3], x = 0, F[33];
    for (int d = 0; d < 3; d++) {
        R[d] = P.P[d] - T(C[d]);
        x += R[d] * R[d];
    }
    x *= P.p;
    Q reference[33];
    double y[40];
    if (code < 0) {
        Reference(double(x), reference);
    } else {
        Libcint(L, double(x), y);
    }
    for (int n = 0; n <= L; n++) {
        F[n] = T(exact ? exact[n] : code < 0 ? reference[n] : Q(y[n]));
    }
    std::vector<T> H, out, values;
    if (harm) {
        harmonic<T>(F, L, P.p, R, H);
    } else {
        usual<T>(F, L, P.p, R, H);
    }
    const T pre = T(6.283185307179586477) / P.p;
    for (const auto &row : P.E) {
        values.clear();
        for (int t0 = 0; t0 <= derivatives; t0++) {
            for (int u0 = 0; t0 + u0 <= derivatives; u0++) {
                T sum = 0;
                int i = 0;
                for (int t = t0; t <= P.L + t0; t++) {
                    for (int u = u0; t - t0 + u - u0 <= P.L; u++) {
                        for (int w = 0; t - t0 + u - u0 + w <= P.L; w++) {
                            sum += row[i++] * H[(t * (L + 1) + u) * (L + 1) + w + derivatives - t0 - u0];
                        }
                    }
                }
                values.push_back(pre * sum);
            }
        }
        AppendTraceless(values, derivatives, out);
    }
    return out;
}

template <class T>
double LargestError(const std::vector<T> &values, const std::vector<Q> &exact) {
    Q error = 0, largest = 0;
    for (size_t i = 0; i < exact.size(); i++) {
        error = fmaxq(error, fabsq(Q(values[i]) - exact[i]));
        largest = fmaxq(largest, fabsq(exact[i]));
    }
    return double(error / largest);
}

int main(int c, char **v) {
    if (c != 6) {
        puts("nuclear_working_precision l DERIVATIVES COUNT SEED HIGH");
        return 1;
    }
    const int l = atoi(v[1]), derivatives = atoi(v[2]), count = atoi(v[3]);
    const double high = atof(v[5]);
    setup(2 * l + derivatives);
    LoadCodes();
    const std::vector<Sh> sh = Shells(l);
    std::mt19937_64 g(atoi(v[4]));
    const int kWays = 6;
    const char *names[kWays] = {"double usual rounded", "double harm rounded",  "double usual libcint",
                                "double harm libcint",  "single usual rounded", "single harm rounded"};
    double largest[kWays] = {0}, logs[kWays] = {0}, difference = 0;
    for (int n = 0; n < count;) {
        const Sh &A = sh[g() % sh.size()], &B = sh[g() % sh.size()];
        const Sh &nucleus = sh[g() % sh.size()];
        const Q p = Q(A.a) + B.a;
        Q x = 0;
        double overlap = 0;
        for (int d = 0; d < 3; d++) {
            const Q z = (Q(A.a) * A.R[d] + Q(B.a) * B.R[d]) / p - nucleus.R[d];
            x += z * z * p;
            overlap += A.a * B.a / double(p) * pow(A.R[d] - B.R[d], 2);
        }
        if (overlap > 20 || double(x) > high) {
            continue;
        }
        Q F[33];
        Reference(double(x), F);
        const Q dx = x - Q(double(x));
        for (int i = 0; i < 32; i++) {
            F[i] -= F[i + 1] * dx;
        }
        const std::vector<Q> exact = Integrals<Q>(A, B, nucleus.R, F, derivatives, false, -1);
        difference =
            fmax(difference, LargestError(Integrals<Q>(A, B, nucleus.R, F, derivatives, true, -1), exact));
        for (int k = 0; k < kWays; k++) {
            const int code = k == 2 || k == 3 ? 0 : -1;
            const double error =
                k < 4 ? LargestError(Integrals<double>(A, B, nucleus.R, nullptr, derivatives, k & 1, code),
                                     exact)
                      : LargestError(Integrals<float>(A, B, nucleus.R, nullptr, derivatives, k & 1, code),
                                     exact);
            largest[k] = fmax(largest[k], error);
            logs[k] += log(error + 1e-30);
        }
        n++;
    }
    printf("l=%d derivatives %d triples %d xmax %g identity %.1e\n", l, derivatives, count, high, difference);
    for (int k = 0; k < kWays; k++) {
        printf("  %d %-22s largest %.2e typical %.2e\n", l, names[k], largest[k], exp(logs[k] / count));
    }
}
