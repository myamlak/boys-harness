// Errors of the second derivatives of electric field gradients that come from the Boys function alone, for two primitive
// shells of benzene and one of its nuclei.
//
//     field_gradients L COUNT SEED LOW HIGH
//
// takes COUNT random combinations of two shells of angular momentum L and a nucleus whose argument x lies between LOW
// and HIGH. The electric field gradient is the traceless tensor of the second derivatives of the electrostatic potential
// at the nucleus. Its second derivatives are taken with respect to the position of the nucleus. The output is that of
// electron_repulsion.cpp.
#include "gaussians.hpp"

// The second derivatives of the field gradient, from the fourth derivatives of the potential. The components
// of the field gradient are the second derivatives ab without their trace, and each has the six second
// derivatives cd.
static V FieldGradientDerivatives(const V& fourth) {
    const int kComponents = 15;
    const auto index = [](std::array<int, 4> axes) { // position of a fourth derivative in the loops of main
        int powers[3] = {0, 0, 0}, i = 0;
        for (int axis : axes) {
            ++powers[axis];
        }
        for (int t = 0; t < powers[0]; ++t) {
            i += 5 - t;
        }
        return i + powers[1];
    };
    V out;
    for (size_t i = 0; i < fourth.size(); i += kComponents) {
        for (int a = 0; a < 3; ++a) {
            for (int b = a; b < 3; ++b) {
                for (int c = 0; c < 3; ++c) {
                    for (int d = c; d < 3; ++d) {
                        Real value = fourth[i + index({a, b, c, d})];
                        if (a == b) {
                            for (int e = 0; e < 3; ++e) {
                                value -= fourth[i + index({e, e, c, d})] / 3;
                            }
                        }
                        out.push_back(value);
                    }
                }
            }
        }
    }
    return out;
}

int main(int argc, char** argv) {
    if (argc != 6)
    {
        std::puts("field_gradients L COUNT SEED LOW HIGH");
        return 1;
    }
    constexpr int kDerivatives = 4;
    const int l = std::atoi(argv[1]), count = std::atoi(argv[2]), seed = std::atoi(argv[3]), L = 2 * l + kDerivatives;
    const double low = std::atof(argv[4]), high = std::atof(argv[5]);
    MakeHarmonics(l);
    const std::vector<Shell> shells = BenzeneShells(l);
    std::vector<std::array<double, 3>> nuclei;
    for (double radius : {1.391 / 0.529177210903, 2.471 / 0.529177210903})
        for (int i = 0; i < 6; ++i)
            nuclei.push_back({radius * std::cos(i * M_PI / 3), radius * std::sin(i * M_PI / 3), 0});
    std::mt19937_64 random(seed);
    Statistics statistics;

    for (int done = 0; done < count;)
    {
        const Shell A = shells[random() % shells.size()], B = shells[random() % shells.size()];
        const auto nucleus = nuclei[random() % nuclei.size()];
        const double p = A.a + B.a;
        double distance = 0;
        for (int d = 0; d < 3; ++d) distance += std::pow((A.a * A.R[d] + B.a * B.R[d]) / p - nucleus[d], 2);
        const double exponent = A.a * B.a / p * (std::pow(A.R[0] - B.R[0], 2) + std::pow(A.R[1] - B.R[1], 2));
        if (p * distance < low || p * distance > high || exponent > 20) continue; // exp(-exponent): size of the product

        const Pair pair = MakePair(A, B);
        const Real alpha = Real(A.a) + B.a, factor = 2 * M_PIl / alpha;
        Real R[3], x = 0;
        for (int d = 0; d < 3; ++d)
        {
            R[d] = pair.P[d] - nucleus[d];
            x += R[d] * R[d];
        }

        Test(L, double(x * alpha), statistics, [&](const Real* F) {
            V H, fourth;
            HermiteIntegrals(F, L, alpha, R, H);
            const auto at = [&](int t, int u, int v) { return (t * (L + 1) + u) * (L + 1) + v; };
            for (const V& row : pair.E)
                for (int t0 = 0; t0 <= kDerivatives; ++t0)
                    for (int u0 = 0; t0 + u0 <= kDerivatives; ++u0)
                    {
                        const int v0 = kDerivatives - t0 - u0;
                        Real sum = 0;
                        int i = 0;
                        for (int t = 0; t <= pair.L; ++t)
                            for (int u = 0; t + u <= pair.L; ++u)
                                for (int v = 0; t + u + v <= pair.L; ++v) sum += row[i++] * H[at(t + t0, u + u0, v + v0)];
                        fourth.push_back(factor * sum);
                    }
            return FieldGradientDerivatives(fourth);
        });
        ++done;
    }
    std::printf("second derivatives of field gradients, l %d, %d combinations, seed %d, x from %g to %g\n", l, count, seed,
                low, high);
    statistics.Print();
}
