// Errors of electron repulsion integrals over four primitive shells of benzene that come from the Boys function alone.
//
//     electron_repulsion L COUNT SEED LOW HIGH
//
// takes COUNT random quartets of shells of angular momentum L whose argument x lies between LOW and HIGH. For every
// method it prints the largest absolute error and the largest error relative to the largest integral of the quartet.
// The line "amplification" has the largest value of max sum_n |a_n F_n| / max |sum_n a_n F_n|, where an integral is
// sum_n a_n F_n and both maxima run over the integrals of the quartet.
#include "gaussians.hpp"

int main(int argc, char** argv) {
    if (argc != 6)
    {
        std::puts("electron_repulsion L COUNT SEED LOW HIGH");
        return 1;
    }
    const int l = std::atoi(argv[1]), count = std::atoi(argv[2]), seed = std::atoi(argv[3]), L = 4 * l;
    const double low = std::atof(argv[4]), high = std::atof(argv[5]);
    MakeHarmonics(l);
    const std::vector<Shell> shells = BenzeneShells(l);
    std::vector<std::array<int, 3>> powers;
    for (int t = 0; t <= 2 * l; ++t)
        for (int u = 0; t + u <= 2 * l; ++u)
            for (int v = 0; t + u + v <= 2 * l; ++v) powers.push_back({t, u, v});
    std::mt19937_64 random(seed);
    const auto pick = [&] { return shells[random() % shells.size()]; };
    Statistics statistics;

    for (int done = 0; done < count;)
    {
        const Shell A = pick(), B = pick(), C = pick(), D = pick();
        const double p = A.a + B.a, q = C.a + D.a;
        double distance = 0;
        for (int d = 0; d < 3; ++d)
        {
            const double z = (A.a * A.R[d] + B.a * B.R[d]) / p - (C.a * C.R[d] + D.a * D.R[d]) / q;
            distance += z * z;
        }
        const double about = p * q / (p + q) * distance;
        const double exponent = A.a * B.a / p * (std::pow(A.R[0] - B.R[0], 2) + std::pow(A.R[1] - B.R[1], 2)) +
                                C.a * D.a / q * (std::pow(C.R[0] - D.R[0], 2) + std::pow(C.R[1] - D.R[1], 2));
        if (about < low || about > high || exponent > 20) continue; // exp(-exponent) is the size of the products

        const Pair bra = MakePair(A, B), ket = MakePair(C, D);
        const Real pp = Real(A.a) + B.a, qq = Real(C.a) + D.a, rho = pp * qq / (pp + qq);
        Real R[3], x = 0;
        for (int d = 0; d < 3; ++d)
        {
            R[d] = bra.P[d] - ket.P[d];
            x += R[d] * R[d];
        }
        const Real factor = 2 * std::pow(M_PIl, 2.5L) / (pp * qq * std::sqrt(pp + qq));
        const int terms = powers.size(), rows = bra.E.size(), columns = ket.E.size();

        Test(L, double(x * rho), statistics, [&](const Real* F) {
            V H;
            HermiteIntegrals(F, L, rho, R, H);
            const auto at = [&](int t, int u, int v) { return (t * (L + 1) + u) * (L + 1) + v; };
            V half(rows * terms, 0), all(rows * columns, 0);
            for (int i = 0; i < rows; ++i)
                for (int a = 0; a < terms; ++a)
                {
                    const Real e = bra.E[i][a];
                    if (e == 0) continue;
                    for (int b = 0; b < terms; ++b)
                        half[i * terms + b] += e * H[at(powers[a][0] + powers[b][0], powers[a][1] + powers[b][1],
                                                        powers[a][2] + powers[b][2])];
                }
            for (int j = 0; j < columns; ++j)
                for (int b = 0; b < terms; ++b)
                {
                    const bool odd = (powers[b][0] + powers[b][1] + powers[b][2]) & 1;
                    const Real e = (odd ? -factor : factor) * ket.E[j][b];
                    if (e == 0) continue;
                    for (int i = 0; i < rows; ++i) all[i * columns + j] += half[i * terms + b] * e;
                }
            return all;
        });
        ++done;
    }
    std::printf("electron repulsion, l %d, %d quartets, seed %d, x from %g to %g\n", l, count, seed, low, high);
    statistics.Print();
}
