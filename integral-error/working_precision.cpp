// Table "single and double precision": both forms of the derivative D_L of F_0(alpha r^2), with every
// step in single or in double precision, starting from the exact F_n rounded to that precision.
//
//   working_precision L COUNT
//
// draws COUNT random arguments between 0.001 and 60 and prints the largest error E_L of each form,
// the largest amplification factor kappa_L found, and the same ratio for the form without
// amplification.
#include "codes.hpp"

#include <random>

inline Q Exp(Q v) { return expq(v); }
inline double Exp(double v) { return std::exp(v); }
inline float Exp(float v) { return std::exp(v); }
inline Q Sqrt(Q v) { return sqrtq(v); }
inline double Sqrt(double v) { return std::sqrt(v); }
inline float Sqrt(float v) { return std::sqrt(v); }

// The usual sum over the orders L/2..L. sizes receives the sum of the absolute terms.
template <class T>
T UsualSum(const T* F, int L, T x, T cosine, T* sizes = nullptr) {
    const T z = Sqrt(x) * cosine;
    T sum = 0;
    for (int k = 0; 2 * k <= L; ++k)
    {
        T power = 1;
        for (int i = 0; i < L - 2 * k; ++i) power *= z;
        const T term = T(SumCoefficient(L, k)) * power * F[L - k];
        sum += term;
        if (sizes) *sizes += term < 0 ? -term : term;
    }
    return sum;
}

// The form with Legendre polynomials: needs F_L and exp(-x) only.
template <class T>
T LegendreForm(T highest, int L, T x, T cosine, T* sizes = nullptr) {
    T P[34];
    P[0] = 1;
    P[1] = cosine;
    for (int n = 1; n < L; ++n) P[n + 1] = (T(2 * n + 1) * cosine * P[n] - T(n) * P[n - 1]) / T(n + 1);
    const T root = Sqrt(x), e = Exp(-x);
    T sum = 0;
    for (int j = 0; 2 * j <= L; ++j)
    {
        const int l = L - 2 * j;
        T b = T(2 * L - 4 * j + 1); // coefficient of P_l in cos^L
        for (int i = 2; i <= L; ++i) b *= T(i);
        for (int i = 1; i <= j; ++i) b /= T(2 * i);
        for (int i = 2 * L - 2 * j + 1; i > 1; i -= 2) b /= T(i);
        T power = 1;
        for (int i = 0; i < l; ++i) power *= T(-2) * root;
        T term;
        if (j == 0)
            term = b * power * highest * P[L];
        else
        {
            T factor = -2;
            for (int i = 1; i < j; ++i) factor *= T(-4 * i);
            const T a = T(l) + T(0.5); // Laguerre polynomial of degree j-1 and index l+1/2
            T before = 0, laguerre = 1;
            for (int n = 0; n < j - 1; ++n)
            {
                const T next = ((T(2 * n + 1) + a - x) * laguerre - (T(n) + a) * before) / T(n + 1);
                before = laguerre;
                laguerre = next;
            }
            term = b * factor * power * e * laguerre * P[l];
        }
        sum += term;
        if (sizes) *sizes += term < 0 ? -term : term;
    }
    return sum;
}

int main(int count, char** value) {
    if (count != 3)
    {
        std::puts("working_precision L COUNT");
        return 1;
    }
    const int L = std::atoi(value[1]), arguments = std::atoi(value[2]);
    std::mt19937_64 random(7 + L);
    std::uniform_real_distribution<double> uniform(0, 1);
    const char* name[4] = {"single usual", "single legendre", "double usual", "double legendre"};
    double worst[4] = {}, kappa = 0, ratio = 0, agreement = 0;
    for (int n = 0; n < arguments; ++n)
    {
        const float x = float(0.001 + (60 - 0.001) * uniform(random));
        Q F[33];
        Reference(x, F);
        double inDouble[33];
        float inSingle[33];
        for (int i = 0; i <= L; ++i) { inDouble[i] = double(F[i]); inSingle[i] = float(F[i]); }
        Q largest = 0, error[4] = {}, sizesUsual = 0, sizesLegendre = 0;
        for (int i = 0; i <= 90; ++i)
        {
            const float cosine = i == 90 ? 0.0f : float(std::cos(M_PI_2 * i / 90));
            Q usual = 0, legendre = 0;
            const Q exact = UsualSum<Q>(F, L, x, cosine, &usual);
            const Q same = LegendreForm<Q>(F[L], L, x, cosine, &legendre);
            agreement = std::max(agreement, double(fabsq(same - exact) / (usual + 1e-300Q)));
            largest = fmaxq(largest, fabsq(exact));
            sizesUsual = fmaxq(sizesUsual, usual);
            sizesLegendre = fmaxq(sizesLegendre, legendre);
            const Q result[4] = {UsualSum<float>(inSingle, L, x, cosine),
                                 LegendreForm<float>(inSingle[L], L, x, cosine),
                                 UsualSum<double>(inDouble, L, x, cosine),
                                 LegendreForm<double>(inDouble[L], L, x, cosine)};
            for (int k = 0; k < 4; ++k) error[k] = fmaxq(error[k], fabsq(result[k] - exact));
        }
        kappa = std::max(kappa, double(sizesUsual / largest));
        ratio = std::max(ratio, double(sizesLegendre / largest));
        for (int k = 0; k < 4; ++k) worst[k] = std::max(worst[k], double(error[k] / largest));
    }
    std::printf("L %d arguments %d agreement %.1e kappa %.4g ratio %.3g\n", L, arguments, agreement, kappa, ratio);
    for (int k = 0; k < 4; ++k) std::printf("%s %.2e\n", name[k], worst[k]);
}
