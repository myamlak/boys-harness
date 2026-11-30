// Which region-A body answers the narrow policy's tabulated band?
#include "boys/boys_all.hpp"

#include "boys/backend.hpp"
#include "boys/boys.hpp"
#include "boys/policy.hpp"

#include <cstdio>

using namespace boys;

template <EvalScheme kScheme, FitGranularity kGranularity>
void Probe(const char* label)
{
    using P = SeamPolicy<FitRoute::kChebyshev,
                         kScheme,
                         BoysBudget::kFloat,
                         PackAxis::kArguments,
                         kGranularity,
                         DivisionForm::kExactDivision,
                         RegionBExp::kAccurate>;
    double out[33];
    BoysAllOrders<P>(32, 0.7, out);
    std::printf("%-24s out[10]=%.17g out[32]=%.17g\n", label, out[10], out[32]);
}

int main()
{
    Probe<EvalScheme::kSplitClenshaw, FitGranularity::kNarrow>("narrow split x=0.7");
    Probe<EvalScheme::kHorner, FitGranularity::kNarrow>("narrow horner x=0.7");
    Probe<EvalScheme::kSplitClenshaw, FitGranularity::kCoarsest>("shipped split x=0.7");
    return 0;
}
