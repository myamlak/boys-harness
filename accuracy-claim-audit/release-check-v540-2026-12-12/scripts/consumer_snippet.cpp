#include <boys/boys_span.hpp>
#include <boys/accuracy.hpp>
#include <array>
#include <cstdio>
int main(){
std::array<double, boys::kMaxBoysOrder + 1> f{};
boys::BoysAllOrders(32, 31.5, f);
auto bound = boys::DefaultGuarantee<boys::Precision::kFp64, boys::Shape::kAllOrders>(32, 31.5);
std::printf("%.17g %.17g\n", f[32], (double)bound.value);
}
