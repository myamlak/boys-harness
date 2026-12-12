#include <boys/boys_span.hpp>
#include <array>
#include <cstdio>
int main(){
std::printf("%.17g\n", boys::BoysSingle(3,1.25));
std::array<double, boys::kMaxBoysOrder + 1> f{};
boys::BoysAllOrders(6,3.5,f);
std::printf("%.17g %.17g\n", f[0], f[6]);
}
