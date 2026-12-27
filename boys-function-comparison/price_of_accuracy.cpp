// Measures what the accuracy of the default of boys costs, with the calls of a molecule:
//
//     price_of_accuracy QUARTETS COLLECTED SECONDS
//
// The two files come from tools/molecule_calls.py, the second one with --together 64. The output has the shortest
// time and the median for one argument in nanoseconds. "one" computes one argument after the other, "many" those of a
// call together.

#include "fewer_corrections.hpp"
#include "rough.hpp"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <random>
#include <string>
#include <utility>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;

struct Calls {
    std::vector<double> x;
    std::vector<std::pair<std::size_t, int>> parts; // where each call ends in x, and its highest order
};

Calls Read(const char* path) {
    Calls calls;
    std::ifstream file(path);
    int highest = -1;

    for (std::string line; std::getline(file, line);)
    {
        int n = 0;
        double x = 0.0;

        if (std::sscanf(line.c_str(), "%d %lf", &n, &x) == 2)
        {
            highest = n;
            calls.x.push_back(x);
        } else if (highest >= 0)
        {
            calls.parts.push_back({calls.x.size(), highest});
            highest = -1;
        }
    }

    if (highest >= 0)
    {
        calls.parts.push_back({calls.x.size(), highest});
    }

    return calls;
}

struct Timed {
    std::string name;
    std::function<void()> run;
    std::size_t count;
    std::vector<double> times;
};

template <typename Method>
void Add(const char* name, const Calls& quartets, const Calls& collected, double* out, std::vector<Timed>& all) {
    all.push_back({std::string(name) + ", one",
                   [&quartets, out] {
                       std::size_t i = 0;

                       for (const auto& [end, highest] : quartets.parts)
                       {
                           for (std::size_t at = 0; i < end; ++i, at += highest + 1)
                           {
                               boys::AllOrders<Method>(highest, quartets.x[i], out + at);
                           }
                       }
                   },
                   quartets.x.size(),
                   {}});
    all.push_back({std::string(name) + ", many",
                   [&collected, out] {
                       std::size_t begin = 0;

                       for (const auto& [end, highest] : collected.parts)
                       {
                           boys::AllN<Method>(
                               highest, collected.x.data() + begin, out, end - begin, boys::ByOrder{});
                           begin = end;
                       }
                   },
                   collected.x.size(),
                   {}});
}

} // namespace

int main(int count, char** arguments) {
    if (count != 4)
    {
        std::fputs("price_of_accuracy QUARTETS COLLECTED SECONDS\n", stderr);
        return 2;
    }

    const Calls quartets = Read(arguments[1]);
    const Calls collected = Read(arguments[2]);
    const double seconds = std::atof(arguments[3]);

    if (quartets.x.empty() || collected.x.empty())
    {
        std::fputs("There are no calls in one of the files.\n", stderr);
        return 2;
    }

    std::vector<double> out((quartets.x.size() + collected.x.size()) * (boys::kMaxOrder + 1));
    std::vector<Timed> all;
    Add<Three>("three corrections", quartets, collected, out.data(), all);
    Add<Four>("four corrections", quartets, collected, out.data(), all);
    Add<Five>("five corrections", quartets, collected, out.data(), all);
    Add<boys::FunctionTable>("the default", quartets, collected, out.data(), all);
    Add<Rough>("Rough", quartets, collected, out.data(), all);
    Add<boys::MostDigits>("boys::MostDigits", quartets, collected, out.data(), all);

    std::mt19937 random(1);
    const auto start = Clock::now();

    while (std::chrono::duration<double>(Clock::now() - start).count() < seconds)
    {
        std::vector<std::size_t> order(all.size());

        for (std::size_t i = 0; i < order.size(); ++i)
        {
            order[i] = i;
        }

        std::shuffle(order.begin(), order.end(), random);

        for (const std::size_t i : order)
        {
            const auto begin = Clock::now();
            all[i].run();
            const std::chrono::duration<double, std::nano> time = Clock::now() - begin;
            all[i].times.push_back(time.count() / static_cast<double>(all[i].count));
        }
    }

    for (Timed& each : all)
    {
        std::sort(each.times.begin(), each.times.end());
        std::printf("%-26s %6.2f %6.2f\n", each.name.c_str(), each.times.front(), each.times[each.times.size() / 2]);
    }

    return 0;
}
