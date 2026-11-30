// E1: H1 probe. Reads MXCSR and the x87 control word at entry to every
// kernel call of the second grid's evaluation (one batch product call per
// band, one all-orders recursed call per argument), and again after each
// call.  Reports whether the control state was the process default on every
// call and whether any call changed it.
//
// Built from the deposited held-out probe's harness policy; the evaluation
// calls are the sweep's.

#include "replica.hpp"

#include "boys/boys_transform.hpp"

#include <xmmintrin.h>

#include <array>
#include <cfloat>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <set>
#include <string>
#include <vector>

namespace {

using paper_a::kNmax;
using paper_a::PaperPolicy;

struct Row {
    std::string band;
    double x;
};

std::vector<Row> ReadGrid(const std::string& path) {
    std::ifstream in(path);
    if (!in) {
        std::fprintf(stderr, "cannot open %s\n", path.c_str());
        std::exit(2);
    }
    std::string line;
    std::getline(in, line);  // header
    std::vector<Row> rows;
    while (std::getline(in, line)) {
        const std::size_t first = line.find(',');
        const std::size_t second = line.find(',', first + 1);
        if (first == std::string::npos || second == std::string::npos) {
            continue;
        }
        rows.push_back({line.substr(0, first),
                        std::stod(line.substr(first + 1, second - first - 1))});
    }
    return rows;
}

unsigned int X87() {
    unsigned int cw = 0;
    _controlfp_s(&cw, 0, 0);
    return cw;
}

struct Tally {
    std::set<unsigned int> control;
    std::set<unsigned int> status;
    std::set<unsigned int> x87;
    long calls = 0;
    long nondefault = 0;
    long changed = 0;
};

void Record(Tally& t, unsigned int before, unsigned int after_x87) {
    t.calls += 1;
    // bits 0..5 are the sticky exception status flags; bits 6..15 are the
    // control state (DAZ, exception masks, rounding control, FTZ).
    t.control.insert(before & 0xFFC0u);
    t.status.insert(before & 0x003Fu);
    t.x87.insert(after_x87);
    // default control: round-to-nearest, all exceptions masked, FTZ and DAZ clear
    if ((before & 0xFFC0u) != 0x1F80u) {
        t.nondefault += 1;
    }
}

}  // namespace

int main(int argc, char** argv) {
    const std::string grid_path =
        (argc > 1) ? argv[1] : "data/grid.csv";
    const std::vector<Row> rows = ReadGrid(grid_path);

    const unsigned int initial_mxcsr = _mm_getcsr();
    const unsigned int initial_x87 = X87();
    std::printf("initial mxcsr=0x%04X x87=0x%08X arguments=%zu\n",
                initial_mxcsr, initial_x87, rows.size());

    Tally tally;

    struct Band {
        const char* name;
        boys::RegionABand region;
        std::vector<double> xs;
    };

    std::array<Band, 2> bands = {{
        {"A1", boys::RegionABand::kA1, {}},
        {"A2", boys::RegionABand::kA2, {}},
    }};
    for (const Row& row : rows) {
        for (Band& band : bands) {
            if (row.band == band.name) {
                band.xs.push_back(row.x);
            }
        }
    }

    for (Band& band : bands) {
        if (band.xs.empty()) {
            continue;
        }
        std::vector<double> direct((kNmax + 1) * band.xs.size(), 0.0);
        const unsigned int before = _mm_getcsr();
        boys::BoysRegionAProduct<boys::ProductMode::kFp64>(
            band.region, kNmax, band.xs.data(), direct.data(), band.xs.size());
        const unsigned int after = _mm_getcsr();
        Record(tally, before, X87());
        if ((after & 0xFFC0u) != (before & 0xFFC0u)) {
            tally.changed += 1;
        }
    }

    for (const Row& row : rows) {
        std::array<double, kNmax + 1> shipped{};
        const unsigned int before = _mm_getcsr();
        boys::BoysAllOrders<PaperPolicy>(kNmax, row.x, shipped.data());
        const unsigned int after = _mm_getcsr();
        Record(tally, before, X87());
        if ((after & 0xFFC0u) != (before & 0xFFC0u)) {
            tally.changed += 1;
        }
    }

    const unsigned int final_mxcsr = _mm_getcsr();
    const unsigned int final_x87 = X87();
    std::printf("final mxcsr=0x%04X x87=0x%08X\n", final_mxcsr, final_x87);
    std::printf("calls=%ld nondefault=%ld changed_control_by_call=%ld\n",
                tally.calls, tally.nondefault, tally.changed);
    std::printf("distinct control:");
    for (const unsigned int v : tally.control) {
        std::printf(" 0x%04X", v);
    }
    std::printf("\ndistinct status:");
    for (const unsigned int v : tally.status) {
        std::printf(" 0x%02X", v);
    }
    std::printf("\ndistinct x87:");
    for (const unsigned int v : tally.x87) {
        std::printf(" 0x%08X", v);
    }
    std::printf("\n");
    return (tally.nondefault == 0 && tally.changed == 0) ? 0 : 1;
}
