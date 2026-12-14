// stlstar -- command-line tool for the four one-call functions of the library.
//
//   stlstar FUNCTION "FORMULA" TIME SIGNAL... [--epsilon E] [--exact]
//
//   FUNCTION  monitor_one | monitor_general | robustness_one | robustness_general
//   FORMULA   an STL* formula, in quotes (see "Writing formulas" in the README)
//   TIME      one number: the sampling period dt;
//             several numbers in quotes, or @file: the timestamps
//   SIGNAL    the values of one signal, in quotes ("0 0.5 1.2"), or @file;
//             one SIGNAL per letter of the formula, in alphabetical order
//   --epsilon relative precision of the robustness (default 0.01, i.e. 1%)
//   --exact   also print the exact result of the reference (naive) monitor
//
// Examples:
//   stlstar monitor_one "F[0,4] a*. G ((a - a* <= 0.05) && (a* - a <= 0.05))" 1 "0 0.6 1.15 1.05 0.98 1 1 1"
//   stlstar robustness_one "G[0,3] a*. F[0,2] (a - a* >= 0)" 1 "0 0.5 1.2 2 2.8 3.5" --exact
#include "stl_star/naive_monitors.h"
#include "stl_star/stl_star_monitor.h"

#include <chrono>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace stl_star;

namespace {

const char* const USAGE =
    "usage: stlstar FUNCTION \"FORMULA\" TIME SIGNAL... [--epsilon E] [--exact]\n"
    "  FUNCTION   monitor_one | monitor_general | robustness_one | robustness_general\n"
    "  TIME       sampling period dt, or timestamps in quotes (\"0 0.5 1.2\") or @file\n"
    "  SIGNAL     values in quotes (\"1 2 3\") or @file; one per letter of the formula,\n"
    "             in alphabetical order\n"
    "  --epsilon  relative precision of the robustness (default 0.01 = 1%)\n"
    "  --exact    also print the result of the reference monitor\n";

// "1 2 3" -> {1, 2, 3};  "@file" -> the numbers in that file.
std::vector<double> read_numbers(const std::string& arg) {
    std::vector<double> values;
    double x;
    if (!arg.empty() && arg[0] == '@') {
        std::ifstream in(arg.substr(1));
        if (!in) throw std::invalid_argument("cannot open file " + arg.substr(1));
        while (in >> x) values.push_back(x);
        if (!in.eof()) throw std::invalid_argument("not a number in file " + arg.substr(1));
    } else {
        std::istringstream in(arg);
        while (in >> x) values.push_back(x);
        if (!in.eof()) throw std::invalid_argument("not a list of numbers: \"" + arg + "\"");
    }
    return values;
}

// Run time in a readable unit: microseconds below 1 ms, milliseconds below
// 1 s, seconds above.
std::string format_time(double ms) {
    char buf[32];
    if (ms < 1.0)         std::snprintf(buf, sizeof buf, "%.1f us", ms * 1000.0);
    else if (ms < 1000.0) std::snprintf(buf, sizeof buf, "%.1f ms", ms);
    else                  std::snprintf(buf, sizeof buf, "%.2f s", ms / 1000.0);
    return buf;
}

void print_intervals(const Intervals& intervals) {
    if (intervals.empty()) std::printf(" (nowhere)");
    for (std::size_t i = 0; i < intervals.size() && i < 8; ++i)
        std::printf(" [%g, %g]", intervals[i].lo, intervals[i].hi);
    if (intervals.size() > 8) std::printf(" ... (%zu intervals)", intervals.size());
    std::printf("\n");
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 5) {
        std::fputs(USAGE, argc == 2 ? stdout : stderr);
        return argc == 2 ? 0 : 1;
    }
    const std::string function = argv[1];
    const std::string formula  = argv[2];
    try {
        const std::vector<double> time = read_numbers(argv[3]);
        Signal signal;
        double epsilon = 0.01;
        bool exact = false;
        for (int k = 4; k < argc; ++k) {
            const std::string arg = argv[k];
            if (arg == "--exact") {
                exact = true;
            } else if (arg == "--epsilon") {
                if (++k == argc) throw std::invalid_argument("--epsilon needs a value");
                epsilon = std::stod(argv[k]);
            } else {
                signal.push_back(read_numbers(arg));
            }
        }
        if (time.empty()) throw std::invalid_argument("TIME is empty");
        const bool uniform = time.size() == 1;   // one number = dt
        const Trace trace = uniform ? Trace::make_uniform(time[0], signal)
                                    : Trace::make_non_uniform(time, signal);
        const std::size_t samples = signal.empty() ? 0 : signal[0].size();
        const auto start = std::chrono::steady_clock::now();
        auto elapsed_ms = [&] {
            return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
        };

        if (function == "monitor_one" || function == "monitor_general") {
            const bool one = function == "monitor_one";
            const MonitorResult r =
                one ? (uniform ? monitor_one(formula, signal, time[0]) : monitor_one(formula, signal, time))
                    : (uniform ? monitor_general(formula, signal, time[0]) : monitor_general(formula, signal, time));
            const double ms = elapsed_ms();
            std::printf("holds on    :");
            print_intervals(r.intervals);
            std::printf("(%zu samples, %s)\n", samples, format_time(ms).c_str());
            if (exact) {
                const Formula f = parse_formula(formula);
                const Intervals ref = one ? boolean_monitor_one_naive(f, trace)
                                          : boolean_monitor_general_naive(f, trace);
                std::printf("reference   : holds on");
                print_intervals(ref);
            }
        } else if (function == "robustness_one" || function == "robustness_general") {
            const bool one = function == "robustness_one";
            const RobustnessResult r =
                one ? (uniform ? robustness_one(formula, signal, time[0], epsilon)
                               : robustness_one(formula, signal, time, epsilon))
                    : (uniform ? robustness_general(formula, signal, time[0], epsilon)
                               : robustness_general(formula, signal, time, epsilon));
            const double ms = elapsed_ms();
            std::printf("robustness  : in [%g, %g]  (epsilon = %g, %d Boolean monitor calls)\n",
                        r.lo, r.hi, epsilon, r.monitor_calls);
            std::printf("(%zu samples, %s)\n", samples, format_time(ms).c_str());
            if (exact) {
                const Formula f = parse_formula(formula);
                const double value = one ? robustness_monitor_one_naive(f, trace)
                                         : robustness_monitor_general_naive(f, trace);
                std::printf("exact value : %g  (reference monitor)\n", value);
            }
        } else {
            std::fprintf(stderr, "unknown function '%s'\n%s", function.c_str(), USAGE);
            return 1;
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
    return 0;
}
