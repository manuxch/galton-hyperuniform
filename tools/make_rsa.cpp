// make_rsa: writes a random sequential adsorption (RSA) obstacle pattern in the obstacle format v1,
// the hard-core non-hyperuniform reference. No Box2D. See README.md ("Tools: make_rsa").
//
//   make_rsa --lx LX --ly LY --n N --radius R [--exclusion D] [--seed S] [--created DATE]
//            [--notes TEXT] --output FILE

#include <chrono>
#include <exception>
#include <format>
#include <fstream>
#include <iostream>
#include <string>

#include "rsa.hpp"
#include "text.hpp"

namespace {

void usage(std::ostream& os) {
    os << "Usage: make_rsa --lx LX --ly LY --n N --radius R [options] --output FILE\n"
          "Random sequential adsorption on the torus [0, LX) x [0, LY): N points drawn uniformly one\n"
          "at a time, a draw closer than D to a placed point (minimum image) rejected. Class rsa,\n"
          "boundary periodic_x, reduced units (grain diameter d = 1).\n"
          "Options:\n"
          "  --exclusion D    minimum centre distance (default 2R, the hard core)\n"
          "  --seed S         seed (default 0)\n"
          "  --created DATE   date written in the header (default: today, ISO-8601)\n"
          "  --notes TEXT     appended to the notes line\n"
          "  --help\n";
}

std::string today() {
    const auto now = std::chrono::floor<std::chrono::days>(std::chrono::system_clock::now());
    return std::format("{:%F}", std::chrono::year_month_day{now});
}

}  // namespace

int main(int argc, char** argv) {
    try {
        hg::RsaSpec s;
        s.generator_version = HG_VERSION;
        s.created = today();
        std::string output;
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            const auto value = [&]() -> std::string {
                if (i + 1 >= argc) throw std::runtime_error(a + ": missing value");
                return argv[++i];
            };
            const auto real = [&](const std::string& v) {
                const auto x = hg::parse_double(v);
                if (!x) throw std::runtime_error(a + ": expected a number");
                return *x;
            };
            if (a == "--help") {
                usage(std::cout);
                return 0;
            } else if (a == "--lx") {
                s.Lx = real(value());
            } else if (a == "--ly") {
                s.Ly = real(value());
            } else if (a == "--n") {
                const auto x = hg::parse_int(value());
                if (!x || *x < 1 || *x > 10'000'000) throw std::runtime_error("--n: expected a positive integer");
                s.n = static_cast<int>(*x);
            } else if (a == "--radius") {
                s.radius = real(value());
            } else if (a == "--exclusion") {
                s.exclusion = real(value());
            } else if (a == "--seed") {
                const auto x = hg::parse_uint(value());
                if (!x) throw std::runtime_error("--seed: expected a non-negative integer");
                s.seed = *x;
            } else if (a == "--created") {
                s.created = value();
            } else if (a == "--notes") {
                s.notes = value();
            } else if (a == "--output") {
                output = value();
            } else {
                throw std::runtime_error(a + ": unknown option");
            }
        }
        if (output.empty() || s.Lx == 0 || s.Ly == 0 || s.n == 0 || s.radius == 0) {
            usage(std::cerr);
            return 2;
        }
        const std::string file = hg::random_sequential(s);
        std::ofstream out(output, std::ios::binary);
        if (!(out << file)) throw std::runtime_error(output + ": cannot write");
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "make_rsa: " << e.what() << '\n';
        return 1;
    }
}
