// make_lattice: writes a triangular obstacle lattice in the obstacle format v1. No Box2D.
// See README.md ("Tools: make_lattice").
//
//   make_lattice --spacing A --radius R --columns NX --rows NY [--walls] [--perturb disk:D|gauss:S]
//                [--row-shift EPS] [--row-spacing H]
//                [--seed S] [--created DATE] [--notes TEXT] --output FILE

#include <chrono>
#include <exception>
#include <format>
#include <fstream>
#include <iostream>
#include <string>

#include "lattice.hpp"
#include "text.hpp"

namespace {

void usage(std::ostream& os) {
    os << "Usage: make_lattice --spacing A --radius R --columns NX --rows NY [options] --output FILE\n"
          "Triangular obstacle lattice (rows horizontal, neighbours at distance A, row spacing\n"
          "A sqrt(3)/2), in reduced units (grain diameter d = 1).\n"
          "Options:\n"
          "  --walls          boundary walls_x instead of periodic_x\n"
          "  --perturb disk:D | gauss:S  perturbed lattice (class perturbed, hyperuniform of class I):\n"
          "                   every node moves independently, uniformly in a disk of radius D\n"
          "                   (D < (A - 2R)/2, so no overlaps) or Gaussian with sd S per component\n"
          "                   (a draw that overlaps is redrawn); wrapped on the torus, rows even\n"
          "  --row-shift EPS  sheared lattice: row j shifted by EPS j A in x (mod Lx), EPS in [0, 1)\n"
          "  --row-spacing H  distance between rows (default A sqrt(3)/2; at least that). With\n"
          "                   --row-spacing A --row-shift EPS: the array of deterministic lateral displacement\n"
          "  --seed S         seed of the displacements (default 0)\n"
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
        hg::LatticeSpec s;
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
            const auto count = [&](const std::string& v) {
                const auto x = hg::parse_int(v);
                if (!x || *x < 1 || *x > 1'000'000) throw std::runtime_error(a + ": expected a positive integer");
                return static_cast<int>(*x);
            };
            if (a == "--help") {
                usage(std::cout);
                return 0;
            } else if (a == "--spacing") {
                s.spacing = real(value());
            } else if (a == "--radius") {
                s.radius = real(value());
            } else if (a == "--columns") {
                s.columns = count(value());
            } else if (a == "--rows") {
                s.rows = count(value());
            } else if (a == "--walls") {
                s.periodic_x = false;
            } else if (a == "--perturb") {
                const std::string v = value();
                const auto colon = v.find(':');
                const std::string kind = v.substr(0, colon);
                if (colon == std::string::npos || (kind != "disk" && kind != "gauss"))
                    throw std::runtime_error("--perturb: expected disk:D or gauss:S");
                s.perturbation = kind == "disk" ? hg::Perturbation::Disk : hg::Perturbation::Gaussian;
                s.perturbation_size = real(v.substr(colon + 1));
            } else if (a == "--row-shift") {
                s.row_shift = real(value());
            } else if (a == "--row-spacing") {
                s.row_spacing = real(value());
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
        if (output.empty() || s.spacing == 0 || s.radius == 0 || s.columns == 0 || s.rows == 0) {
            usage(std::cerr);
            return 2;
        }
        const std::string file = hg::triangular_lattice(s);
        std::ofstream out(output, std::ios::binary);
        if (!(out << file)) throw std::runtime_error(output + ": cannot write");
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "make_lattice: " << e.what() << '\n';
        return 1;
    }
}
