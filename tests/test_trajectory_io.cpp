// Trajectory files: round trip of both formats through write_trajectory_file and
// read_trajectory_file (text exact, columnar exact to float32), the size of each, and the
// checks of the columnar reader (body checksum, size, column types, the same per-row checks as
// text). Arguments: a text trajectory file, and the path where the columnar copy is left for the
// galton_stats and Python tests.
#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#include "check.hpp"
#include "trajectory_io.hpp"

namespace fs = std::filesystem;

namespace {

std::string slurp(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    std::ostringstream s;
    s << in.rdbuf();
    return s.str();
}

void spit(const fs::path& p, const std::string& s) { std::ofstream(p, std::ios::binary) << s; }

/// Same value, or both NaN.
bool same(double a, double b) { return a == b || (std::isnan(a) && std::isnan(b)); }

double f32(double v) { return static_cast<double>(static_cast<float>(v)); }

std::string header_of(const hg::TrajectoryFile& f) { return f.header_text; }

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: test_trajectory_io TEXT_FILE COLUMNAR_OUT\n";
        return 2;
    }
    const auto src = hg::read_trajectory_file(argv[1]);
    CHECK(src.format == hg::TrajectoryFormat::Text);
    CHECK(src.has_times && !src.rows.empty());
    const fs::path dir = fs::temp_directory_path();
    const fs::path text = dir / "hg_test_traj_rt.dat";
    const fs::path col = argv[2];

    // Text: exact round trip (the values were written with 9 digits and read back).
    hg::write_trajectory_file(text.string(), hg::TrajectoryFormat::Text, header_of(src), src.depths, src.rows);
    const auto t = hg::read_trajectory_file(text.string());
    CHECK(t.header == src.header && t.depths == src.depths && t.rows.size() == src.rows.size());
    int exact = 0;
    for (std::size_t k = 0; k < t.rows.size(); ++k) {
        const auto &a = src.rows[k], &b = t.rows[k];
        bool ok = a.id == b.id && a.hits == b.hits && a.trapped == b.trapped && same(a.x_inject, b.x_inject) &&
                  same(a.x_exit, b.x_exit) && same(a.dx, b.dx) && same(a.t_exit, b.t_exit) && same(a.v_min, b.v_min);
        for (std::size_t d = 0; d < src.depths.size(); ++d)
            ok = ok && same(a.dx_depth[d], b.dx_depth[d]) && same(a.t_depth[d], b.t_depth[d]);
        exact += ok;
    }
    CHECK(exact == static_cast<int>(src.rows.size()));
    CHECK(slurp(text) == slurp(argv[1]));  // the header keeps its order: the same file, byte for byte

    // Columnar: every value rounded to float32, integers and flags exact, same header.
    hg::write_trajectory_file(col.string(), hg::TrajectoryFormat::Columnar, header_of(src), src.depths, src.rows);
    const auto c = hg::read_trajectory_file(col.string());
    CHECK(c.format == hg::TrajectoryFormat::Columnar);
    CHECK(c.header == src.header && c.depths == src.depths && c.has_times && c.rows.size() == src.rows.size());
    int rounded = 0;
    for (std::size_t k = 0; k < c.rows.size(); ++k) {
        const auto &a = src.rows[k], &b = c.rows[k];
        bool ok = a.id == b.id && a.hits == b.hits && a.trapped == b.trapped && same(f32(a.x_inject), b.x_inject) &&
                  same(f32(a.x_exit), b.x_exit) && same(f32(a.dx), b.dx) && same(f32(a.t_exit), b.t_exit) &&
                  same(f32(a.v_min), b.v_min);
        for (std::size_t d = 0; d < src.depths.size(); ++d)
            ok = ok && same(f32(a.dx_depth[d]), b.dx_depth[d]) && same(f32(a.t_depth[d]), b.t_depth[d]);
        rounded += ok;
    }
    CHECK(rounded == static_cast<int>(src.rows.size()));
    // Writing what was read gives the same file, byte for byte.
    const fs::path col2 = dir / "hg_test_traj_rt2.col";
    hg::write_trajectory_file(col2.string(), hg::TrajectoryFormat::Columnar, header_of(c), c.depths, c.rows);
    CHECK(slurp(col) == slurp(col2));
    const std::string bytes = slurp(col);
    const std::size_t body_at = bytes.find("# end_header\n") + 13;
    const std::size_t per_row = 4 + 4 * 4 + 4 + 4 + 1 + 8 * src.depths.size();
    CHECK(bytes.size() - body_at == src.rows.size() * per_row);
    std::cout << std::format("{} rows, {} depths: text {} bytes ({:.1f} per row), columnar body {} bytes ({} per row)\n",
                             src.rows.size(), src.depths.size(), fs::file_size(text),
                             double(fs::file_size(text) - (slurp(text).find("# columns:"))) / static_cast<double>(src.rows.size()),
                             bytes.size() - body_at, per_row);

    // Corrupted copies.
    const fs::path bad = dir / "hg_test_traj_bad.col";
    const auto rejects = [&](const char* what, const std::string& content, const char* fragment) {
        spit(bad, content);
        expect_error(what, fragment, [&] { (void)hg::read_trajectory_file(bad.string()); });
    };
    std::string flipped = bytes;
    flipped.back() = static_cast<char>(flipped.back() ^ 1);
    rejects("flipped body byte", flipped, "body_sha256 does not match");
    rejects("truncated body", bytes.substr(0, bytes.size() - 4), "body has");
    std::string retyped = bytes;
    retyped.replace(retyped.find("# types: i4 f4"), 14, "# types: i4 f8");
    rejects("wrong column type", retyped, "has type 'f8', expected 'f4'");
    rejects("no end of header", bytes.substr(0, body_at - 13), "no '# end_header' line");
    std::string more = bytes;
    more.replace(more.find("# n_grains: "), 12, "# n_grains: 1");
    rejects("rows against n_grains", more, "but n_grains is");

    // The per-row checks of the text reader apply: a time at depth after t_exit.
    auto rows = src.rows;
    std::size_t k = 0;
    while (rows[k].trapped) ++k;
    rows[k].t_depth.back() = rows[k].t_exit + 1.0;
    hg::write_trajectory_file(bad.string(), hg::TrajectoryFormat::Columnar, header_of(src), src.depths, rows);
    expect_error("time after exit", "time at depth after t_exit", [&] { (void)hg::read_trajectory_file(bad.string()); });

    fs::remove(text);
    fs::remove(col2);
    fs::remove(bad);
    return report("trajectory_io");
}
