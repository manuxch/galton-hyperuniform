// traj_convert: rewrites a trajectory file in the text or the columnar format (trajectory_io.hpp).
// No Box2D. The input is read and verified by the strict reader; the header keeps its lines and
// gains "converted_from". Text to columnar rounds the values to float32.
//
//   traj_convert --to text|columnar IN OUT

#include <exception>
#include <format>
#include <iostream>
#include <string>

#include "trajectory_io.hpp"

int main(int argc, char** argv) {
    const std::string usage = "Usage: traj_convert --to text|columnar IN OUT\n";
    if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
        std::cout << usage;
        return 0;
    }
    if (argc != 5 || std::string(argv[1]) != "--to") {
        std::cerr << usage;
        return 2;
    }
    const std::string to = argv[2], in = argv[3], out = argv[4];
    if (to != "text" && to != "columnar") {
        std::cerr << "traj_convert: --to must be 'text' or 'columnar'\n";
        return 2;
    }
    if (in == out) {
        std::cerr << "traj_convert: IN and OUT must differ\n";
        return 2;
    }
    try {
        const hg::TrajectoryFile f = hg::read_trajectory_file(in);
        if (!f.has_times && !f.depths.empty())
            throw std::runtime_error(std::format("{}: written before the t_at_ columns; not converted", in));
        const auto format = to == "text" ? hg::TrajectoryFormat::Text : hg::TrajectoryFormat::Columnar;
        std::string header = f.header_text;
        if (!f.header.contains("converted_from")) header += std::format("# converted_from: {}\n", hg::to_string(f.format));
        hg::write_trajectory_file(out, format, header, f.depths, f.rows);
        (void)hg::read_trajectory_file(out);
        std::cerr << std::format("traj_convert: {} rows, {} -> {}\n", f.rows.size(), hg::to_string(f.format), to);
    } catch (const std::exception& e) {
        std::cerr << "traj_convert: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
