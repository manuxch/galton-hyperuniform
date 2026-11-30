/// \file trajectory_io.hpp
/// \brief Writer and strict reader of the trajectory files (no Box2D).
///
/// Two formats, with the same header and the same columns:
///
/// - **text**: '#' header lines "key: value" (provenance and run totals), a header line
///   "# columns: id x_inject x_exit dx t_exit hits v_min trapped dx_at_<depth>... [t_at_<depth>...]",
///   then one row per grain. The t_at_ columns (time at each depth) are optional, for files written
///   before they existed; when present they must name the same depths, in the same order.
///
/// - **columnar** (compact, for large runs): first line "# trajectory_format: columnar 1", the same
///   header lines and "# columns:" line, then "# types:" (one per column: i4 for id and hits, u1 for
///   trapped, f4 for the rest), "# rows:", "# body_bytes:", "# body_sha256:" and "# end_header", and
///   after its newline a binary body: each column in turn, all rows, little-endian. NaN where a grain
///   has no value. The floats are rounded to float32 (relative precision 6e-8; the text format keeps
///   9 significant digits).
///
/// The reader detects the format from the first line and verifies what the header declares: the
/// column names (and, for columnar, the types, the body size and its SHA-256), one row per grain
/// (n_grains), distinct ids, the exited and trapped totals, and that each time is given exactly where
/// the displacement is, does not decrease with depth and does not exceed t_exit.

#pragma once

#include <map>
#include <string>
#include <vector>

namespace hg {

/// One row of a trajectory file.
struct TrajectoryRow {
    int id = 0;
    double x_inject = 0.0;
    double x_exit = 0.0;
    double dx = 0.0;        ///< Unwrapped lateral displacement at exit (or at the end, if trapped)
    double t_exit = 0.0;    ///< NaN if trapped
    int hits = 0;
    double v_min = 0.0;
    bool trapped = false;
    std::vector<double> dx_depth;  ///< One per sample depth; NaN where the grain never got there
    std::vector<double> t_depth;   ///< Time at each depth (empty if the file has no t_at_ columns)
};

enum class TrajectoryFormat { Text, Columnar };

/// A whole trajectory file.
struct TrajectoryFile {
    std::string path;
    TrajectoryFormat format = TrajectoryFormat::Text;
    std::map<std::string, std::string> header;  ///< Every "# key: value" line, except the format keys
    std::string header_text;  ///< Those same lines, in file order, as written ("# key: value\n" each)
    std::vector<double> depths;                 ///< Sample depths, from the dx_at_<depth> columns
    bool has_times = false;                     ///< The file has the t_at_<depth> columns
    std::vector<TrajectoryRow> rows;

    /// Header value, or throws if the key is missing.
    [[nodiscard]] const std::string& get(const std::string& key) const;
};

/// Writes a trajectory file with the t_at_ columns. `header` holds the "# key: value" lines
/// (provenance and totals, each ending in a newline), written as they are; the writer adds the
/// column (and, for columnar, format) lines. Every row must have one dx and one t per depth.
void write_trajectory_file(const std::string& path, TrajectoryFormat format, const std::string& header,
                           const std::vector<double>& depths, const std::vector<TrajectoryRow>& rows);

/// Reads and verifies a trajectory file of either format; throws std::runtime_error with the file
/// name (and, for text, the line).
[[nodiscard]] TrajectoryFile read_trajectory_file(const std::string& path);

[[nodiscard]] std::string to_string(TrajectoryFormat f);

}  // namespace hg
