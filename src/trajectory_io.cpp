#include "trajectory_io.hpp"

#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <format>
#include <fstream>
#include <iterator>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>

#include "sha256.hpp"
#include "text.hpp"

namespace hg {

static_assert(std::endian::native == std::endian::little, "the columnar trajectory format is little-endian");

namespace {

const std::vector<std::string> k_fixed_columns = {"id", "x_inject", "x_exit", "dx", "t_exit", "hits", "v_min",
                                                  "trapped"};
constexpr std::string_view k_columnar_magic = "# trajectory_format: columnar 1";

std::vector<std::string_view> split_ws(std::string_view s) {
    std::vector<std::string_view> out;
    std::size_t i = 0;
    while (i < s.size()) {
        while (i < s.size() && (s[i] == ' ' || s[i] == '\t')) ++i;
        const std::size_t j = i;
        while (i < s.size() && s[i] != ' ' && s[i] != '\t') ++i;
        if (i > j) out.push_back(s.substr(j, i - j));
    }
    return out;
}

/// A number column: finite double, or the literal "nan" where the writer had no value.
double parse_value(std::string_view s, bool nan_allowed, const std::string& where) {
    if (s == "nan") {
        if (nan_allowed) return std::nan("");
        throw std::runtime_error(std::format("{}: 'nan' not allowed in this column", where));
    }
    const auto v = parse_double(s);
    if (!v) throw std::runtime_error(std::format("{}: '{}' is not a number", where, s));
    return *v;
}

long long header_int(const TrajectoryFile& f, const std::string& key) {
    const auto v = parse_int(f.get(key));
    if (!v) throw std::runtime_error(std::format("{}: header '{}' is not an integer", f.path, key));
    return *v;
}

std::string text_value(double v) { return std::isfinite(v) ? std::format("{:.9g}", v) : std::string("nan"); }

std::string column_names(const std::vector<double>& depths) {
    std::string s = "id x_inject x_exit dx t_exit hits v_min trapped";
    for (const double d : depths) s += " dx_at_" + format_double(d);
    for (const double d : depths) s += " t_at_" + format_double(d);
    return s;
}

/// Type of a column in the columnar format.
std::string_view column_type(std::string_view name) {
    if (name == "id" || name == "hits") return "i4";
    if (name == "trapped") return "u1";
    return "f4";
}

std::size_t type_size(std::string_view t) { return t == "u1" ? 1 : 4; }

/// Parses the "# columns:" value into f.depths and f.has_times; returns the names.
std::vector<std::string> parse_columns(TrajectoryFile& f, std::string_view value, const std::string& where) {
    const auto names = split_ws(value);
    if (names.size() < k_fixed_columns.size()) throw std::runtime_error(std::format("{}: too few columns", where));
    for (std::size_t i = 0; i < k_fixed_columns.size(); ++i)
        if (names[i] != k_fixed_columns[i])
            throw std::runtime_error(
                std::format("{}: column {} is '{}', expected '{}'", where, i + 1, names[i], k_fixed_columns[i]));
    std::size_t i = k_fixed_columns.size();
    for (; i < names.size() && names[i].starts_with("dx_at_"); ++i) {
        const std::string_view n = names[i];
        const auto d = parse_double(n.substr(6));
        if (!d || *d <= 0.0) throw std::runtime_error(std::format("{}: bad depth in column '{}'", where, n));
        if (!f.depths.empty() && *d <= f.depths.back())
            throw std::runtime_error(std::format("{}: sample depths are not increasing", where));
        f.depths.push_back(*d);
    }
    if (i < names.size()) {
        if (names.size() - i != f.depths.size())
            throw std::runtime_error(
                std::format("{}: {} t_at_ columns for {} depths", where, names.size() - i, f.depths.size()));
        for (std::size_t d = 0; i < names.size(); ++i, ++d) {
            const std::string_view n = names[i];
            const auto v = n.starts_with("t_at_") ? parse_double(n.substr(5)) : std::nullopt;
            if (!v || *v != f.depths[d])
                throw std::runtime_error(
                    std::format("{}: column '{}', expected 't_at_{}'", where, n, format_double(f.depths[d])));
        }
        f.has_times = true;
    }
    return {names.begin(), names.end()};
}

/// Checks one row that has been read (either format).
void check_row(const TrajectoryFile& f, const TrajectoryRow& r, const std::string& where) {
    if (r.id < 0) throw std::runtime_error(std::format("{}: bad id", where));
    if (r.hits < 0) throw std::runtime_error(std::format("{}: bad hits", where));
    if (!std::isfinite(r.x_inject) || !std::isfinite(r.x_exit) || !std::isfinite(r.dx))
        throw std::runtime_error(std::format("{}: 'nan' not allowed in this column", where));
    if (!r.trapped && !std::isfinite(r.t_exit))
        throw std::runtime_error(std::format("{}: exited grain without t_exit", where));
    if (!f.has_times) return;
    double previous = 0.0;
    for (std::size_t d = 0; d < f.depths.size(); ++d) {
        const double td = r.t_depth[d];
        if (std::isfinite(td) != std::isfinite(r.dx_depth[d]))
            throw std::runtime_error(std::format("{}: t_at_{} and dx_at_{} disagree on whether the grain got there",
                                                 where, format_double(f.depths[d]), format_double(f.depths[d])));
        if (std::isfinite(td)) {
            if (td < previous) throw std::runtime_error(std::format("{}: time decreases with depth", where));
            if (!r.trapped && td > r.t_exit) throw std::runtime_error(std::format("{}: time at depth after t_exit", where));
            previous = td;
        }
    }
}

/// Verifies the totals the header declares and the distinct ids.
void check_totals(const TrajectoryFile& f) {
    std::set<int> ids;
    for (const auto& r : f.rows)
        if (!ids.insert(r.id).second) throw std::runtime_error(std::format("{}: grain id {} repeated", f.path, r.id));
    const long long n = header_int(f, "n_grains");
    const long long exited = header_int(f, "exited");
    const long long trapped = header_int(f, "trapped");
    long long n_trapped = 0;
    for (const auto& r : f.rows) n_trapped += r.trapped ? 1 : 0;
    if (static_cast<long long>(f.rows.size()) != n)
        throw std::runtime_error(std::format("{}: {} rows, but n_grains is {}", f.path, f.rows.size(), n));
    if (n_trapped != trapped || n - n_trapped != exited)
        throw std::runtime_error(std::format("{}: rows give {} exited and {} trapped, header says {} and {}", f.path,
                                             n - n_trapped, n_trapped, exited, trapped));
    (void)f.get("obstacle_sha256_body");
    (void)f.get("seed");
}

void read_text(TrajectoryFile& f, std::istream& in) {
    bool have_columns = false;
    std::string line;
    int lineno = 0;
    while (std::getline(in, line)) {
        ++lineno;
        const std::string where = std::format("{}:{}", f.path, lineno);
        const std::string_view t = trim(line);
        if (t.empty()) continue;
        if (t.front() == '#') {
            if (!f.rows.empty()) throw std::runtime_error(std::format("{}: header line after the data", where));
            const std::string_view body = trim(t.substr(1));
            const auto colon = body.find(':');
            if (colon == std::string_view::npos) continue;  // free comment
            const std::string key(trim(body.substr(0, colon)));
            const std::string value(trim(body.substr(colon + 1)));
            if (key == "columns") {
                (void)parse_columns(f, value, where);
                have_columns = true;
            } else if (!f.header.emplace(key, value).second) {
                throw std::runtime_error(std::format("{}: header key '{}' repeated", where, key));
            } else {
                f.header_text += std::string(t) + '\n';
            }
            continue;
        }
        if (!have_columns) throw std::runtime_error(std::format("{}: data before the '# columns:' line", where));
        const auto tok = split_ws(t);
        const std::size_t nd = f.depths.size();
        const std::size_t expected = k_fixed_columns.size() + nd * (f.has_times ? 2 : 1);
        if (tok.size() != expected)
            throw std::runtime_error(std::format("{}: {} fields, expected {}", where, tok.size(), expected));
        TrajectoryRow r;
        const auto id = parse_int(tok[0]);
        const auto hits = parse_int(tok[5]);
        const auto trapped = parse_int(tok[7]);
        if (!id || *id < 0) throw std::runtime_error(std::format("{}: bad id", where));
        if (!hits || *hits < 0) throw std::runtime_error(std::format("{}: bad hits", where));
        if (!trapped || (*trapped != 0 && *trapped != 1))
            throw std::runtime_error(std::format("{}: bad trapped flag", where));
        r.id = static_cast<int>(*id);
        r.hits = static_cast<int>(*hits);
        r.trapped = *trapped == 1;
        r.x_inject = parse_value(tok[1], false, where);
        r.x_exit = parse_value(tok[2], false, where);
        r.dx = parse_value(tok[3], false, where);
        r.t_exit = parse_value(tok[4], true, where);
        r.v_min = parse_value(tok[6], true, where);
        for (std::size_t d = 0; d < nd; ++d) r.dx_depth.push_back(parse_value(tok[k_fixed_columns.size() + d], true, where));
        if (f.has_times)
            for (std::size_t d = 0; d < nd; ++d)
                r.t_depth.push_back(parse_value(tok[k_fixed_columns.size() + nd + d], true, where));
        check_row(f, r, where);
        f.rows.push_back(std::move(r));
    }
    if (!have_columns) throw std::runtime_error(std::format("{}: no '# columns:' line", f.path));
}

void read_columnar(TrajectoryFile& f, const std::string& bytes) {
    // Header: lines up to "# end_header".
    std::map<std::string, std::string> format_keys;
    std::vector<std::string> names;
    std::size_t pos = 0;
    bool ended = false;
    for (int lineno = 1; pos < bytes.size(); ++lineno) {
        const std::size_t nl = bytes.find('\n', pos);
        if (nl == std::string::npos) break;
        const std::string_view t = trim(std::string_view(bytes).substr(pos, nl - pos));
        pos = nl + 1;
        const std::string where = std::format("{}:{}", f.path, lineno);
        if (t == "# end_header") {
            ended = true;
            break;
        }
        if (t.empty() || t.front() != '#') throw std::runtime_error(std::format("{}: expected a header line", where));
        const std::string_view body = trim(t.substr(1));
        const auto colon = body.find(':');
        if (colon == std::string_view::npos) continue;
        const std::string key(trim(body.substr(0, colon)));
        const std::string value(trim(body.substr(colon + 1)));
        if (key == "columns") {
            names = parse_columns(f, value, where);
        } else if (key == "trajectory_format" || key == "types" || key == "rows" || key == "body_bytes" ||
                   key == "body_sha256") {
            if (!format_keys.emplace(key, value).second)
                throw std::runtime_error(std::format("{}: header key '{}' repeated", where, key));
        } else if (!f.header.emplace(key, value).second) {
            throw std::runtime_error(std::format("{}: header key '{}' repeated", where, key));
        } else {
            f.header_text += std::string(t) + '\n';
        }
    }
    if (!ended) throw std::runtime_error(std::format("{}: no '# end_header' line", f.path));
    if (names.empty()) throw std::runtime_error(std::format("{}: no '# columns:' line", f.path));
    if (!f.has_times && !f.depths.empty())
        throw std::runtime_error(std::format("{}: a columnar file must have the t_at_ columns", f.path));
    for (const char* k : {"types", "rows", "body_bytes", "body_sha256"})
        if (!format_keys.contains(k)) throw std::runtime_error(std::format("{}: header key '{}' is missing", f.path, k));

    const auto types = split_ws(format_keys["types"]);
    if (types.size() != names.size())
        throw std::runtime_error(std::format("{}: {} types for {} columns", f.path, types.size(), names.size()));
    std::size_t row_bytes = 0;
    for (std::size_t i = 0; i < names.size(); ++i) {
        if (types[i] != column_type(names[i]))
            throw std::runtime_error(std::format("{}: column '{}' has type '{}', expected '{}'", f.path, names[i],
                                                 types[i], column_type(names[i])));
        row_bytes += type_size(types[i]);
    }
    const auto rows = parse_int(format_keys["rows"]);
    const auto declared = parse_int(format_keys["body_bytes"]);
    if (!rows || *rows < 0 || !declared) throw std::runtime_error(std::format("{}: bad rows or body_bytes", f.path));
    const auto n = static_cast<std::size_t>(*rows);
    const std::string_view body = std::string_view(bytes).substr(pos);
    if (static_cast<long long>(body.size()) != *declared || body.size() != n * row_bytes)
        throw std::runtime_error(std::format("{}: body has {} bytes; header declares {}, columns need {}", f.path,
                                             body.size(), *declared, n * row_bytes));
    if (sha256_hex(body) != format_keys["body_sha256"])
        throw std::runtime_error(std::format("{}: body_sha256 does not match the body", f.path));

    const std::size_t nd = f.depths.size();
    f.rows.assign(n, TrajectoryRow{});
    for (auto& r : f.rows) {
        r.dx_depth.resize(nd);
        r.t_depth.resize(nd);
    }
    const char* p = body.data();
    const auto i4 = [&](std::size_t k) {
        std::int32_t v;
        std::memcpy(&v, p + 4 * k, 4);
        return static_cast<int>(v);
    };
    const auto f4 = [&](std::size_t k) {
        float v;
        std::memcpy(&v, p + 4 * k, 4);
        return static_cast<double>(v);
    };
    for (std::size_t c = 0; c < names.size(); ++c) {
        for (std::size_t k = 0; k < n; ++k) {
            TrajectoryRow& r = f.rows[k];
            switch (c) {
                case 0: r.id = i4(k); break;
                case 1: r.x_inject = f4(k); break;
                case 2: r.x_exit = f4(k); break;
                case 3: r.dx = f4(k); break;
                case 4: r.t_exit = f4(k); break;
                case 5: r.hits = i4(k); break;
                case 6: r.v_min = f4(k); break;
                case 7: {
                    const auto b = static_cast<unsigned char>(p[k]);
                    if (b > 1) throw std::runtime_error(std::format("{}: row {}: bad trapped flag", f.path, k + 1));
                    r.trapped = b == 1;
                    break;
                }
                default:
                    if (c < k_fixed_columns.size() + nd) r.dx_depth[c - k_fixed_columns.size()] = f4(k);
                    else r.t_depth[c - k_fixed_columns.size() - nd] = f4(k);
            }
        }
        p += n * type_size(types[c]);
    }
    for (std::size_t k = 0; k < n; ++k) check_row(f, f.rows[k], std::format("{}: row {}", f.path, k + 1));
}

}  // namespace

const std::string& TrajectoryFile::get(const std::string& key) const {
    const auto it = header.find(key);
    if (it == header.end()) throw std::runtime_error(std::format("{}: header key '{}' is missing", path, key));
    return it->second;
}

std::string to_string(TrajectoryFormat f) { return f == TrajectoryFormat::Text ? "text" : "columnar"; }

void write_trajectory_file(const std::string& path, TrajectoryFormat format, const std::string& header,
                           const std::vector<double>& depths, const std::vector<TrajectoryRow>& rows) {
    for (const auto& r : rows)
        if (r.dx_depth.size() != depths.size() || r.t_depth.size() != depths.size())
            throw std::logic_error(std::format("{}: row {} does not have one value per depth", path, r.id));
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error(std::format("{}: cannot write the trajectory file", path));
    const std::string columns = column_names(depths);

    if (format == TrajectoryFormat::Text) {
        out << header << "# columns: " << columns << '\n';
        for (const auto& t : rows) {
            out << std::format("{} {} {} {} {} {} {} {}", t.id, text_value(t.x_inject), text_value(t.x_exit),
                               text_value(t.dx), text_value(t.t_exit), t.hits, text_value(t.v_min), t.trapped ? 1 : 0);
            for (const double d : t.dx_depth) out << ' ' << text_value(d);
            for (const double d : t.t_depth) out << ' ' << text_value(d);
            out << '\n';
        }
    } else {
        std::string body;
        const auto put_i4 = [&](int v) {
            const auto x = static_cast<std::int32_t>(v);
            body.append(reinterpret_cast<const char*>(&x), 4);
        };
        const auto put_f4 = [&](double v) {
            const float x = std::isfinite(v) ? static_cast<float>(v) : std::nanf("");
            body.append(reinterpret_cast<const char*>(&x), 4);
        };
        body.reserve(rows.size() * (17 + 8 * depths.size()));
        for (const auto& r : rows) put_i4(r.id);
        for (const auto& r : rows) put_f4(r.x_inject);
        for (const auto& r : rows) put_f4(r.x_exit);
        for (const auto& r : rows) put_f4(r.dx);
        for (const auto& r : rows) put_f4(r.t_exit);
        for (const auto& r : rows) put_i4(r.hits);
        for (const auto& r : rows) put_f4(r.v_min);
        for (const auto& r : rows) body.push_back(r.trapped ? '\1' : '\0');
        for (std::size_t d = 0; d < depths.size(); ++d)
            for (const auto& r : rows) put_f4(r.dx_depth[d]);
        for (std::size_t d = 0; d < depths.size(); ++d)
            for (const auto& r : rows) put_f4(r.t_depth[d]);
        std::string types;
        for (const auto n : split_ws(columns)) types += (types.empty() ? "" : " ") + std::string(column_type(n));
        out << k_columnar_magic << '\n' << header << "# columns: " << columns << '\n'
            << "# types: " << types << '\n'
            << std::format("# rows: {}\n# body_bytes: {}\n# body_sha256: {}\n# end_header\n", rows.size(), body.size(),
                           sha256_hex(body));
        out.write(body.data(), static_cast<std::streamsize>(body.size()));
    }
    if (!out) throw std::runtime_error(std::format("{}: error writing the trajectory file", path));
}

TrajectoryFile read_trajectory_file(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error(std::format("{}: cannot open", path));
    TrajectoryFile f;
    f.path = path;
    std::string first;
    std::getline(in, first);
    in.seekg(0);
    if (trim(first) == k_columnar_magic) {
        f.format = TrajectoryFormat::Columnar;
        const std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        read_columnar(f, bytes);
    } else {
        read_text(f, in);
    }
    check_totals(f);
    return f;
}

}  // namespace hg
