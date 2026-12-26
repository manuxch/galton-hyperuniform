#include "params.hpp"

#include <format>
#include <fstream>
#include <functional>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "text.hpp"

namespace hg {

std::string to_string(Mode m) { return m == Mode::Dilute ? "dilute" : "dense"; }

namespace {

/// One "key: value" line of the file.
struct Entry {
    std::string value;
    int line = 0;
};

/// Splits the file into entries. Rejects lines without ':' and repeated keys.
std::map<std::string, Entry> split_file(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error(std::format("{}: cannot open the parameter file", path));
    std::map<std::string, Entry> entries;
    std::string raw;
    int line_no = 0;
    while (std::getline(in, raw)) {
        ++line_no;
        std::string_view line = raw;
        if (const auto hash = line.find('#'); hash != std::string_view::npos) line = line.substr(0, hash);
        if (!line.empty() && line.back() == '\r') line.remove_suffix(1);
        line = trim(line);
        if (line.empty()) continue;
        const auto colon = line.find(':');
        if (colon == std::string_view::npos)
            throw std::runtime_error(std::format("{}:{}: expected 'key: value', got '{}'", path, line_no, line));
        const std::string key(trim(line.substr(0, colon)));
        const std::string value(trim(line.substr(colon + 1)));
        if (key.empty()) throw std::runtime_error(std::format("{}:{}: empty key", path, line_no));
        if (value.empty())
            throw std::runtime_error(std::format("{}:{}: key '{}' has no value", path, line_no, key));
        const auto [it, inserted] = entries.emplace(key, Entry{value, line_no});
        if (!inserted)
            throw std::runtime_error(std::format("{}:{}: key '{}' repeated (first at line {})", path,
                                                 line_no, key, it->second.line));
    }
    return entries;
}

/// Typed conversion of one entry, with the position in the error message.
class Converter {
public:
    Converter(std::string path, std::string key, const Entry& e) : path_(std::move(path)), key_(std::move(key)), e_(e) {}

    [[noreturn]] void fail(const std::string& what) const {
        throw std::runtime_error(std::format("{}:{}: {}: {} (got '{}')", path_, e_.line, key_, what, e_.value));
    }

    double real() const {
        const auto v = parse_double(e_.value);
        if (!v) fail("expected a finite real number");
        return *v;
    }
    double positive() const {
        const double v = real();
        if (!(v > 0.0)) fail("must be > 0");
        return v;
    }
    double non_negative() const {
        const double v = real();
        if (v < 0.0) fail("must be >= 0");
        return v;
    }
    double unit_interval() const {
        const double v = real();
        if (v < 0.0 || v > 1.0) fail("must be in [0, 1]");
        return v;
    }
    int integer(long long lo, long long hi) const {
        const auto v = parse_int(e_.value);
        if (!v) fail("expected an integer");
        if (*v < lo || *v > hi) fail(std::format("must be in [{}, {}]", lo, hi));
        return static_cast<int>(*v);
    }
    std::uint64_t uint64() const {
        const auto v = parse_uint(e_.value);
        if (!v) fail("expected a non-negative integer");
        return *v;
    }
    bool boolean() const {
        if (e_.value == "true") return true;
        if (e_.value == "false") return false;
        fail("expected 'true' or 'false'");
    }
    std::string text() const { return e_.value; }
    std::vector<double> real_list() const {
        std::vector<double> out;
        std::istringstream ss(e_.value);
        std::string tok;
        while (ss >> tok) {
            const auto v = parse_double(tok);
            if (!v) fail(std::format("'{}' is not a finite real number", tok));
            out.push_back(*v);
        }
        return out;
    }

private:
    std::string path_, key_;
    const Entry& e_;
};

using Setter = std::function<void(Params&, const Converter&)>;

struct KeySpec {
    bool required;
    Setter set;
};

/// Every key the file may contain. Adding a key here, in dump_params, in params.in and in the
/// README is all it takes to extend the format.
const std::map<std::string, KeySpec>& key_table() {
    static const std::map<std::string, KeySpec> table = {
        // Run
        {"obstacle_file", {true, [](Params& p, const Converter& c) { p.obstacle_file = c.text(); }}},
        {"mode", {true, [](Params& p, const Converter& c) {
             const auto v = c.text();
             if (v == "dilute") p.mode = Mode::Dilute;
             else if (v == "dense") p.mode = Mode::Dense;
             else c.fail("expected 'dilute' or 'dense'");
         }}},
        {"n_grains", {true, [](Params& p, const Converter& c) { p.n_grains = c.integer(1, 100'000'000); }}},
        {"n_live", {false, [](Params& p, const Converter& c) { p.n_live = c.integer(1, 100'000'000); }}},
        {"seed", {true, [](Params& p, const Converter& c) { p.seed = c.uint64(); }}},
        {"max_time", {true, [](Params& p, const Converter& c) { p.max_time = c.positive(); }}},
        // Geometry
        {"entry_zone", {false, [](Params& p, const Converter& c) { p.entry_zone = c.non_negative(); }}},
        {"exit_zone", {false, [](Params& p, const Converter& c) { p.exit_zone = c.non_negative(); }}},
        {"injection_x", {false, [](Params& p, const Converter& c) { p.injection_x = c.non_negative(); }}},
        {"injection_spread", {false, [](Params& p, const Converter& c) { p.injection_spread = c.non_negative(); }}},
        {"species_injection_x", {false, [](Params& p, const Converter& c) { p.species_injection_x = c.real_list(); }}},
        {"shapes_file", {false, [](Params& p, const Converter& c) { p.shapes_file = c.text(); }}},
        {"hopper_fill", {false, [](Params& p, const Converter& c) { p.hopper_fill = c.boolean(); }}},
        {"hopper_settle_time", {false, [](Params& p, const Converter& c) { p.hopper_settle_time = c.non_negative(); }}},
        {"feed_rate", {false, [](Params& p, const Converter& c) { p.feed_rate = c.positive(); }}},
        {"rest_speed", {false, [](Params& p, const Converter& c) { p.rest_speed = c.positive(); }}},
        {"rest_window", {false, [](Params& p, const Converter& c) { p.rest_window = c.non_negative(); }}},
        {"quiet_window", {false, [](Params& p, const Converter& c) { p.quiet_window = c.non_negative(); }}},
        {"species_restitution", {false, [](Params& p, const Converter& c) { p.species_restitution = c.real_list(); }}},
        {"species_friction", {false, [](Params& p, const Converter& c) { p.species_friction = c.real_list(); }}},
        {"species_restitution_grain", {false, [](Params& p, const Converter& c) { p.species_restitution_grain = c.real_list(); }}},
        {"species_friction_grain", {false, [](Params& p, const Converter& c) { p.species_friction_grain = c.real_list(); }}},
        {"species_diameter", {false, [](Params& p, const Converter& c) { p.species_diameter = c.real_list(); }}},
        {"species_mass", {false, [](Params& p, const Converter& c) { p.species_mass = c.real_list(); }}},
        {"species_fraction", {false, [](Params& p, const Converter& c) { p.species_fraction = c.real_list(); }}},
        {"sample_depths", {false, [](Params& p, const Converter& c) {
             p.sample_depths = c.real_list();
             for (std::size_t i = 0; i < p.sample_depths.size(); ++i) {
                 if (!(p.sample_depths[i] > 0.0)) c.fail("depths must be > 0");
                 if (i > 0 && !(p.sample_depths[i] > p.sample_depths[i - 1])) c.fail("depths must be strictly increasing");
             }
         }}},
        // Contacts
        {"restitution_obstacle", {true, [](Params& p, const Converter& c) { p.obstacle.restitution = c.unit_interval(); }}},
        {"friction_obstacle", {true, [](Params& p, const Converter& c) { p.obstacle.friction = c.non_negative(); }}},
        {"restitution_wall", {false, [](Params& p, const Converter& c) { p.wall.restitution = c.unit_interval(); }}},
        {"friction_wall", {false, [](Params& p, const Converter& c) { p.wall.friction = c.non_negative(); }}},
        {"restitution_grain", {false, [](Params& p, const Converter& c) {
             if (!p.grain) p.grain = ContactPair{};
             p.grain->restitution = c.unit_interval();
         }}},
        {"friction_grain", {false, [](Params& p, const Converter& c) {
             if (!p.grain) p.grain = ContactPair{};
             p.grain->friction = c.non_negative();
         }}},
        {"rolling_resistance", {false, [](Params& p, const Converter& c) { p.rolling_resistance = c.non_negative(); }}},
        {"plate_damping", {false, [](Params& p, const Converter& c) { p.plate_damping = c.non_negative(); }}},
        {"plate_angular_damping", {false, [](Params& p, const Converter& c) { p.plate_angular_damping = c.non_negative(); }}},
        // Solver
        {"time_step", {true, [](Params& p, const Converter& c) { p.solver.time_step = c.positive(); }}},
        {"sub_steps", {true, [](Params& p, const Converter& c) { p.solver.sub_steps = c.integer(1, 1000); }}},
        {"restitution_threshold", {true, [](Params& p, const Converter& c) { p.solver.restitution_threshold = c.non_negative(); }}},
        {"length_units_per_meter", {true, [](Params& p, const Converter& c) { p.solver.length_units_per_meter = c.positive(); }}},
        {"restitution_iterations", {false, [](Params& p, const Converter& c) { p.solver.restitution_iterations = c.integer(0, 63); }}},
        {"restitution_propagation", {false, [](Params& p, const Converter& c) { p.solver.restitution_propagation = c.boolean(); }}},
        {"contact_hertz", {false, [](Params& p, const Converter& c) { p.solver.contact_hertz = c.positive(); }}},
        {"contact_damping_ratio", {false, [](Params& p, const Converter& c) { p.solver.contact_damping_ratio = c.non_negative(); }}},
        {"contact_speed", {false, [](Params& p, const Converter& c) { p.solver.contact_speed = c.positive(); }}},
        {"maximum_linear_speed", {false, [](Params& p, const Converter& c) { p.solver.maximum_linear_speed = c.positive(); }}},
        {"continuous", {false, [](Params& p, const Converter& c) { p.solver.continuous = c.boolean(); }}},
        {"workers", {false, [](Params& p, const Converter& c) { p.solver.workers = c.integer(1, 32); }}},
        // Output
        {"output_dir", {false, [](Params& p, const Converter& c) { p.output.output_dir = c.text(); }}},
        {"log_file", {false, [](Params& p, const Converter& c) { p.output.log_file = c.text(); }}},
        {"trajectory_file", {false, [](Params& p, const Converter& c) { p.output.trajectory_file = c.text(); }}},
        {"trajectory_format", {false, [](Params& p, const Converter& c) {
             const auto v = c.text();
             if (v == "text") p.output.trajectory_format = TrajectoryFormat::Text;
             else if (v == "columnar") p.output.trajectory_format = TrajectoryFormat::Columnar;
             else c.fail("expected 'text' or 'columnar'");
         }}},
        {"frame_interval", {false, [](Params& p, const Converter& c) { p.output.frame_interval = c.integer(0, 2'000'000'000); }}},
        {"collision_file", {false, [](Params& p, const Converter& c) { p.output.collision_file = c.text(); }}},
        {"trap_file", {false, [](Params& p, const Converter& c) { p.output.trap_file = c.text(); }}},
        {"trap_radius", {false, [](Params& p, const Converter& c) { p.output.trap_radius = c.positive(); }}},
        {"state_file", {false, [](Params& p, const Converter& c) { p.output.state_file = c.text(); }}},
        {"bins_file", {false, [](Params& p, const Converter& c) { p.output.bins_file = c.text(); }}},
    };
    return table;
}

}  // namespace

Params read_params(const std::string& path) {
    const auto entries = split_file(path);
    const auto& table = key_table();

    Params p;
    p.params_file = path;
    for (const auto& [key, entry] : entries) {
        const auto it = table.find(key);
        if (it == table.end())
            throw std::runtime_error(std::format("{}:{}: unknown key '{}'", path, entry.line, key));
        it->second.set(p, Converter(path, key, entry));
    }
    for (const auto& [key, spec] : table)
        if (spec.required && !entries.contains(key))
            throw std::runtime_error(std::format("{}: required key '{}' is missing", path, key));

    // Keys that only make sense in pairs.
    const auto pair_rule = [&](const char* a, const char* b) {
        if (entries.contains(a) != entries.contains(b))
            throw std::runtime_error(std::format("{}: '{}' and '{}' must be given together", path, a, b));
    };
    pair_rule("restitution_wall", "friction_wall");
    pair_rule("restitution_grain", "friction_grain");
    if (!entries.contains("restitution_wall")) p.wall = p.obstacle;
    if (entries.contains("injection_spread") && !entries.contains("injection_x") && !entries.contains("species_injection_x"))
        throw std::runtime_error(std::format("{}: 'injection_spread' requires 'injection_x' or 'species_injection_x'", path));
    if (entries.contains("injection_x") && entries.contains("species_injection_x"))
        throw std::runtime_error(std::format("{}: 'injection_x' and 'species_injection_x' exclude each other", path));
    if (p.mode == Mode::Dense && !p.grain)
        throw std::runtime_error(std::format(
            "{}: mode dense requires restitution_grain and friction_grain", path));

    // Species: one entry per species in each list given; masses and shares default to 1.
    if (!p.species_diameter.empty() || !p.species_mass.empty() || !p.species_fraction.empty()) {
        if (p.species_diameter.empty())
            throw std::runtime_error(std::format("{}: species_mass and species_fraction need species_diameter", path));
        const std::size_t n = p.species_diameter.size();
        if (p.species_mass.empty()) p.species_mass.assign(n, 1.0);
        if (p.species_fraction.empty()) p.species_fraction.assign(n, 1.0);
        if (p.species_mass.size() != n || p.species_fraction.size() != n)
            throw std::runtime_error(std::format("{}: species_diameter, species_mass and species_fraction must have the same number of entries", path));
        for (std::size_t i = 0; i < n; ++i)
            if (!(p.species_diameter[i] > 0.0) || !(p.species_mass[i] > 0.0) || !(p.species_fraction[i] > 0.0))
                throw std::runtime_error(std::format("{}: species diameters, masses and fractions must be > 0", path));
        if (n > 16) throw std::runtime_error(std::format("{}: at most 16 species", path));
    }
    if (!p.species_injection_x.empty()) {
        if (p.species_injection_x.size() != std::max<std::size_t>(1, p.species_diameter.size()) || p.species_diameter.empty())
            throw std::runtime_error(std::format("{}: species_injection_x needs species_diameter and one entry per species", path));
        for (const double x : p.species_injection_x)
            if (!(x >= 0.0)) throw std::runtime_error(std::format("{}: species_injection_x must be >= 0", path));
    }

    // Species contact coefficients: pairs of lists with one entry per species.
    {
        pair_rule("species_restitution", "species_friction");
        pair_rule("species_restitution_grain", "species_friction_grain");
        const bool any = entries.contains("species_restitution") || entries.contains("species_restitution_grain");
        if (any && p.species_diameter.empty())
            throw std::runtime_error(std::format("{}: species contact coefficients need species_diameter", path));
        const auto check = [&](const std::vector<double>& v, const char* key, double hi) {
            if (v.empty()) return;
            if (v.size() != p.species_diameter.size())
                throw std::runtime_error(std::format("{}: {} must have one entry per species ({})", path, key, p.species_diameter.size()));
            for (const double x : v)
                if (!(x >= 0.0 && x <= hi)) throw std::runtime_error(std::format("{}: {} must be in [0, {}]", path, key, hi));
        };
        check(p.species_restitution, "species_restitution", 1.0);
        check(p.species_restitution_grain, "species_restitution_grain", 1.0);
        check(p.species_friction, "species_friction", 2.0);
        check(p.species_friction_grain, "species_friction_grain", 2.0);
    }
    if (p.mode == Mode::Dense && !p.feed_rate)
        throw std::runtime_error(std::format("{}: mode dense requires feed_rate", path));
    if (p.mode == Mode::Dense && p.n_live == 0)
        throw std::runtime_error(std::format("{}: mode dense requires n_live (the most grains in the world at once)", path));
    if (p.mode == Mode::Dilute && p.feed_rate)
        throw std::runtime_error(std::format("{}: feed_rate is for dense mode", path));
    if (p.mode == Mode::Dilute && (entries.contains("rest_speed") || entries.contains("rest_window")))
        throw std::runtime_error(std::format("{}: rest_speed and rest_window are for dense mode", path));
    if (p.mode == Mode::Dilute && entries.contains("quiet_window"))
        throw std::runtime_error(std::format("{}: quiet_window is for dense mode", path));

    // Static shapes (optional).
    if (!p.shapes_file) {
        for (const char* k : {"hopper_fill", "hopper_settle_time", "bins_file"})
            if (entries.contains(k)) throw std::runtime_error(std::format("{}: '{}' needs shapes_file", path, k));
    }
    if (p.shapes_file && p.output.collision_file)
        throw std::runtime_error(std::format("{}: collision_file cannot be used with shapes_file", path));
    if (entries.contains("hopper_settle_time") && !p.hopper_fill)
        throw std::runtime_error(std::format("{}: hopper_settle_time needs hopper_fill: true", path));
    if (p.hopper_fill) {
        if (p.mode != Mode::Dense) throw std::runtime_error(std::format("{}: hopper_fill is for dense mode", path));
        if (p.n_live != p.n_grains)
            throw std::runtime_error(std::format("{}: hopper_fill needs n_live equal to n_grains (all grains in the world, no re-injection)", path));
    }

    if (p.n_live > p.n_grains)
        throw std::runtime_error(std::format("{}: n_live ({}) exceeds n_grains ({})", path, p.n_live, p.n_grains));
    if (p.max_time < p.solver.time_step)
        throw std::runtime_error(std::format("{}: max_time must be at least one time_step", path));
    return p;
}

std::string dump_params(const Params& p) {
    std::string s;
    const auto kv = [&](const char* key, const std::string& v) { s += std::format("{}: {}\n", key, v); };
    const auto num = [](double v) { return format_double(v); };
    const auto boolean = [](bool v) { return std::string(v ? "true" : "false"); };

    s += "# Run\n";
    kv("obstacle_file", p.obstacle_file);
    kv("mode", to_string(p.mode));
    kv("n_grains", std::to_string(p.n_grains));
    // Only when set, so that the parameter hash of runs made before this key is unchanged.
    if (p.n_live != 0) kv("n_live", std::to_string(p.n_live));
    kv("seed", std::to_string(p.seed));
    kv("max_time", num(p.max_time));
    s += "# Geometry\n";
    kv("entry_zone", num(p.entry_zone));
    kv("exit_zone", num(p.exit_zone));
    if (p.injection_x) {
        kv("injection_x", num(*p.injection_x));
        kv("injection_spread", num(p.injection_spread));
    }
    if (!p.species_injection_x.empty()) {   // only when set: the hash of earlier runs is unchanged
        std::string l;
        for (const double x : p.species_injection_x) l += (l.empty() ? "" : " ") + num(x);
        kv("species_injection_x", l);
        kv("injection_spread", num(p.injection_spread));
    }
    if (p.shapes_file) {   // only when set: the hash of runs without shapes is unchanged
        kv("shapes_file", *p.shapes_file);
        if (p.hopper_fill) {
            kv("hopper_fill", boolean(true));
            kv("hopper_settle_time", num(p.hopper_settle_time));
        }
    }
    if (p.feed_rate) kv("feed_rate", num(*p.feed_rate));
    if (p.mode == Mode::Dense && p.rest_window > 0.0) {   // only when set: the hash of earlier dense runs is unchanged
        kv("rest_speed", num(p.rest_speed));
        kv("rest_window", num(p.rest_window));
    }
    if (p.mode == Mode::Dense && p.quiet_window > 0.0) kv("quiet_window", num(p.quiet_window));   // only when set
    // Only when set, so that the parameter hash of runs made before these keys is unchanged.
    if (!p.species_diameter.empty()) {
        const auto list_of = [&](const std::vector<double>& v) {
            std::string l;
            for (const double x : v) l += (l.empty() ? "" : " ") + num(x);
            return l;
        };
        kv("species_diameter", list_of(p.species_diameter));
        kv("species_mass", list_of(p.species_mass));
        kv("species_fraction", list_of(p.species_fraction));
        if (!p.species_restitution.empty()) {
            kv("species_restitution", list_of(p.species_restitution));
            kv("species_friction", list_of(p.species_friction));
        }
        if (!p.species_restitution_grain.empty()) {
            kv("species_restitution_grain", list_of(p.species_restitution_grain));
            kv("species_friction_grain", list_of(p.species_friction_grain));
        }
    }
    if (!p.sample_depths.empty()) {
        std::string list;
        for (const double d : p.sample_depths) list += (list.empty() ? "" : " ") + num(d);
        kv("sample_depths", list);
    }
    s += "# Contacts\n";
    kv("restitution_obstacle", num(p.obstacle.restitution));
    kv("friction_obstacle", num(p.obstacle.friction));
    kv("restitution_wall", num(p.wall.restitution));
    kv("friction_wall", num(p.wall.friction));
    if (p.grain) {
        kv("restitution_grain", num(p.grain->restitution));
        kv("friction_grain", num(p.grain->friction));
    }
    kv("rolling_resistance", num(p.rolling_resistance));
    // Only when set, so that the parameter hash of runs made before these keys is unchanged.
    if (p.plate_damping != 0.0) kv("plate_damping", num(p.plate_damping));
    if (p.plate_angular_damping != 0.0) kv("plate_angular_damping", num(p.plate_angular_damping));
    s += "# Solver\n";
    kv("time_step", num(p.solver.time_step));
    kv("sub_steps", std::to_string(p.solver.sub_steps));
    kv("restitution_threshold", num(p.solver.restitution_threshold));
    kv("length_units_per_meter", num(p.solver.length_units_per_meter));
    kv("restitution_iterations", std::to_string(p.solver.restitution_iterations));
    kv("restitution_propagation", boolean(p.solver.restitution_propagation));
    kv("contact_hertz", num(p.solver.contact_hertz));
    kv("contact_damping_ratio", num(p.solver.contact_damping_ratio));
    kv("contact_speed", num(p.solver.contact_speed));
    kv("maximum_linear_speed", num(p.solver.maximum_linear_speed));
    kv("continuous", boolean(p.solver.continuous));
    kv("workers", std::to_string(p.solver.workers));
    s += "# Output\n";
    kv("output_dir", p.output.output_dir);
    kv("log_file", p.output.log_file);
    kv("trajectory_file", p.output.trajectory_file);
    // Only when not the default, so that the parameter hash of older runs is unchanged.
    if (p.output.trajectory_format != TrajectoryFormat::Text)
        kv("trajectory_format", to_string(p.output.trajectory_format));
    kv("frame_interval", std::to_string(p.output.frame_interval));
    if (p.output.collision_file) kv("collision_file", *p.output.collision_file);
    if (p.output.trap_file) {
        kv("trap_file", *p.output.trap_file);
        kv("trap_radius", format_double(p.output.trap_radius));
    }
    if (p.output.state_file) kv("state_file", *p.output.state_file);
    if (p.output.bins_file) kv("bins_file", *p.output.bins_file);
    return s;
}

}  // namespace hg
