#include "contact_model.hpp"

#include <algorithm>

namespace hg {

namespace {

constexpr auto grain_id = static_cast<std::uint64_t>(Material::Grain);

constexpr std::uint64_t k_species_bit = std::uint64_t{1} << 63;   ///< Grain with per-species coefficients

bool is_grain(std::uint64_t m) { return m == grain_id || (m & k_species_bit) != 0; }

std::uint64_t quantise(double v, double hi) {
    return static_cast<std::uint64_t>(std::llround(std::clamp(v, 0.0, hi) / hi * 65535.0));
}
double dequantise(std::uint64_t q, double hi) { return static_cast<double>(q) / 65535.0 * hi; }

/// Grain-grain value stored in a species material id: restitution in bits 16-31, friction in bits 32-47.
float stored_grain_value(std::uint64_t m, bool restitution) {
    return restitution ? static_cast<float>(dequantise((m >> 16) & 0xFFFF, 1.0)) : static_cast<float>(dequantise((m >> 32) & 0xFFFF, 2.0));
}

/// Value of the contact between a grain and the other shape.
float pair_value(float a, std::uint64_t ma, float b, std::uint64_t mb, bool restitution) {
    const bool ga = is_grain(ma), gb = is_grain(mb);
    if (ga && gb) {
        if (!(ma & k_species_bit) && !(mb & k_species_bit)) return a;  // both carry the grain–grain value
        return 0.5f * (stored_grain_value(ma, restitution) + stored_grain_value(mb, restitution));
    }
    if (ga) return (ma & k_species_bit) ? a : b;   // a species grain carries its own value against obstacles and walls
    if (gb) return (mb & k_species_bit) ? b : a;
    return std::max(a, b);  // no grain: static shapes never touch each other
}

b2SurfaceMaterial material(const ContactPair& c, Material id, double rolling = 0.0) {
    b2SurfaceMaterial m = b2DefaultSurfaceMaterial();
    m.restitution = static_cast<float>(c.restitution);
    m.friction = static_cast<float>(c.friction);
    m.rollingResistance = static_cast<float>(rolling);
    m.userMaterialId = static_cast<std::uint64_t>(id);
    return m;
}

}  // namespace

float mix_friction(float fa, std::uint64_t ma, float fb, std::uint64_t mb) { return pair_value(fa, ma, fb, mb, false); }

float mix_restitution(float ea, std::uint64_t ma, float eb, std::uint64_t mb) { return pair_value(ea, ma, eb, mb, true); }

b2SurfaceMaterial grain_material(const Params& p) {
    // In dilute mode grains never touch each other, so the grain–grain value is irrelevant.
    return material(p.grain.value_or(ContactPair{}), Material::Grain, p.rolling_resistance);
}

b2SurfaceMaterial grain_material(const Params& p, const Species& sp) {
    if (!sp.custom) return grain_material(p);
    b2SurfaceMaterial m = b2DefaultSurfaceMaterial();
    m.restitution = static_cast<float>(sp.obstacle.restitution);
    m.friction = static_cast<float>(sp.obstacle.friction);
    m.rollingResistance = static_cast<float>(p.rolling_resistance);
    m.userMaterialId = k_species_bit | (quantise(sp.grain.friction, 2.0) << 32) | (quantise(sp.grain.restitution, 1.0) << 16) |
                       static_cast<std::uint64_t>(sp.index);
    return m;
}

b2SurfaceMaterial obstacle_material(const Params& p) { return material(p.obstacle, Material::Obstacle); }

b2SurfaceMaterial wall_material(const Params& p) { return material(p.wall, Material::Wall); }

b2WorldDef make_world_def(const SolverParams& s, double gravity) {
    b2SetLengthUnitsPerMeter(static_cast<float>(s.length_units_per_meter));
    b2WorldDef def = b2DefaultWorldDef();
    def.gravity = {0.0f, static_cast<float>(-gravity)};
    def.restitutionThreshold = static_cast<float>(s.restitution_threshold);
    def.restitutionIterations = s.restitution_iterations;
    def.enableRestitutionPropagation = s.restitution_propagation;
    def.contactHertz = static_cast<float>(s.contact_hertz);
    def.contactDampingRatio = static_cast<float>(s.contact_damping_ratio);
    def.contactSpeed = static_cast<float>(s.contact_speed);
    def.maximumLinearSpeed = static_cast<float>(s.maximum_linear_speed);
    def.enableContinuous = s.continuous;
    def.workerCount = s.workers;
    def.enableSleep = false;
    def.frictionCallback = mix_friction;
    def.restitutionCallback = mix_restitution;
    return def;
}

}  // namespace hg
