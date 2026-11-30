#include "species.hpp"

#include <algorithm>
#include <cmath>

namespace hg {

double Species::density() const {
    constexpr double pi = 3.14159265358979323846;
    if (diameter == 1.0 && mass == 1.0) return 4.0 / pi;
    const double r = radius();
    return mass / (pi * r * r);
}

std::vector<Species> species_list(const Params& p) {
    std::vector<Species> out;
    if (p.species_diameter.empty()) {
        out.push_back({});
        return out;
    }
    double total = 0.0;
    for (const double f : p.species_fraction) total += f;
    const bool custom = !p.species_restitution.empty() || !p.species_restitution_grain.empty();
    for (std::size_t i = 0; i < p.species_diameter.size(); ++i) {
        Species s;
        s.diameter = p.species_diameter[i];
        s.mass = p.species_mass[i];
        s.fraction = p.species_fraction[i] / total;
        s.index = static_cast<int>(i);
        s.custom = custom;
        s.obstacle = p.obstacle;
        s.grain = p.grain.value_or(ContactPair{});
        if (!p.species_restitution.empty()) s.obstacle = {p.species_restitution[i], p.species_friction[i]};
        if (!p.species_restitution_grain.empty()) s.grain = {p.species_restitution_grain[i], p.species_friction_grain[i]};
        out.push_back(s);
    }
    return out;
}

int species_of(const std::vector<Species>& species, long id) {
    if (species.size() == 1) return 0;
    constexpr double phi = 0.6180339887498949;
    double u = (static_cast<double>(id) + 0.5) * phi;
    u -= std::floor(u);
    double cum = 0.0;
    for (std::size_t i = 0; i < species.size(); ++i) {
        cum += species[i].fraction;
        if (u < cum) return static_cast<int>(i);
    }
    return static_cast<int>(species.size()) - 1;
}

double max_radius(const std::vector<Species>& species) {
    double r = 0.0;
    for (const auto& s : species) r = std::max(r, s.radius());
    return r;
}

}  // namespace hg
