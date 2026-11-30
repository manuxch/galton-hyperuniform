#include "version.hpp"

#include <format>
#include <stdexcept>

#include <box2d/box2d.h>

#include "box2d_util.hpp"
#include "git_version.hpp"

static_assert(B2_VERSION_MAJOR == 3 && B2_VERSION_MINOR == 2,
              "hyperGalton2D requires Box2D 3.2: field names changed with respect to 3.1");

namespace hg {

std::string program_version() { return HG_VERSION; }

std::string git_hash() { return HG_GIT_HASH; }

std::string box2d_version() {
    const b2Version v = b2GetVersion();
    return std::format("{}.{}.{} ({})", v.major, v.minor, v.revision, b2IsDoublePrecision() ? "double" : "single");
}

void check_box2d_version() {
    const b2Version v = b2GetVersion();
    if (v.major != B2_VERSION_MAJOR || v.minor != B2_VERSION_MINOR || v.revision != B2_VERSION_REVISION)
        throw std::runtime_error(std::format(
            "Box2D headers are {}.{}.{} but the linked library is {}", B2_VERSION_MAJOR,
            B2_VERSION_MINOR, B2_VERSION_REVISION, box2d_version()));
    if (b2IsDoublePrecision() != k_double_positions)
        throw std::runtime_error(std::format("Box2D headers use {} positions but the linked library is {}",
                                             k_double_positions ? "double" : "single", box2d_version()));
}

}  // namespace hg
