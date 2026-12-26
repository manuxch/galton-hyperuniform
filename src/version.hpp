/// \file version.hpp
/// \brief Build provenance: program version, git hash and Box2D version.

#pragma once

#include <string>

namespace hg {

/// Program version (CMake project version), e.g. "1.0.0".
[[nodiscard]] std::string program_version();

/// git describe --always --dirty at build time, or "unknown".
[[nodiscard]] std::string git_hash();

/// Box2D version linked at run time, "major.minor.revision", plus " (double)" or " (single)".
[[nodiscard]] std::string box2d_version();

/// Aborts (throws std::runtime_error) if the Box2D library linked at run time is not the
/// version, or not the precision, the headers declared at compile time.
void check_box2d_version();

}  // namespace hg
