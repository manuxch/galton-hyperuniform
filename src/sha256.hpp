/// \file sha256.hpp
/// \brief SHA-256 (FIPS 180-4), used for sha256_body of the obstacle files. No external dependency.
///
/// Taken from hyperuniform2D 2.2.0 (MIT licence, same author), so that the generator and the
/// simulator compute the digest with the same code.

#pragma once

#include <string>
#include <string_view>

namespace hg {

/// SHA-256 of a byte string, as 64 lowercase hexadecimal digits.
[[nodiscard]] std::string sha256_hex(std::string_view data);

}  // namespace hg
