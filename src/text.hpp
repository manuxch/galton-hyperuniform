/// \file text.hpp
/// \brief Strict parsing of numbers and small text helpers shared by the readers.

#pragma once

#include <cstdint>
#include <optional>
#include <string>
#include <string_view>

namespace hg {

/// Removes leading and trailing spaces and tabs.
[[nodiscard]] std::string_view trim(std::string_view s);

/// Parses the whole of `s` as a finite double (C locale). nullopt if `s` is empty, has trailing
/// characters, or is not finite.
[[nodiscard]] std::optional<double> parse_double(std::string_view s);

/// Parses the whole of `s` as a signed integer.
[[nodiscard]] std::optional<long long> parse_int(std::string_view s);

/// Parses the whole of `s` as a non-negative integer.
[[nodiscard]] std::optional<std::uint64_t> parse_uint(std::string_view s);

/// Shortest decimal representation that reads back as the same double.
[[nodiscard]] std::string format_double(double v);

}  // namespace hg
