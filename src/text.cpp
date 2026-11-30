#include "text.hpp"

#include <charconv>
#include <cmath>
#include <format>

namespace hg {

std::string_view trim(std::string_view s) {
    const auto first = s.find_first_not_of(" \t");
    if (first == std::string_view::npos) return {};
    const auto last = s.find_last_not_of(" \t");
    return s.substr(first, last - first + 1);
}

namespace {
template <class T>
std::optional<T> parse_whole(std::string_view s) {
    if (s.empty()) return std::nullopt;
    // from_chars rejects a leading '+'; accept it for numbers written by hand.
    if (s.front() == '+') s.remove_prefix(1);
    T v{};
    const auto [ptr, ec] = std::from_chars(s.data(), s.data() + s.size(), v);
    if (ec != std::errc{} || ptr != s.data() + s.size()) return std::nullopt;
    return v;
}
}  // namespace

std::optional<double> parse_double(std::string_view s) {
    const auto v = parse_whole<double>(s);
    if (!v || !std::isfinite(*v)) return std::nullopt;
    return v;
}

std::optional<long long> parse_int(std::string_view s) { return parse_whole<long long>(s); }

std::optional<std::uint64_t> parse_uint(std::string_view s) {
    if (!s.empty() && s.front() == '-') return std::nullopt;
    return parse_whole<std::uint64_t>(s);
}

std::string format_double(double v) { return std::format("{}", v == 0.0 ? 0.0 : v); }

}  // namespace hg
