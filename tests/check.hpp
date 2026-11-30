// Minimal test helpers: count failures and report them, no framework.
#pragma once

#include <iostream>
#include <stdexcept>
#include <string>

inline int g_failures = 0;

#define CHECK(cond)                                                                       \
    do {                                                                                  \
        if (!(cond)) {                                                                    \
            ++g_failures;                                                                 \
            std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK failed: " #cond "\n";    \
        }                                                                                 \
    } while (0)

/// Runs `f`, expecting std::runtime_error whose message contains `fragment`.
template <class F>
void expect_error(const std::string& label, const std::string& fragment, F&& f) {
    try {
        f();
        ++g_failures;
        std::cerr << label << ": expected an error containing '" << fragment << "', got none\n";
    } catch (const std::runtime_error& e) {
        if (std::string(e.what()).find(fragment) == std::string::npos) {
            ++g_failures;
            std::cerr << label << ": error '" << e.what() << "' does not contain '" << fragment << "'\n";
        }
    }
}

inline int report(const char* name) {
    if (g_failures == 0) std::cout << name << ": all checks passed\n";
    else std::cerr << name << ": " << g_failures << " failure(s)\n";
    return g_failures == 0 ? 0 : 1;
}
