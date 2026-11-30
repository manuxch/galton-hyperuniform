// When the simulator writes a progress line: every tenth of the grains finished, and once each time the channel becomes
// empty (not on every step while it stays empty: with a low feed rate the channel is empty between injections for most of a
// run, and a line per step made the logs of long dense runs tens of MB).
#pragma once

#include <algorithm>

namespace hg {

class ProgressGate {
public:
    explicit ProgressGate(int n_grains) : step_(std::max(1, n_grains / 10)) {}

    /// True when a progress line is due, given the grains finished so far and the grains inside the channel now.
    bool due(int finished, int active) {
        const bool became_empty = active == 0 && !empty_;
        empty_ = active == 0;
        if (finished >= last_ + step_ || became_empty) {
            last_ = finished;
            return true;
        }
        return false;
    }

private:
    int step_;
    int last_ = 0;
    bool empty_ = false;
};

}  // namespace hg
