// Progress gate (progress.hpp): a line every tenth of the grains, and one per emptying of the channel, not one per step while
// it stays empty.
#include <iostream>

#include "check.hpp"
#include "progress.hpp"

int main() {
    {   // channel empty for many steps between injections: one line when it empties, none while it stays empty
        hg::ProgressGate g(2000);
        CHECK(!g.due(0, 1));
        CHECK(g.due(1, 0));
        int lines = 0;
        for (int i = 0; i < 1000; ++i) lines += g.due(1, 0);
        CHECK(lines == 0);
        CHECK(!g.due(1, 1));
        CHECK(g.due(2, 0));      // empties again
        CHECK(!g.due(2, 0));
    }
    {   // a line every tenth of the grains, with the channel never empty
        hg::ProgressGate g(2000);
        int lines = 0;
        for (int f = 0; f <= 2000; ++f) lines += g.due(f, 5);
        CHECK(lines == 10);
    }
    {   // the end of a run (all done, nothing inside) is always reported once
        hg::ProgressGate g(10);
        for (int f = 0; f < 10; ++f) g.due(f, 3);
        CHECK(g.due(10, 0));
        CHECK(!g.due(10, 0));
    }
    {   // an empty channel at the start, before the first injection, gives one line, as before
        hg::ProgressGate g(100);
        CHECK(g.due(0, 0));
        CHECK(!g.due(0, 0));
    }
    if (g_failures) std::cerr << g_failures << " failure(s)\n";
    return g_failures ? 1 : 0;
}
