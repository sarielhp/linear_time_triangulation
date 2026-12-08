#include <triage/triage.hpp>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <vector>

// Only the public single-ring call is timed. Copy its finished triangles
// into Julia's one-based output buffer afterwards for independent checks.
extern "C" double time_triage(const double* xy, int n, int bounded, int* out) {
    try {
        std::vector<triage::Point> polygon;
        polygon.reserve(n);
        for (int i = 0; i < n; ++i)
            polygon.push_back({xy[2*i], xy[2*i+1]});
        using Clock = std::chrono::steady_clock;
        const auto start = Clock::now();
        const auto mesh = bounded ? triage::triangulate_bounded(polygon)
                                  : triage::triangulate(polygon);
        const auto stop = Clock::now();
        if (mesh.triangles.size() != static_cast<std::size_t>(n - 2))
            return -1;
        for (std::size_t i = 0; i < mesh.triangles.size(); ++i)
            for (int j = 0; j < 3; ++j)
                out[3*i+j] = static_cast<int>(mesh.triangles[i][j]) + 1;
        return std::chrono::duration<double>(stop-start).count();
    } catch (const std::exception& error) {
        std::fprintf(stderr, "Triage: %s\n", error.what());
        return -1;
    }
}
