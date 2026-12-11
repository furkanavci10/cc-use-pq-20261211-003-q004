#include "drain/engine.hpp"

#include <cmath>
#include <stdexcept>

namespace drain {

void remap_reach(const Reach& from, const Field& old_state,
                 const Reach& to, Field& new_state) {
    if (from.length != to.length || from.area != to.area) {
        throw std::logic_error("remap can only regrid the same physical storage");
    }
    if (old_state.size() < from.offset + from.cells ||
        new_state.size() < to.offset + to.cells) {
        throw std::logic_error("remap field slices do not match the reaches");
    }
    const double length = from.length;
    const double tolerance = 1e-12 * std::max(1.0, length);
    const auto edge = [length, tolerance](Index k, Index count) {
        if (k == 0) {
            return 0.0;
        }
        if (k == count) {
            return length;
        }
        const double boundary = length * static_cast<double>(k) / static_cast<double>(count);
        // Snap only a seam that lands on the shared physical endpoint, so an
        // aligned grid transfers whole cells despite rounded division.
        return std::abs(length - boundary) <= tolerance ? length : boundary;
    };

    Index old_index = 0;
    double old_left = 0;
    double old_right = edge(1, from.cells);
    for (Index j = 0; j < to.cells; ++j) {
        const double new_left = edge(j, to.cells);
        const double new_right = edge(j + 1, to.cells);
        double accumulated = 0;
        double overlap_total = 0;
        while (old_index < from.cells) {
            const double left = std::max(new_left, old_left);
            const double right = std::min(new_right, old_right);
            const double overlap = right - left;
            if (overlap > 0) {
                accumulated += overlap * old_state[from.offset + old_index];
                overlap_total += overlap;
            }
            if (old_right >= new_right - tolerance) {
                break;
            }
            ++old_index;
            old_left = old_right;
            old_right = edge(old_index + 1, from.cells);
        }
        if (overlap_total <= 0) {
            throw std::logic_error("remap produced an empty new cell");
        }
        new_state[to.offset + j] = accumulated / overlap_total;
    }
}

} // namespace drain
