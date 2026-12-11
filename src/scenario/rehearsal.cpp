#include "drain/engine.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <utility>

namespace drain {
namespace {

bool same_time(double a, double b) {
    const double scale = std::max({1.0, std::abs(a), std::abs(b)});
    return std::abs(a - b) <= 8 * std::numeric_limits<double>::epsilon() * scale;
}

class Calendar {
public:
    explicit Calendar(double period) : period_(period) {}

    double target(double end) const {
        const double next = static_cast<double>(serial_) * period_;
        return same_time(end, next) ? end : std::min(next, end);
    }

    void visited(double now) {
        const double next = static_cast<double>(serial_) * period_;
        if (same_time(now, next)) {
            ++serial_;
        }
    }
private:
    double period_;
    Index serial_{1};
};

void checked(const Closure& c) {
    const double scale = std::max({1.0, c.initial, c.supplied, c.received, c.stored});
    if (!std::isfinite(c.error) || std::abs(c.error) > 5e-10 * scale) {
        throw std::runtime_error("rehearsal mass closure exceeded its tolerance");
    }
}

class Rehearsal {
public:
    explicit Rehearsal(const Scenario& scenario)
        : definition_(scenario), work_(scenario),
          current_(initial_field(work_)),
          integrator_(std::in_place, work_),
          book_(work_, current_), observer_(work_),
          calendar_(work_.sample_period) {
        observer_.capture(0, current_);
    }

    Result run() {
        Result result;
        for (Index p = 0; p < work_.phases.size(); ++p) {
            if (p > 0) {
                switch_mesh(p);
            }
            const Index before = steps_;
            run_phase(work_.phases[p]);
            const auto balance = book_.close(current_);
            checked(balance);
            verify_segment(work_.phases[p],
                           result.phases.empty() ? nullptr : &result.phases.back());
            result.phases.push_back({work_.phases[p].end, steps_ - before,
                                     balance, book_.nodes()});
        }
        result.steps = steps_;
        result.cells = work_.cells;
        result.time = time_;
        result.balance = book_.close(current_);
        result.totals = book_.nodes();
        result.series = observer_.take_series();
        result.inventory = book_.reach_inventory(current_);
        result.reach_cells.reserve(work_.reaches.size());
        result.reach_offsets.reserve(work_.reaches.size());
        for (const auto& reach : work_.reaches) {
            result.reach_cells.push_back(reach.cells);
            result.reach_offsets.push_back(reach.offset);
        }
        result.final_state = std::move(current_);
        return result;
    }

private:
    const Scenario& definition_;
    Scenario work_;
    Field current_;
    std::optional<Integrator> integrator_;
    Account book_;
    Observer observer_;
    Calendar calendar_;
    Index steps_{};
    double time_{};

    // Hand the tracer stored in the old mesh to the new mesh. Both meshes
    // describe the same physical reaches, so their inventories must agree.
    void switch_mesh(Index phase) {
        const auto old_reaches = work_.reaches;
        const auto old_inventory = book_.reach_inventory(current_);
        apply_mesh(work_, definition_.phase_cells[phase]);

        Field remapped(work_.cells, 0);
        for (Index r = 0; r < work_.reaches.size(); ++r) {
            remap_reach(old_reaches[r], current_, work_.reaches[r], remapped);
        }
        current_ = std::move(remapped);

        // The ledger and the monitors follow the physical coordinates; only
        // the discretization they read changes.
        book_.rebind(work_);
        observer_.rebind(work_);
        integrator_.emplace(work_);

        const auto new_inventory = book_.reach_inventory(current_);
        double scale = 0;
        for (double mass : old_inventory) {
            scale = std::max(scale, std::abs(mass));
        }
        for (Index r = 0; r < old_inventory.size(); ++r) {
            if (std::abs(new_inventory[r] - old_inventory[r]) > 1e-12 * std::max(1.0, scale)) {
                throw std::runtime_error("tracer inventory was not conserved across the mesh handover");
            }
        }
    }

    void advance_to(const Phase& phase, double target, double limit) {
        while (time_ < target) {
            if (steps_ == work_.max_steps) {
                throw std::runtime_error("global step budget exhausted before requested end");
            }
            const double remaining = target - time_;
            const double dt = std::min(remaining, limit);
            if (!(time_ + dt > time_)) {
                throw std::runtime_error("stable time step cannot advance the simulation clock");
            }
            const auto& moved = integrator_->step(current_, phase, dt);
            book_.advance(moved);
            ++steps_;
            time_ = dt == remaining ? target : time_ + dt;
        }
    }

    void verify_segment(const Phase& phase, const PhaseResult* previous) const {
        const auto current = book_.nodes();
        if (previous && current.size() != previous->totals.size()) {
            throw std::logic_error("boundary ledger resized during rehearsal");
        }
        const double duration = phase.end - (previous ? previous->end : 0);
        for (Index i = 0; i < work_.nodes.size(); ++i) {
            const NodeTotal old = previous ? previous->totals[i] : NodeTotal{};
            if (current[i].received < old.received - 1e-12) {
                throw std::runtime_error("nonmonotonic outlet mass at " + work_.nodes[i].id);
            }
            if (work_.nodes[i].role != Role::inlet) {
                continue;
            }
            double water = 0;
            for (const auto edge : work_.nodes[i].outgoing) {
                water += phase.flow[edge];
            }
            const double supplied = current[i].supplied - old.supplied;
            const double expected = water * duration * phase.source[i];
            const double tolerance = 5e-10 * std::max({1.0, expected, current[i].supplied});
            if (std::abs(supplied - expected) > tolerance) {
                throw std::runtime_error("inlet receipt does not integrate the declared phase at " + work_.nodes[i].id);
            }
        }
    }

    void run_phase(const Phase& phase) {
        const double limit = integrator_->step_limit(phase);
        while (time_ < phase.end) {
            const double milestone = work_.sites.empty() ? phase.end : calendar_.target(phase.end);
            advance_to(phase, milestone, limit);
            observer_.capture(milestone, current_);
            calendar_.visited(milestone);
        }
    }
};

} // namespace

Result rehearse(const Scenario& scenario) {
    return Rehearsal(scenario).run();
}

} // namespace drain
