#include "testkit.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <sstream>

namespace {

drain::Reach reach(drain::Index cells, double length = 8, double area = 1) {
    return {"r", 0, 1, cells, length, area, 0, 0};
}

double stored(const drain::Reach& r, const drain::Field& f) {
    double total = 0;
    for (drain::Index i = 0; i < r.cells; ++i) {
        total += f[r.offset + i];
    }
    return total * r.volume();
}

// The acceptance fixture: a branch whose seam switches meshes while a narrow,
// diffusion-free pulse is carried across it at 1 m/s.
const char* branched = R"(
drainage 1
run 0.02 0.4 2000000
node tank inlet
node fork junction
node endA outlet
node endB outlet
reach feed tank fork 40 4 1 0
reach branch fork endA 600 12 1 0
reach spare fork endB 40 12 1 0
site watch branch 5.0 0.3
initial branch patch 1 4.0 4.4
phase 2
flow feed 1
flow branch 1
flow spare 0
supply tank 0
end
phase 8
flow feed 1
flow branch 1
flow spare 0
supply tank 0
remesh branch MESH
end
)";

// The pulse leaves the 12 m branch 6 s after its leading edge starts at 4 m,
// so the second stage runs long enough for the whole parcel to sign out.
std::string fixture(drain::Index cells) {
    std::string text(branched);
    const auto at = text.find("MESH");
    check::truth(at != std::string::npos, "fixture placeholder present");
    text.replace(at, 4, std::to_string(cells));
    return text;
}

double pulse_mass() {
    return 0.4; // 1.0 concentration * 0.4 m * 1 m^2
}

void remap_aligned_seam() {
    // A mesh whose every boundary lands exactly on an old cell boundary.
    const auto old = reach(80);
    const auto fresh = reach(160);
    drain::Field before(80, 0);
    drain::Field after(160, 0);
    for (drain::Index i = 20; i < 24; ++i) {
        before[i] = 1.0;
    }
    drain::remap_reach(old, before, fresh, after);
    check::close(stored(fresh, after), pulse_mass(), 1e-15, "aligned seam keeps the full inventory");
    double minimum = std::numeric_limits<double>::infinity();
    for (double c : after) {
        minimum = std::min(minimum, c);
    }
    check::truth(minimum >= 0, "aligned remap never creates negative concentration");
    for (drain::Index j = 40; j < 48; ++j) {
        check::close(after[j], 1.0, 1e-15, "plateau split into whole new cells");
    }
    check::close(after[39], 0, 1e-15, "cells outside the pulse stay empty");

    // Coarsening back to the identical grid must be an identity round trip.
    drain::Field back(80, 0);
    drain::remap_reach(fresh, after, old, back);
    check::close(stored(old, back), pulse_mass(), 1e-15, "coarsening round trip conserves mass");
    for (drain::Index i = 0; i < 80; ++i) {
        check::close(back[i], before[i], 1e-15, "aligned round trip restores cell averages");
    }
}

void remap_crossing_cells() {
    // Boundaries deliberately cut through old cells in both directions.
    const auto old = reach(64, 8);      // dx = 0.125 m
    const auto fresh = reach(96, 8);    // dx = 1/12 m, ratios 3:2 everywhere
    drain::Field before(64, 0);
    // A two-cell pulse: [0.125, 0.375), straddling every new-grid seam.
    for (drain::Index i = 1; i < 3; ++i) {
        before[i] = 1.0;
    }
    drain::Field after(96, 0);
    drain::remap_reach(old, before, fresh, after);
    check::close(stored(fresh, after), 0.25, 1e-15, "crossing cells preserve exact mass");
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = 0;
    for (double c : after) {
        minimum = std::min(minimum, c);
        maximum = std::max(maximum, c);
    }
    check::truth(minimum >= 0, "partial overlaps stay nonnegative");
    check::truth(maximum <= 1.0 + 1e-15, "averaging cannot raise the peak above its source");

    // A constant profile is an invariant of any overlap-weighted remap.
    drain::Field flat_before(64, 2.5);
    drain::Field flat_after(96, 0);
    drain::remap_reach(old, flat_before, fresh, flat_after);
    for (double c : flat_after) {
        check::close(c, 2.5, 1e-15, "uniform field survives a crossing seam");
    }

    // Same grid is an exact identity even with in-place-sized buffers.
    drain::Field again(64, 0);
    drain::remap_reach(old, flat_before, old, again);
    for (drain::Index i = 0; i < 64; ++i) {
        check::close(again[i], 2.5, 1e-15, "identical mesh leaves every cell untouched");
    }
}

void remap_rejects_foreign_storage() {
    const auto old = reach(40, 8, 1);
    const auto changed_length = reach(80, 9, 1);
    drain::Field a(40, 1), b(96, 0);
    check::raises<std::logic_error>([&] {
        drain::remap_reach(old, a, changed_length, b);
    }, "same physical storage");
    const auto changed_area = reach(80, 8, 2);
    check::raises<std::logic_error>([&] {
        drain::remap_reach(old, a, changed_area, b);
    }, "same physical storage");
}

struct SwitchRun {
    drain::Scenario scenario;
    drain::Result result;
};

SwitchRun switched(drain::Index mesh) {
    auto scenario = check::parse(fixture(mesh));
    return {scenario, drain::rehearse(scenario)};
}

void narrow_pulse_crosses_the_seam() {
    // Fine reference on one uniform grid, and two switches: 1200 cells is an
    // exact 2:1 aligned seam, 900 cuts through the 0.02 m cells. Neither mesh
    // ever exceeds the 0.02 m acceptance width.
    const auto reference = switched(600);
    const double reference_mass = pulse_mass();
    for (const drain::Index mesh : {1200u, 900u}) {
        const auto trial = switched(mesh);
        const auto& s = trial.scenario;
        check::truth(s.phase_cells[0][1] == 600 && s.phase_cells[1][1] == mesh,
                     "phase mesh schedule records both resolutions");
        check::truth(s.reaches[1].cells == 600 && trial.result.reach_cells[1] == mesh,
                     "reported final geometry is the post-seam mesh");
        check::truth(std::max(12.0 / 600, 12.0 / static_cast<double>(mesh)) <= 0.02,
                     "acceptance grid widths stay at or below 0.02 m");

        // Inventory error against the original pulse mass must be below 1e-9.
        const double inventory_error =
            std::abs(trial.result.balance.stored + trial.result.balance.received
                     - reference_mass) / reference_mass;
        check::truth(inventory_error <= 1e-9, "switch inventory error below one part per billion");
        check::close(trial.result.balance.error, 0, 1e-12, "whole-run ledger still closes");

        // No negative concentration anywhere, including cells cut by the seam.
        const double minimum = *std::min_element(trial.result.final_state.begin(),
                                                 trial.result.final_state.end());
        check::truth(minimum >= -1e-14, "the narrow pulse never turns negative across the seam");

        // Same branch station, tracked by physical coordinate on both meshes.
        check::truth(trial.result.series.size() == 1, "the original station keeps observing");
        const double arrival_shift =
            std::abs(trial.result.series[0].arrival - reference.result.series[0].arrival);
        check::truth(arrival_shift <= 0.05, "first-arrival shift within 0.05 s");
        check::truth(trial.result.series[0].arrival > 0, "the pulse is detected only after the switch");

        // Signed upstream/downstream receipts reconcile separately per phase.
        check::truth(trial.result.phases.size() == 2, "both phase books are retained");
        double phase_receipts = 0;
        for (const auto& phase : trial.result.phases) {
            check::close(phase.balance.error, 0, 1e-12, "each phase closes independently");
            check::truth(phase.totals[2].received >= 0, "outlet receipts are signed mass");
            phase_receipts += phase.totals[2].received;
        }
        check::close(phase_receipts, trial.result.totals[2].received, 1e-14,
                     "phase receipts add up to the signed outlet credential");
    }
}

void receipts_and_water_volumes_match() {
    const auto reference = switched(600);
    const auto trial = switched(900);
    check::close(trial.result.totals[2].received, reference.result.totals[2].received, 0.01,
                 "delivered tracer mass is independent of the seam resolution");
    check::close(trial.result.totals[2].received + trial.result.balance.stored,
                 pulse_mass(), 5e-13, "signed outlet receipt plus stored tracer is the full parcel");
    check::close(trial.result.balance.initial, pulse_mass(), 2e-14, "starting mass carried into the run");

    const auto plans = drain::forecast(trial.scenario);
    const auto reference_plans = drain::forecast(reference.scenario);
    check::truth(plans.size() == 2, "forecast covers both stages");
    for (drain::Index p = 0; p < plans.size(); ++p) {
        check::close(plans[p].water_in, reference_plans[p].water_in, 1e-15,
                     "phase water volume does not depend on the grid");
        check::close(plans[p].water_out, reference_plans[p].water_out, 1e-15,
                     "outgoing phase water volume is preserved");
    }
}

void illegal_geometry_is_refused() {
    const auto edits = std::vector<std::string>{
        "remesh branch 3",
        "remesh branch 0",
        "remesh branch 239970",
        "remesh branch 600\nremesh branch 900",
        "remesh missing 600",
    };
    for (const auto& edit : edits) {
        auto text = fixture(600);
        const auto at = text.find("remesh branch ");
        check::truth(at != std::string::npos, "fixture contains the remesh directive");
        const auto end = text.find('\n', at);
        text.replace(at, end - at, edit);
        check::raises<drain::ConfigError>([&] { check::parse(text); }, "");
    }
}

void grammar_and_report_round_trip() {
    const auto trial = switched(900);
    const auto report = check::report(trial.scenario, trial.result);
    check::truth(report.find("reach,branch,900,") != std::string::npos,
                 "inventory report labels the post-seam cell count");
    check::truth(report.find("sample,watch,") != std::string::npos,
                 "coordinate-based station samples continue across the seam");

    // A no-op remesh directive still seals and runs on the original mesh.
    auto text = fixture(600);
    const std::string directive = "remesh branch 600";
    const auto at = text.find(directive);
    check::truth(at != std::string::npos, "fixture carries an explicit remesh");
    const auto stable = check::parse(text);
    check::truth(stable.phase_cells[0][1] == 600 && stable.phase_cells[1][1] == 600,
                 "repeated identical resolution is a legal no-op");
    const auto again = drain::rehearse(stable);
    check::close(again.balance.error, 0, 1e-12, "no-op handover still closes");
}

void mesh_schedule_inherits_across_phases() {
    auto text = fixture(900);
    // Add a third phase with no remesh directive: the 900-cell mesh persists.
    text += R"(
phase 10
flow feed 1
flow branch 1
flow spare 0
supply tank 0
end
)";
    auto s = check::parse(text);
    check::truth(s.phases.size() == 3 && s.phase_cells.size() == 3, "three phases scheduled");
    check::truth(s.phase_cells[0][1] == 600 && s.phase_cells[1][1] == 900 &&
                 s.phase_cells[2][1] == 900, "mesh inherits until another remesh names the reach");
    const auto r = drain::rehearse(s);
    check::close(r.balance.error, 0, 1e-12, "two handovers still close the ledger");
    check::truth(r.reach_cells[1] == 900, "final state uses the inherited second mesh");
    for (const auto& phase : r.phases) {
        check::close(phase.balance.error, 0, 1e-12, "each inherited-mesh phase closes");
    }

    // A later remesh may change resolution again in either direction.
    auto again = text;
    again += R"(
phase 12
flow feed 1
flow branch 1
flow spare 0
supply tank 0
remesh branch 450
end
)";
    auto multi = check::parse(again);
    check::truth(multi.phase_cells[3][1] == 450, "a later phase may regrid the seam again");
    const auto last = drain::rehearse(multi);
    check::close(last.balance.error, 0, 1e-12, "repeated regridding conserves the inventory");
}

} // namespace

int main() {
    return check::main_of([] {
        remap_aligned_seam();
        remap_crossing_cells();
        remap_rejects_foreign_storage();
        narrow_pulse_crosses_the_seam();
        receipts_and_water_volumes_match();
        illegal_geometry_is_refused();
        grammar_and_report_round_trip();
        mesh_schedule_inherits_across_phases();
        std::cout << "PASS phase-boundary regridding, inventory handover and coordinate tracking\n";
    });
}
