#pragma once
#include <cstddef>
#include <iosfwd>
#include <stdexcept>
#include <string>
#include <vector>

namespace drain {

using Index = std::size_t;

enum class Role { inlet, junction, outlet };
enum class Shape { uniform, patch, cosine };

struct Node {
    std::string id;
    Role role;
    std::vector<Index> incoming;
    std::vector<Index> outgoing;
};

struct Reach {
    std::string id;
    Index from{};
    Index to{};
    Index cells{};
    double length{};
    double area{};
    double dispersion{};
    Index offset{};
    double width() const { return length / static_cast<double>(cells); }
    double volume() const { return area * width(); }
};

struct Initial {
    Index reach;
    Shape shape;
    double first;
    double second;
    double third;
};

struct Phase {
    double end;
    std::vector<double> flow;
    std::vector<double> source;
    // Per-reach target cell count for the mesh active during this phase.
    // A zero entry keeps the mesh inherited from the previous phase.
    std::vector<Index> remesh;
};

struct Site {
    std::string id;
    Index reach;
    double position;
    double threshold;
};

struct Scenario {
    std::vector<Node> nodes;
    std::vector<Reach> reaches;
    std::vector<Phase> phases;
    std::vector<Initial> initial;
    std::vector<Site> sites;
    Index cells{};
    // phase_cells[p][r] is the cell count of reach r while phase p advances.
    std::vector<std::vector<Index>> phase_cells;
    double sample_period{};
    double cfl{};
    Index max_steps{};
};

constexpr Index cell_limit = 240000;
constexpr Index sample_row_limit = 120000;

Scenario read_scenario(std::istream& source);
void seal_network(Scenario& scenario);
// Mutate the working geometry to one entry of the validated phase mesh
// schedule, recomputing reach cell counts, offsets and the total field size.
// Physical length, area and dispersion of every reach are untouched.
void apply_mesh(Scenario& scenario, const std::vector<Index>& cells);
std::vector<double> initial_field(const Scenario& scenario);
const char* role_name(Role role);

class ConfigError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

} // namespace drain
