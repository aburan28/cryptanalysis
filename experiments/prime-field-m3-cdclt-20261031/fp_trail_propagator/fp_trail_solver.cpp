// Dev-scale F_p trail theory propagator for the prime-field m3 CDCL(T)
// exponent screen (experiments/prime-field-m3-cdclt-20261031/).
//
// Source identity: this directory (fp_trail_propagator/), with its own
// compile receipt. The API lifecycle shell (trail, backtracking, external
// explanation clauses, model check, counters, caps) is ported in pattern
// from the source-bound binary-field precedent Q1421 (theory_solver.cpp,
// SHA-256 0a0d2c673e9484f4b217917ee306e7663140e4d4618d8bb0ed8dc91947d08bc6,
// CaDiCaL 3.0.1) per DEC-20261031-b51282; the F_p field layer and the
// semantic predicate are new (fp_field.hpp + Predicate::evaluate below).
//
// Protocol predicate bound here (PROTOCOL.md "Fixed semantic predicate"):
// - exactly-one abscissa selector per window (Sinz sequential encoding,
//   generated below; exhaustively checked through n=8 by the Rust truth
//   module and the landed oracle);
// - disjoint abscissa domains (instance validation at load);
// - recovered rational-lift signs and the exact target sign: a summand is
//   (window, x, sign); sign 0 binds the smaller square root of f(x), sign 1
//   the larger (oracle point_sign convention);
// - unsigned field/index range predicates (window words < p validated at
//   load; the comparator census lives in the Rust truth module);
// - two chained S3 relations through the intermediate point T = P0 + P1:
//   S3(x0, x1, xT) = 0 and S3(xT, x2, xQ) = 0;
// - the nonzero-displacement lambda chart: a rational lift exists exactly
//   when f(x) is a nonzero square (Legendre test via sqrt_pair); the t = 0
//   exceptional branch is the guarded inversion path (Field::inv returns
//   nullopt and the caller branches; nothing divides by zero);
// - final curve membership and exact signed group replay:
//   P0 + P1 + P2 == (tsgn ? -Q : Q).
//
// Development scope: NO held-out data, NO exponent claims. Emitted
// explanation clauses are the replayable proof steps at this scale; the
// full UNSAT proof-log machinery is production scope (still open per
// problems/prime-field-m3-cdclt-implementation.md).
#include "fp_field.hpp"

#include <cadical.hpp>

#include <array>
#include <chrono>
#include <cstdlib>
#include <deque>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

namespace {

using fp::Field;
using fp::Point;
using fp::u64;

// ---------------------------------------------------------------------------
// Fixture (canonical IR from the Rust truth module; byte layout identical to
// the landed oracle's canonical_ir)
// ---------------------------------------------------------------------------

struct Fixture {
    u64 p = 0, a = 0, b = 0, order = 0;
    u64 target_x = 0, target_y = 0;
    std::array<std::vector<u64>, 3> windows;

    static Fixture parse(const std::string &path) {
        std::ifstream input(path);
        fp::require(bool(input), "fixture file missing");
        Fixture f;
        std::string line;
        bool have_version = false;
        std::vector<std::pair<std::string, std::string>> kv;
        while (std::getline(input, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) continue;
            if (!have_version) {
                fp::require(line == "prime-field-m3-ir/v1", "bad IR magic");
                have_version = true;
                continue;
            }
            size_t eq = line.find('=');
            fp::require(eq != std::string::npos, "bad IR line");
            kv.emplace_back(line.substr(0, eq), line.substr(eq + 1));
        }
        for (const auto &[key, value] : kv) {
            if (key == "p") f.p = std::stoull(value);
            else if (key == "a") f.a = std::stoull(value);
            else if (key == "b") f.b = std::stoull(value);
            else if (key == "group_order") f.order = std::stoull(value);
            else if (key == "target") {
                size_t comma = value.find(',');
                fp::require(comma != std::string::npos, "bad target");
                f.target_x = std::stoull(value.substr(0, comma));
                f.target_y = std::stoull(value.substr(comma + 1));
            } else if (key == "window0" || key == "window1" || key == "window2") {
                size_t w = key.back() - '0';
                std::stringstream ss(value);
                std::string item;
                while (std::getline(ss, item, ','))
                    if (!item.empty()) f.windows[w].push_back(std::stoull(item));
            }
            // selector_semantics / field_range / exactly_one are descriptive;
            // this propagator implements exactly those semantics.
        }
        fp::require(f.p > 3 && f.p < (u64(1) << 32), "field out of development range");
        for (const auto &window : f.windows) {
            fp::require(!window.empty(), "empty window");
            for (u64 x : window) fp::require(x < f.p, "window word outside field domain");
        }
        std::set<u64> seen;
        for (const auto &window : f.windows)
            for (u64 x : window) fp::require(seen.insert(x).second, "windows overlap in abscissa");
        return f;
    }
};

// ---------------------------------------------------------------------------
// Boolean skeleton: Sinz exactly-one per window + per-candidate sign
// variables + target sign variable.
// ---------------------------------------------------------------------------

struct Layout {
    std::array<std::vector<int>, 3> sel, sgn, aux;
    int tsgn = 0;
    int nvars = 0;
};

Layout build_layout(const Fixture &f) {
    Layout layout;
    int next = 1;
    for (size_t w = 0; w < 3; ++w) {
        size_t n = f.windows[w].size();
        layout.sel[w].resize(n);
        layout.aux[w].resize(n ? n - 1 : 0);
        layout.sgn[w].resize(n);
        for (size_t j = 0; j < n; ++j) layout.sel[w][j] = next++;
        for (size_t j = 0; j + 1 < n; ++j) layout.aux[w][j] = next++;
        for (size_t j = 0; j < n; ++j) layout.sgn[w][j] = next++;
    }
    layout.tsgn = next++;
    layout.nvars = next - 1;
    return layout;
}

// CaDiCaL clause addition: literal-by-literal, zero-terminated (Q1421 pattern).
void add_cnf_clause(CaDiCaL::Solver &solver, const std::vector<int> &clause) {
    for (int lit : clause) solver.add(lit);
    solver.add(0);
}

// Sinz sequential exactly-one for one window's selectors (same construction
// as the landed oracle's sinz_exactly_one and the Rust truth module).
void add_sinz(CaDiCaL::Solver &solver, const Layout &layout, size_t w,
              long &static_clauses) {
    const auto &sel = layout.sel[w];
    const auto &aux = layout.aux[w];
    size_t n = sel.size();
    std::vector<int> at_least_one;
    for (int v : sel) at_least_one.push_back(v);
    add_cnf_clause(solver, at_least_one);
    ++static_clauses;
    if (n == 1) return;
    for (size_t i = 0; i + 1 < n; ++i) {  // {-sel_i, aux_i}
        add_cnf_clause(solver, {-static_cast<int>(sel[i]), static_cast<int>(aux[i])});
        ++static_clauses;
    }
    for (size_t i = 1; i + 1 < n; ++i) {  // {-aux_{i-1}, aux_i}, {-sel_{i+1}, -aux_i}
        add_cnf_clause(solver, {-static_cast<int>(aux[i - 1]), static_cast<int>(aux[i])});
        ++static_clauses;
        add_cnf_clause(solver, {-static_cast<int>(sel[i + 1]), -static_cast<int>(aux[i])});
        ++static_clauses;
    }
    add_cnf_clause(solver, {-static_cast<int>(sel[n - 1]), -static_cast<int>(aux[n - 2])});
    ++static_clauses;
}

// ---------------------------------------------------------------------------
// Predicate evaluation (the protocol's semantic predicate)
// ---------------------------------------------------------------------------

struct PredicateInputs {
    int selected[3] = {-1, -1, -1};  // candidate index per window
    int signs[3] = {-1, -1, -1};     // lift sign per window (-1 undetermined)
    int tsgn = -1;                   // target sign (-1 undetermined)
    bool complete() const {
        return selected[0] >= 0 && selected[1] >= 0 && selected[2] >= 0 &&
               signs[0] >= 0 && signs[1] >= 0 && signs[2] >= 0 && tsgn >= 0;
    }
};

struct Predicate {
    const Fixture &fixture;
    const Layout &layout;
    Field field;

    Predicate(const Fixture &f, const Layout &l, Field fld)
        : fixture(f), layout(l), field(std::move(fld)) {}

    // Returns true when membership, exact signed replay and both chained S3
    // relations hold for the bound summands.
    bool evaluate(const PredicateInputs &in) {
        ++field.counts.predicate_eval;
        if (!in.complete()) return false;
        Point pts[3];
        for (size_t w = 0; w < 3; ++w) {
            u64 x = fixture.windows[w][in.selected[w]];
            u64 c = field.curve_rhs(x);
            auto roots = field.sqrt_pair(c);
            if (!roots.has_value()) {
                // no rational lift (non-square, or the exceptional f(x)=0
                // branch which odd prime order rules out anyway)
                ++field.counts.replay_failures;
                return false;
            }
            u64 y = in.signs[w] == 0 ? roots->first : roots->second;
            pts[w] = Point{false, x, y};
            if (!fp::on_curve(field, pts[w])) {
                ++field.counts.replay_failures;
                return false;
            }
        }
        // exact signed group replay against the target sign
        Point sum{};
        for (size_t w = 0; w < 3; ++w) {
            sum = fp::point_add(field, sum, pts[w]);
            if (sum.infinity) {
                ++field.counts.replay_failures;
                return false;  // target is finite
            }
        }
        Point target{false, fixture.target_x, fixture.target_y};
        if (in.tsgn != 0) target = fp::point_neg(field, target);
        if (sum != target) {
            ++field.counts.replay_failures;
            return false;
        }
        // chained S3 through the intermediate point T = P0 + P1
        Point t = fp::point_add(field, pts[0], pts[1]);
        if (t.infinity) {
            ++field.counts.replay_failures;
            return false;
        }
        if (fp::s3(field, pts[0].x, pts[1].x, t.x) != 0) {
            ++field.counts.replay_failures;
            return false;
        }
        if (fp::s3(field, t.x, pts[2].x, fixture.target_x) != 0) {
            ++field.counts.replay_failures;
            return false;
        }
        return true;
    }
};

// ---------------------------------------------------------------------------
// The external propagator (Q1421 lifecycle pattern)
// ---------------------------------------------------------------------------

struct TrailTheory : CaDiCaL::ExternalPropagator {
    const Fixture &fixture;
    const Layout &layout;
    Predicate &predicate;

    std::vector<int8_t> assignment;
    std::vector<int> trail;
    std::vector<size_t> level_start;
    std::deque<std::vector<int>> pending;
    std::vector<int> current;
    size_t current_index = 0;

    // Every emitted explanation clause is logged for the harness replay.
    std::vector<std::vector<int>> emitted_log;

    std::set<std::pair<int, int>> emitted_nonlift;
    std::set<std::tuple<int, int, int, int, int, int, int>> emitted_combos;

    uint64_t notifications = 0, assignment_lits_seen = 0;
    uint64_t clauses_emitted = 0, explanation_literals = 0;
    uint64_t nonlift_conflicts = 0, combo_conflicts = 0;
    uint64_t model_checks = 0, rejected_models = 0;
    uint64_t decision_requests = 0;

    TrailTheory(const Fixture &f, const Layout &l, Predicate &pred, int max_var)
        : fixture(f), layout(l), predicate(pred), assignment(max_var + 1, 0) {}

    int selected_of(size_t w) const {
        for (size_t j = 0; j < layout.sel[w].size(); ++j)
            if (assignment[layout.sel[w][j]] > 0) return int(j);
        return -1;
    }

    void emit(const std::vector<int> &clause) {
        emitted_log.push_back(clause);
        pending.push_back(clause);
        ++clauses_emitted;
        explanation_literals += clause.size();
    }

    PredicateInputs current_inputs() const {
        PredicateInputs in;
        for (size_t w = 0; w < 3; ++w) {
            in.selected[w] = selected_of(w);
            if (in.selected[w] >= 0) {
                int s = assignment[layout.sgn[w][in.selected[w]]];
                in.signs[w] = s > 0 ? 1 : (s < 0 ? 0 : -1);
            }
        }
        int t = assignment[layout.tsgn];
        in.tsgn = t > 0 ? 1 : (t < 0 ? 0 : -1);
        return in;
    }

    std::vector<int> blocking_literals(const PredicateInputs &in) const {
        std::vector<int> block;
        for (size_t w = 0; w < 3; ++w) {
            block.push_back(-layout.sel[w][in.selected[w]]);
            int sv = layout.sgn[w][in.selected[w]];
            block.push_back(assignment[sv] > 0 ? -sv : sv);
        }
        block.push_back(assignment[layout.tsgn] > 0 ? -layout.tsgn : layout.tsgn);
        return block;
    }

    void try_fire() {
        // 1. Selected abscissa without a rational lift -> immediate conflict.
        for (size_t w = 0; w < 3; ++w) {
            int j = selected_of(w);
            if (j < 0) continue;
            u64 x = fixture.windows[w][j];
            u64 c = predicate.field.curve_rhs(x);
            if (c == 0 || !predicate.field.is_square(c)) {
                if (emitted_nonlift.insert({int(w), j}).second) {
                    emit({-layout.sel[w][j]});
                    ++nonlift_conflicts;
                }
            }
        }
        // 2. Complete input combination -> evaluate -> blocking clause.
        PredicateInputs in = current_inputs();
        if (!in.complete()) return;
        auto key = std::make_tuple(in.selected[0], in.signs[0], in.selected[1],
                                   in.signs[1], in.selected[2], in.signs[2], in.tsgn);
        if (!emitted_combos.insert(key).second) return;
        if (!predicate.evaluate(in)) {
            emit(blocking_literals(in));
            ++combo_conflicts;
        }
    }

    void notify_assignment(const std::vector<int> &lits) override {
        ++notifications;
        assignment_lits_seen += lits.size();
        for (int lit : lits) {
            int var = lit < 0 ? -lit : lit;
            int8_t sign = lit > 0 ? 1 : -1;
            fp::require(var > 0 && var < int(assignment.size()),
                        "observed variable out of range");
            fp::require(!assignment[var] || assignment[var] == sign,
                        "contradictory observed assignment");
            if (!assignment[var]) {
                assignment[var] = sign;
                trail.push_back(var);
            }
        }
        try_fire();
    }

    void notify_new_decision_level() override {
        level_start.push_back(trail.size());
    }

    void notify_backtrack(size_t new_level) override {
        fp::require(new_level < level_start.size(), "invalid decision backtrack");
        size_t keep = level_start[new_level];
        while (trail.size() > keep) {
            assignment[trail.back()] = 0;
            trail.pop_back();
        }
        level_start.resize(new_level);
    }

    bool cb_check_found_model(const std::vector<int> &model) override {
        ++model_checks;
        std::vector<int8_t> values(assignment.size(), 0);
        for (int lit : model) {
            int var = lit < 0 ? -lit : lit;
            if (var > 0 && var < int(values.size()))
                values[var] = lit > 0 ? 1 : -1;
        }
        PredicateInputs in;
        for (size_t w = 0; w < 3; ++w) {
            for (size_t j = 0; j < layout.sel[w].size(); ++j)
                if (values[layout.sel[w][j]] > 0) in.selected[w] = int(j);
        }
        for (size_t w = 0; w < 3; ++w) {
            if (in.selected[w] >= 0)
                in.signs[w] = values[layout.sgn[w][in.selected[w]]] > 0 ? 1 : 0;
        }
        in.tsgn = values[layout.tsgn] > 0 ? 1 : 0;
        if (!in.complete() || !predicate.evaluate(in)) {
            ++rejected_models;
            if (in.complete()) emit(blocking_literals_from_values(in, values));
            return false;
        }
        return true;
    }

    std::vector<int> blocking_literals_from_values(const PredicateInputs &in,
                                                   const std::vector<int8_t> &values) const {
        std::vector<int> block;
        for (size_t w = 0; w < 3; ++w) {
            block.push_back(-layout.sel[w][in.selected[w]]);
            int sv = layout.sgn[w][in.selected[w]];
            block.push_back(values[sv] > 0 ? -sv : sv);
        }
        block.push_back(values[layout.tsgn] > 0 ? -layout.tsgn : layout.tsgn);
        return block;
    }

    int cb_decide() override {
        ++decision_requests;
        return 0;  // solver decides; no forced policy at development scale
    }

    bool cb_has_external_clause(bool &forgettable) override {
        forgettable = false;
        return !pending.empty() || !current.empty();
    }

    int cb_add_external_clause_lit() override {
        if (current.empty()) {
            fp::require(!pending.empty(), "missing external clause");
            current = std::move(pending.front());
            pending.pop_front();
            current_index = 0;
        }
        if (current_index == current.size()) {
            current.clear();
            return 0;
        }
        return current[current_index++];
    }
};

// ---------------------------------------------------------------------------
// main
// ---------------------------------------------------------------------------

struct Options {
    std::string fixture;
    std::string models_out;
    std::string clauses_out;
    std::string map_out;
    long model_cap = 100000;
    long conflict_cap = 20000000;
    long wall_cap = 300;
};

Options parse_args(int argc, char **argv) {
    Options o;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto next = [&]() {
            fp::require(i + 1 < argc, "missing argument");
            return std::string(argv[++i]);
        };
        if (arg == "--fixture") o.fixture = next();
        else if (arg == "--models-out") o.models_out = next();
        else if (arg == "--clauses-out") o.clauses_out = next();
        else if (arg == "--map-out") o.map_out = next();
        else if (arg == "--model-cap") o.model_cap = std::stol(next());
        else if (arg == "--conflict-cap") o.conflict_cap = std::stol(next());
        else if (arg == "--wall-cap") o.wall_cap = std::stol(next());
        else {
            std::cerr << "unknown argument: " << arg << "\n";
            std::exit(2);
        }
    }
    fp::require(!o.fixture.empty(), "--fixture is required");
    fp::require(!o.models_out.empty() && !o.clauses_out.empty() && !o.map_out.empty(),
                "--models-out, --clauses-out and --map-out are required file paths");
    return o;
}

struct Deadline : CaDiCaL::Terminator {
    std::chrono::steady_clock::time_point until;
    bool fired = false;
    explicit Deadline(long seconds)
        : until(std::chrono::steady_clock::now() + std::chrono::seconds(seconds)) {}
    bool terminate() override {
        if (std::chrono::steady_clock::now() < until) return false;
        fired = true;
        return true;
    }
};

std::vector<std::string> model_lines_from(const PredicateInputs &in) {
    std::ostringstream line;
    line << "[" << in.selected[0] << "," << in.signs[0] << ","
         << in.selected[1] << "," << in.signs[1] << ","
         << in.selected[2] << "," << in.signs[2] << ","
         << in.tsgn << "]";
    return {line.str()};
}

std::vector<std::string> clause_lines_from(
    const std::vector<std::vector<int>> &log) {
    std::vector<std::string> lines;
    for (const auto &clause : log) {
        std::ostringstream out;
        out << "[";
        for (size_t i = 0; i < clause.size(); ++i) {
            if (i) out << ",";
            out << clause[i];
        }
        out << "]";
        lines.push_back(out.str());
    }
    return lines;
}

void write_lines(const std::string &path, const std::vector<std::string> &lines) {
    std::ofstream out(path);
    fp::require(bool(out), "output file not writable: " + path);
    for (const auto &l : lines) out << l << "\n";
}

}  // namespace

int main(int argc, char **argv) {
    try {
        Options options = parse_args(argc, argv);
        auto start = std::chrono::steady_clock::now();
        Fixture fixture = Fixture::parse(options.fixture);
        Layout layout = build_layout(fixture);
        Predicate predicate(fixture, layout, Field(fixture.p, fixture.a, fixture.b));

        // target sanity: finite, in range, on curve
        {
            Field probe(fixture.p, fixture.a, fixture.b);
            Point target{false, fixture.target_x, fixture.target_y};
            fp::require(fixture.target_x < fixture.p && fixture.target_y < fixture.p,
                        "target word out of range");
            fp::require(fp::on_curve(probe, target), "target off curve");
        }

        CaDiCaL::Solver solver;
        solver.set("quiet", 1);
        long static_clauses = 0;
        add_sinz(solver, layout, 0, static_clauses);
        add_sinz(solver, layout, 1, static_clauses);
        add_sinz(solver, layout, 2, static_clauses);

        TrailTheory theory(fixture, layout, predicate, layout.nvars);
        solver.connect_external_propagator(&theory);
        for (size_t w = 0; w < 3; ++w) {
            for (int v : layout.sel[w]) solver.add_observed_var(v);
            for (int v : layout.sgn[w]) solver.add_observed_var(v);
        }
        solver.add_observed_var(layout.tsgn);

        fp::require(options.conflict_cap > 0 &&
                        solver.limit("conflicts", options.conflict_cap),
                    "invalid conflict cap");
        fp::require(options.wall_cap > 0, "invalid wall cap");
        Deadline deadline(options.wall_cap);
        solver.connect_terminator(&deadline);

        auto setup_end = std::chrono::steady_clock::now();

        // Solve and enumerate every model with input-combination blocking
        // clauses (development scale: model sets are small).
        std::vector<std::string> model_lines;
        long status = 0;
        long iterations = 0;
        bool capped = false;
        for (;;) {
            status = solver.solve();
            ++iterations;
            if (status != 10) break;
            PredicateInputs in;
            for (size_t w = 0; w < 3; ++w) {
                for (size_t j = 0; j < layout.sel[w].size(); ++j)
                    if (solver.val(layout.sel[w][j]) > 0) in.selected[w] = int(j);
            }
            for (size_t w = 0; w < 3; ++w)
                if (in.selected[w] >= 0)
                    in.signs[w] = solver.val(layout.sgn[w][in.selected[w]]) > 0 ? 1 : 0;
            in.tsgn = solver.val(layout.tsgn) > 0 ? 1 : 0;
            fp::require(in.complete(), "SAT model missing inputs");
            auto line = model_lines_from(in);
            model_lines.insert(model_lines.end(), line.begin(), line.end());
            if (long(model_lines.size()) >= options.model_cap) {
                capped = true;
                break;
            }
            std::vector<int> block;
            for (size_t w = 0; w < 3; ++w) {
                block.push_back(-layout.sel[w][in.selected[w]]);
                int sv = layout.sgn[w][in.selected[w]];
                block.push_back(solver.val(sv) > 0 ? -sv : sv);
            }
            block.push_back(solver.val(layout.tsgn) > 0 ? -layout.tsgn : layout.tsgn);
            add_cnf_clause(solver, block);
        }
        auto end = std::chrono::steady_clock::now();

        write_lines(options.clauses_out, clause_lines_from(theory.emitted_log));
        write_lines(options.models_out, model_lines);

        // variable map for the harness
        {
            std::ostringstream out;
            out << "{";
            bool first = true;
            auto add = [&](int var, const std::string &role) {
                if (!first) out << ",";
                first = false;
                out << "\"" << var << "\":\"" << role << "\"";
            };
            for (size_t w = 0; w < 3; ++w) {
                for (size_t j = 0; j < layout.sel[w].size(); ++j)
                    add(layout.sel[w][j],
                        "sel:" + std::to_string(w) + ":" + std::to_string(j));
                for (size_t j = 0; j + 1 < layout.sel[w].size(); ++j)
                    add(layout.aux[w][j],
                        "aux:" + std::to_string(w) + ":" + std::to_string(j));
                for (size_t j = 0; j < layout.sgn[w].size(); ++j)
                    add(layout.sgn[w][j],
                        "sgn:" + std::to_string(w) + ":" + std::to_string(j));
            }
            add(layout.tsgn, "tsgn");
            out << "}";
            write_lines(options.map_out, {out.str()});
        }

        auto seconds = [](auto later, auto earlier) {
            return std::chrono::duration<double>(later - earlier).count();
        };
        std::cout << "{\"status\":" << status
                  << ",\"iterations\":" << iterations
                  << ",\"capped\":" << (capped ? 1 : 0)
                  << ",\"models_found\":" << model_lines.size()
                  << ",\"stop_reason\":\""
                  << (capped ? "model_cap" : status == 20 ? "unsat" :
                      deadline.fired ? "wall_cap" : "conflict_cap") << "\""
                  << ",\"conflicts\":" << solver.get_statistic_value("conflicts")
                  << ",\"decisions\":" << solver.get_statistic_value("decisions")
                  << ",\"setup_seconds\":" << seconds(setup_end, start)
                  << ",\"solve_seconds\":" << seconds(end, setup_end)
                  << ",\"variables\":" << layout.nvars
                  << ",\"static_clauses\":" << static_clauses
                  << ",\"notifications\":" << theory.notifications
                  << ",\"assignment_lits_seen\":" << theory.assignment_lits_seen
                  << ",\"clauses_emitted\":" << theory.clauses_emitted
                  << ",\"explanation_literals\":" << theory.explanation_literals
                  << ",\"nonlift_conflicts\":" << theory.nonlift_conflicts
                  << ",\"combo_conflicts\":" << theory.combo_conflicts
                  << ",\"model_checks\":" << theory.model_checks
                  << ",\"rejected_models\":" << theory.rejected_models
                  << ",\"decision_requests\":" << theory.decision_requests
                  << ",\"field_counts\":{\"add\":" << predicate.field.counts.add
                  << ",\"sub\":" << predicate.field.counts.sub
                  << ",\"mul\":" << predicate.field.counts.mul
                  << ",\"sqr\":" << predicate.field.counts.sqr
                  << ",\"inv\":" << predicate.field.counts.inv
                  << ",\"pow\":" << predicate.field.counts.pow
                  << ",\"legendre\":" << predicate.field.counts.legendre
                  << ",\"sqrt\":" << predicate.field.counts.sqrt
                  << ",\"group_add\":" << predicate.field.counts.group_add
                  << ",\"group_double\":" << predicate.field.counts.group_double
                  << ",\"curve_rhs\":" << predicate.field.counts.curve_rhs
                  << ",\"s3_eval\":" << predicate.field.counts.s3_eval
                  << ",\"predicate_eval\":" << predicate.field.counts.predicate_eval
                  << ",\"replay_failures\":" << predicate.field.counts.replay_failures
                  << "}}\n";

        solver.disconnect_terminator();
        solver.disconnect_external_propagator();
        return capped ? 10 : status == 20 ? 0 : 10;
    } catch (const std::exception &error) {
        std::cerr << "FAIL: " << error.what() << "\n";
        return 2;
    }
}
