/**
 * Tests for LIMDDSubspace: its vector operations are compared with the dense vectors
 * that QolDDer's edges represent, and its application of circuits with mqt-core's simulation.
*/
#include "Linalg.hpp"

#include <cmath>
#include <complex>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <regex>
#include <sstream>
#include <stdexcept>

#include "CircuitOptimizer.hpp"
#include "dd/Simulation.hpp"

using DenseVector = vector<complex<double>>;

/* Exposes the protected vector operations of LIMDDSubspace */
class TestLIMDDSubspace : public LIMDDSubspace {
    public:
        using LIMDDSubspace::LIMDDSubspace;
        using LIMDDSubspace::norm;
        using LIMDDSubspace::apply;
        using LIMDDSubspace::scale;
        using LIMDDSubspace::add;
        using LIMDDSubspace::inner_product;
        using LIMDDSubspace::conjugate;
        using LIMDDSubspace::free_vector;
        luint live() { return this->live_vectors.size(); }
};

static int failures = 0;
static void check(bool condition, const string& what) {
    if (!condition) {
        cerr << "FAILED: " << what << endl;
        failures++;
    }
}

static const double TOLERANCE = 1e-9;
static bool close(complex<double> a, complex<double> b) { return abs(a - b) < TOLERANCE; }
static bool close(const DenseVector& a, const DenseVector& b) {
    if (a.size() != b.size()) { return false; }
    for (luint i = 0; i < a.size(); i++) {
        if (!close(a[i], b[i])) { return false; }
    }
    return true;
}
static complex<double> as_complex(dd::ComplexValue c) { return {c.r, c.i}; }

static DenseVector dense(Diagram* diagram, LIMDDEdge* edge) {
    Scalar* amplitudes = edge_to_vector(diagram, edge);
    DenseVector result(1UL << edge->label->num_qubits);
    for (luint i = 0; i < result.size(); i++) {
        result[i] = {amplitudes[i].c.real, amplitudes[i].c.imag};
    }
    free(amplitudes);
    return result;
}
static complex<double> dense_inner_product(const DenseVector& u, const DenseVector& v) { // <u|v>
    complex<double> result = 0;
    for (luint i = 0; i < u.size(); i++) { result += conj(u[i]) * v[i]; }
    return result;
}

/* A state with complex amplitudes on `n` qubits that is not a stabilizer state, different for each `angle` */
static LIMDDEdge* test_state(Diagram* diagram, luint n, double angle) {
    LIMDDEdge* state = diagram_create_all_zero_state_edge(diagram, n);
    for (luint q = 0; q < n; q++) {
        edge_apply_ps_ry(diagram, state, q, angle * static_cast<double>(q + 1));
        edge_apply_t(diagram, state, q);
    }
    for (luint q = 0; q + 1 < n; q++) {
        edge_apply_cnot(diagram, state, q, q + 1);
    }
    edge_apply_h(diagram, state, 0);
    edge_apply_t(diagram, state, n - 1);
    edge_apply_ps_p(diagram, state, 0, 3 * angle); // A phase depending on `angle` makes inner products complex
    return state;
}

/* Every vector operation matches the same operation on dense vectors */
static void test_operations() {
    const luint n = 3;
    Diagram* diagram = diagram_init();
    LIMDDEdge* u = test_state(diagram, n, 1.1);
    LIMDDEdge* v = test_state(diagram, n, 0.4);
    DenseVector du = dense(diagram, u), dv = dense(diagram, v);
    {
        TestLIMDDSubspace space(n, diagram);

        check(abs(space.norm(u) - sqrt(dense_inner_product(du, du).real())) < TOLERANCE, "norm");
        complex<double> expected = dense_inner_product(du, dv);
        check(abs(expected.imag()) > 1e-3, "the test states have a complex inner product");
        check(close(as_complex(space.inner_product(u, v)), expected), "inner_product(u, v) = <u|v>");
        check(close(as_complex(space.inner_product(v, u)), conj(expected)), "inner_product(v, u) = <v|u>");

        LIMDDEdge* sum = space.add(u, v);
        DenseVector dsum(du.size());
        for (luint i = 0; i < du.size(); i++) { dsum[i] = du[i] + dv[i]; }
        check(close(dense(diagram, sum), dsum), "add");

        complex<double> c(0.3, -0.7);
        LIMDDEdge* scaled = space.scale(u, dd::ComplexValue(c.real(), c.imag()));
        DenseVector dscaled(du.size());
        for (luint i = 0; i < du.size(); i++) { dscaled[i] = c * du[i]; }
        check(close(dense(diagram, scaled), dscaled), "scale");
        check(close(dense(diagram, u), du), "scale leaves its input unchanged");

        LIMDDEdge* conjugated = space.conjugate(u);
        DenseVector dconj(du.size());
        for (luint i = 0; i < du.size(); i++) { dconj[i] = conj(du[i]); }
        check(close(dense(diagram, conjugated), dconj), "conjugate");

        qc::QuantumComputation empty(n);
        LIMDDEdge* applied = space.apply(u, empty);
        check(close(dense(diagram, applied), du), "apply of an empty circuit copies the vector");

        for (LIMDDEdge* result : {sum, scaled, conjugated, applied}) { space.free_vector(result); }
        check(space.live() == 0, "no vector created by the operations is left alive");
    }
    edge_free(u); edge_free(v);
    diagram_free(diagram);
}

/* The subspace algorithm (Gram-Schmidt) works on LIMDDs and does not leak vectors */
static void test_subspace() {
    const luint n = 3;
    Diagram* diagram = diagram_init();
    LIMDDEdge* u = test_state(diagram, n, 1.1);
    LIMDDEdge* v = test_state(diagram, n, 0.4);
    LIMDDEdge* x = test_state(diagram, n, 2.3);
    {
        TestLIMDDSubspace space(n, 1e-6, diagram);
        check(space.absorb_new_vector(u), "absorbs a first vector");
        check(space.absorb_new_vector(v), "absorbs an independent vector");
        check(space.dimension() == 2, "dimension after absorbing two vectors");

        LIMDDEdge* a = space.scale(u, dd::ComplexValue(0.5, 0.0));
        LIMDDEdge* b = space.scale(v, dd::ComplexValue(-0.2, 0.3));
        LIMDDEdge* combination = space.add(a, b);
        check(space.contains(combination), "contains a complex combination of its vectors");
        check(!space.absorb_new_vector(combination), "does not absorb a combination of its vectors");
        check(!space.contains(x), "does not contain an independent vector");
        for (LIMDDEdge* result : {a, b, combination}) { space.free_vector(result); }

        for (luint i = 0; i < space.dimension(); i++) {
            for (luint j = 0; j < space.dimension(); j++) {
                complex<double> expected = (i == j) ? 1.0 : 0.0;
                check(close(as_complex(space.inner_product(space.basis[i], space.basis[j])), expected),
                      "the basis is orthonormal");
            }
        }
        check(space.live() == space.dimension(), "only the basis is left alive");
    }
    edge_free(u); edge_free(v); edge_free(x);
    diagram_free(diagram);
}

/* Garbage collection keeps every vector of the subspace intact */
static void test_garbage_collection() {
    const luint n = 4;
    // A small node table, so that absorbing vectors fills it and triggers garbage collection
    Diagram* diagram = diagram_init_args(1 << 8, 1 << 8, 1e-14, NORM_MAX, true); // Default args, except the sizes
    {
        TestLIMDDSubspace space(n, 1e-6, diagram);
        for (luint k = 0; k < 12; k++) {
            LIMDDEdge* state = test_state(diagram, n, 0.1 + 0.37 * static_cast<double>(k));
            space.absorb_new_vector(state);
            edge_free(state); // Its nodes may be collected from now on
        }
        check(space.dimension() > 1, "absorbs several vectors");

        vector<DenseVector> before;
        for (LIMDDEdge* b : space.basis) { before.push_back(dense(diagram, b)); }
        double load_before = nodetable_load_factor(diagram->nodetable);
        space.collect_garbage();
        check(nodetable_load_factor(diagram->nodetable) <= load_before, "garbage collection does not grow the node table");
        for (luint i = 0; i < space.dimension(); i++) {
            check(close(dense(diagram, space.basis[i]), before[i]), "garbage collection keeps the basis intact");
            check(abs(space.norm(space.basis[i]) - 1) < TOLERANCE, "basis vectors keep norm 1 after garbage collection");
        }
    }
    diagram_free(diagram);
}

/* Applies `circuit` to a test state with LIMDDSubspace::apply and with mqt-core's simulation, and compares both */
static void check_against_mqt(const string& name, qc::QuantumComputation& circuit) {
    const luint n = circuit.getNqubits();
    Diagram* diagram = diagram_init();
    LIMDDEdge* state = test_state(diagram, n, 0.9);
    DenseVector input = dense(diagram, state);
    DenseVector limdd_result;
    try {
        TestLIMDDSubspace space(n, diagram);
        LIMDDEdge* result = space.apply(state, circuit);
        limdd_result = dense(diagram, result);
        space.free_vector(result);
    } catch (const exception& error) {
        check(false, name + " is applied to a LIMDD (" + error.what() + ")");
    }
    if (!limdd_result.empty()) {
        dd::Package<> package(n);
        dd::CVec mqt_result = dd::simulate(&circuit, package.makeStateFromVector(input), package).getVector();
        check(close(limdd_result, mqt_result), "the LIMDD and mqt-core agree on " + name);
    }
    edge_free(state);
    diagram_free(diagram);
}
/* Whether applying `circuit` to a LIMDD is refused with a logic_error (without leaking vectors) */
static bool is_refused(qc::QuantumComputation& circuit) {
    const luint n = circuit.getNqubits();
    Diagram* diagram = diagram_init();
    LIMDDEdge* state = test_state(diagram, n, 0.9);
    bool refused = false;
    {
        TestLIMDDSubspace space(n, diagram);
        try { space.free_vector(space.apply(state, circuit)); } catch (const logic_error&) { refused = true; }
        check(space.live() == 0, "a refused circuit leaves no vector alive");
    }
    edge_free(state);
    diagram_free(diagram);
    return refused;
}

/* Every supported gate, with every kind of control, has the same effect as in mqt-core */
static void test_gates() {
    const luint n = 5;
    using Gate = function<void(qc::QuantumComputation&, const qc::Controls&, qc::Qubit)>;
    const vector<pair<string, Gate>> gates = {
        {"I", [](auto& c, const auto& k, auto t) { c.mci(k, t); }},
        {"X", [](auto& c, const auto& k, auto t) { c.mcx(k, t); }},
        {"Y", [](auto& c, const auto& k, auto t) { c.mcy(k, t); }},
        {"Z", [](auto& c, const auto& k, auto t) { c.mcz(k, t); }},
        {"H", [](auto& c, const auto& k, auto t) { c.mch(k, t); }},
        {"S", [](auto& c, const auto& k, auto t) { c.mcs(k, t); }},
        {"Sdg", [](auto& c, const auto& k, auto t) { c.mcsdg(k, t); }},
        {"T", [](auto& c, const auto& k, auto t) { c.mct(k, t); }},
        {"Tdg", [](auto& c, const auto& k, auto t) { c.mctdg(k, t); }},
        {"V", [](auto& c, const auto& k, auto t) { c.mcv(k, t); }},
        {"Vdg", [](auto& c, const auto& k, auto t) { c.mcvdg(k, t); }},
        {"SX", [](auto& c, const auto& k, auto t) { c.mcsx(k, t); }},
        {"SXdg", [](auto& c, const auto& k, auto t) { c.mcsxdg(k, t); }},
        {"P", [](auto& c, const auto& k, auto t) { c.mcp(0.37, k, t); }},
        {"RX", [](auto& c, const auto& k, auto t) { c.mcrx(0.37, k, t); }},
        {"RY", [](auto& c, const auto& k, auto t) { c.mcry(0.37, k, t); }},
        {"RZ", [](auto& c, const auto& k, auto t) { c.mcrz(0.37, k, t); }},
        {"U", [](auto& c, const auto& k, auto t) { c.mcu(0.3, 0.5, 0.7, k, t); }},
        {"U2", [](auto& c, const auto& k, auto t) { c.mcu2(0.5, 0.7, k, t); }},
    };
    const qc::Control::Type NEG = qc::Control::Type::Neg;
    const vector<tuple<string, qc::Controls, qc::Qubit>> control_sets = {
        {"", {}, 1},
        {" controlled by qubit 3", {{3}}, 1}, // Control above the target
        {" controlled by qubit 0", {{0}}, 2}, // Control below the target
        {" negatively controlled by qubit 3", {{3, NEG}}, 1},
        {" controlled by qubits 0 and 3", {{0}, {3}}, 1}, // Target between the controls
        {" controlled by qubits 2 and 3", {{2}, {3}}, 0},
        {" controlled by qubit 0 and negatively by qubit 1", {{0}, {1, NEG}}, 3},
        {" controlled by qubits 0, 2 and 4", {{0}, {2}, {4}}, 3},
        {" controlled by qubits 1, 2 and 3", {{1}, {2}, {3}}, 0}, // Target below all controls
        {" controlled by qubits 0, 1 and 2", {{0}, {1}, {2}}, 4}, // Target above all controls
        {" controlled by qubits 0, 1, 3 and 4", {{0}, {1}, {3}, {4}}, 2},
        {" controlled by qubits 4 and 1 and negatively by qubits 0 and 3", {{4}, {1}, {0, NEG}, {3, NEG}}, 2},
    };
    for (const auto& [gate_name, gate] : gates) {
        for (const auto& [controls_name, controls, target] : control_sets) {
            qc::QuantumComputation circuit(n);
            gate(circuit, controls, target);
            check_against_mqt(gate_name + controls_name, circuit);
        }
    }

    const vector<pair<string, function<void(qc::QuantumComputation&)>>> others = {
        {"a global phase", [](auto& c) { c.gphase(0.37); }},
        {"a barrier", [](auto& c) { c.barrier(); }},
        {"SWAP", [](auto& c) { c.swap(0, 3); }},
        {"SWAP of adjacent qubits", [](auto& c) { c.swap(2, 1); }},
        {"a controlled SWAP", [](auto& c) { c.cswap(3, 0, 1); }},
        {"a negatively controlled SWAP", [](auto& c) { c.cswap({0, qc::Control::Type::Neg}, 1, 3); }},
        {"a SWAP with three controls", [](auto& c) { c.mcswap({{0}, {4}, {2, qc::Control::Type::Neg}}, 1, 3); }},
        {"RYY of adjacent qubits", [](auto& c) { c.ryy(-1.1, 0, 1); }},
        {"RZZ", [](auto& c) { c.rzz(0.37, 1, 3); }},
        {"RXX", [](auto& c) { c.rxx(0.37, 0, 2); }},
        {"RYY", [](auto& c) { c.ryy(0.37, 3, 1); }},
        {"a compound operation", [](auto& c) {
            qc::QuantumComputation inner(4);
            inner.h(2); inner.cx(2, 0); inner.rz(0.4, 0); inner.mcx({{0}, {1}}, 3);
            c.emplace_back(inner.asCompoundOperation());
        }},
        {"a circuit of several gates", [](auto& c) {
            c.h(0); c.cp(-0.3, {1, qc::Control::Type::Neg}, 2); c.mcp(-0.3, {{0}, {2}}, 3); c.rx(0.2, 1); c.cx(3, 0); c.t(2);
        }},
    };
    for (const auto& [name, build] : others) {
        qc::QuantumComputation circuit(n);
        build(circuit);
        check_against_mqt(name, circuit);
    }
}

/* Operations that cannot be translated are refused */
static void test_refused_operations() {
    qc::QuantumComputation controlled_rzz(4);
    controlled_rzz.crzz(0.37, 0, 1, 3);
    check(is_refused(controlled_rzz), "a controlled two-qubit rotation is refused");

    qc::QuantumComputation measurement(4, 1);
    measurement.measure(0, 0);
    check(is_refused(measurement), "a measurement is refused");

    qc::QuantumComputation layout(4);
    layout.h(0);
    layout.initialLayout[0] = 1;
    layout.initialLayout[1] = 0;
    check(is_refused(layout), "a circuit with a qubit layout is refused");

    qc::QuantumComputation too_wide(5);
    too_wide.h(4);
    Diagram* diagram = diagram_init();
    LIMDDEdge* state = test_state(diagram, 4, 0.9);
    bool refused = false;
    {
        TestLIMDDSubspace space(4, diagram);
        try { space.free_vector(space.apply(state, too_wide)); } catch (const logic_error&) { refused = true; }
    }
    check(refused, "a circuit with more qubits than the vectors is refused");
    edge_free(state);
    diagram_free(diagram);
}

/* A benchmark circuit from MQT Bench (HHL, 5 qubits) has the same effect as in mqt-core */
static void test_benchmark_circuit() {
    ifstream file(string(CLUE_CIRCUITS_DIR) + "/hhl_indep_qiskit_5.qasm");
    stringstream text;
    text << file.rdbuf();
    // The file is OpenQASM 2.0 written by qiskit with `u` gates, which qelib1.inc does not define (mqt-core's
    // parser rejects them): `u(theta, phi, lambda)` is `u3(theta, phi, lambda)`
    stringstream qasm(regex_replace(text.str(), regex("(^|\n)u\\("), "$1u3("));
    qc::QuantumComputation circuit;
    circuit.import(qasm, qc::Format::OpenQASM2);
    qc::CircuitOptimizer::removeFinalMeasurements(circuit); // As BenchmarkExperiment does
    check_against_mqt("the HHL benchmark circuit", circuit);
}

/* DDSubspace and LIMDDSubspace compute the same lumping */
static void test_same_lumping_as_dd() {
    const luint n = 4;
    qc::QuantumComputation problem(n); // A circuit like those of SATFormula::quantum
    problem.x(1);
    problem.mcp(-0.3, {{0}, {1}}, 2);
    problem.x(1);
    problem.cp(-0.3, {3, qc::Control::Type::Neg}, 1);
    problem.p(-0.3, 0);
    problem.cp(-0.3, 2, 3);
    qc::QuantumComputation hadamards(n);
    for (qc::Qubit q = 0; q < n; q++) { hadamards.h(q); }
    vector<qc::QuantumComputation> circuits = {problem};

    dd::Package<> package(n);
    dd::vEdge dd_observable = dd::simulate(&hadamards, package.makeZeroState(n), package);
    DDSubspace dd_lumping(n, 1e-6, &package);
    dd_lumping.absorb_new_vector(&dd_observable);
    dd_lumping.minimal_invariant_space(circuits);
    vector<vector<dd::ComplexValue>> dd_matrix = dd_lumping.reduced_matrix(problem);

    Diagram* diagram = diagram_init();
    LIMDDEdge* limdd_observable = diagram_create_all_zero_state_edge(diagram, n);
    for (luint q = 0; q < n; q++) { edge_apply_h(diagram, limdd_observable, q); }
    {
        LIMDDSubspace limdd_lumping(n, 1e-6, diagram);
        limdd_lumping.absorb_new_vector(limdd_observable);
        limdd_lumping.minimal_invariant_space(circuits);
        vector<vector<dd::ComplexValue>> limdd_matrix = limdd_lumping.reduced_matrix(problem);

        check(dd_lumping.dimension() > 1 && dd_lumping.dimension() < (1UL << n), "the test lumping reduces the system");
        check(limdd_lumping.dimension() == dd_lumping.dimension(), "both lumpings have the same dimension");
        bool same_matrix = limdd_matrix.size() == dd_matrix.size();
        for (luint i = 0; same_matrix && i < dd_matrix.size(); i++) {
            for (luint j = 0; j < dd_matrix[i].size(); j++) {
                same_matrix = same_matrix && close(as_complex(limdd_matrix[i][j]), as_complex(dd_matrix[i][j]));
            }
        }
        check(same_matrix, "both lumpings give the same reduced matrix");
    }
    edge_free(limdd_observable);
    diagram_free(diagram);
}

int main() {
    test_operations();
    test_subspace();
    test_garbage_collection();
    test_gates();
    test_refused_operations();
    test_benchmark_circuit();
    test_same_lumping_as_dd();

    if (failures > 0) {
        cerr << failures << " check(s) failed" << endl;
        return 1;
    }
    cout << "All LIMDDSubspace checks passed" << endl;
    return 0;
}
