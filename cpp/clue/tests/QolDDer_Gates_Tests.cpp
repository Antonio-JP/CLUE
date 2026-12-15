/**
 * Regression test for a QolDDer bug: controlled gates sometimes gave wrong states in a diagram that had been used
 * for a while.
 *
 * Every controlled gate of QolDDer is applied, with every pair (control, target), to random states like those of
 * the SAT lumping (sums of |+>^n states with controlled phases, X gates and CNOTs), and compared with mqt-core.
 * This is done twice: with one diagram for the whole run, and with a fresh diagram for each state.
 *
 * The bug (QolDDer a416b30, default scalar threshold 1e-14): with one diagram for the whole run, up to a hundred
 * results were wrong, with errors up to about 0.7; with a fresh diagram per state, all were exact. The cause was
 * numerical. A cancellation in edges_plus leaves a residue just above the scalar threshold (|a - a| ~ 1e-14). With
 * low factoring (NORM_LOW, then the default) such a residue on a low edge became the divisor: the node got a high
 * scalar of ~1e13 and its incoming label a scalar of ~1e-14. QolDDer snaps scalars to stored ones, and tests them
 * for zero, with an ABSOLUTE threshold, so that tiny label could change by a large relative amount, an O(1) error in
 * the state. make_edge also snapped the tiny intermediate top scalar before high determinism multiplied it by the
 * huge high scalar. Why the age of the diagram matters: in a long-used scalar storage, O(1) values that should cancel
 * exactly snap to different stored values up to the threshold apart, so the cancellation leaves a residue of at least
 * the threshold (1191 of 3933 cancellations in the long-lived run, 1 of 3482 with fresh diagrams). From a threshold
 * of 1e-12 all residues are below it and are rounded to zero; at 1e-16 plain rounding already leaves residues above it.
 * Fixed in QolDDer by making NORM_MAX (|high scalar| <= 1) the default and by snapping the top scalar only once it is
 * final. Each change alone still left wrong results at some thresholds.
 *
 * Usage: CLUE_QolDDer_Gates_Tests [scalar threshold]
 * The test fails (exit code 1) if any result is wrong.
*/
#include "Linalg.hpp"

#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <random>

#include "dd/Simulation.hpp"

using DenseVector = vector<complex<double>>;

static const size_t N_QUBITS = 5;
static const int STATES = 40;             // States per gate
static const double TOLERANCE = 1e-9;     // Largest error of a correct result
static double scalar_threshold = 1e-14;   // QolDDer's default
static mt19937 random_engine(7);           // Fixed seed: the run is deterministic

static Diagram* new_diagram() { return diagram_init_args(1 << 20, 1 << 16, scalar_threshold, NORM_MAX, true); }  // NORM_MAX: as diagram_init()
static DenseVector dense(Diagram* diagram, LIMDDEdge* edge) {
    Scalar* amplitudes = edge_to_vector(diagram, edge);
    DenseVector result(1UL << N_QUBITS);
    for (size_t i = 0; i < result.size(); i++) { result[i] = {amplitudes[i].c.real, amplitudes[i].c.imag}; }
    free(amplitudes);
    return result;
}
static double max_difference(const DenseVector& a, const DenseVector& b) {
    double result = 0;
    for (size_t i = 0; i < a.size(); i++) { result = max(result, abs(a[i] - b[i])); }
    return result;
}

/* A state like those of the SAT lumping: |+>^n with controlled phases, X gates and CNOTs (control above target) */
static LIMDDEdge* structured_state(Diagram* diagram) {
    LIMDDEdge* state = diagram_create_all_zero_state_edge(diagram, N_QUBITS);
    for (size_t q = 0; q < N_QUBITS; q++) { edge_apply_h(diagram, state, q); }
    const double theta = -1. / 6.;
    for (int k = 0; k < 8; k++) {
        size_t a = random_engine() % N_QUBITS, b = random_engine() % N_QUBITS;
        if (a == b) { continue; }
        size_t high = max(a, b), low = min(a, b);
        bool flip = random_engine() % 2;
        if (flip) { edge_apply_x(state, low); }
        switch (random_engine() % 3) {
            case 0: edge_apply_p(diagram, state, low, theta); break;
            case 1: {
                Scalar one{{1, 0}}, phase{{cos(theta), sin(theta)}};
                edge_apply_controlled_diagonal(diagram, state, high, low, &one, &phase);
                break;
            }
            default: edge_apply_cnot(diagram, state, high, low); break;
        }
        if (random_engine() % 2) { edge_apply_x(state, low); }
    }
    return state;
}
/* The sum of two structured states, as Gram-Schmidt creates */
static LIMDDEdge* random_state(Diagram* diagram) {
    LIMDDEdge* a = structured_state(diagram);
    LIMDDEdge* b = structured_state(diagram);
    uniform_real_distribution<double> coefficient(-1, 1);
    Scalar factor{{coefficient(random_engine), coefficient(random_engine)}};
    edge_scale(b, &factor);
    LIMDDEdge* sum = edges_plus(diagram, a, b);
    edge_free(a);
    edge_free(b);
    return sum;
}

using QolDDerGate = function<void(Diagram*, LIMDDEdge*, size_t, size_t)>;
using Reference = function<DenseVector(const DenseVector&, size_t, size_t, dd::Package<>&)>;
/* The reference result: the circuit built by `build` simulated by mqt-core */
static Reference mqt(function<void(qc::QuantumComputation&, size_t, size_t)> build) {
    return [build](const DenseVector& input, size_t control, size_t target, dd::Package<>& package) {
        qc::QuantumComputation circuit(N_QUBITS);
        build(circuit, control, target);
        return dd::simulate(&circuit, package.makeStateFromVector(input), package).getVector();
    };
}

int main(int argc, char** argv) {
    if (argc > 1) { scalar_threshold = atof(argv[1]); }
    const double theta = 0.7, phi = -1.1, lambda = 0.4, gamma = 0.9, alpha_angle = 0.3, beta_angle = -1.2;
    Scalar alpha{{cos(alpha_angle), sin(alpha_angle)}}, beta{{cos(beta_angle), sin(beta_angle)}};

    const vector<tuple<string, QolDDerGate, Reference>> gates = {
        {"edge_apply_cnot", [](auto d, auto e, auto c, auto t) { edge_apply_cnot(d, e, c, t); },
            mqt([](auto& q, auto c, auto t) { q.cx(c, t); })},
        {"edge_apply_cy", [](auto d, auto e, auto c, auto t) { edge_apply_cy(d, e, c, t); },
            mqt([](auto& q, auto c, auto t) { q.cy(c, t); })},
        {"edge_apply_cz", [](auto d, auto e, auto c, auto t) { edge_apply_cz(d, e, c, t); },
            mqt([](auto& q, auto c, auto t) { q.cz(c, t); })},
        {"edge_apply_cp", [&](auto d, auto e, auto c, auto t) { edge_apply_cp(d, e, c, t, theta); },
            mqt([&](auto& q, auto c, auto t) { q.cp(theta, c, t); })},
        {"edge_apply_controlled_diagonal", [&](auto d, auto e, auto c, auto t) { edge_apply_controlled_diagonal(d, e, c, t, &alpha, &beta); },
            [&](const DenseVector& input, size_t c, size_t t, dd::Package<>&) {
                DenseVector result = input;
                for (size_t i = 0; i < result.size(); i++) {
                    if ((i >> c) & 1) { result[i] *= polar(1., ((i >> t) & 1) ? beta_angle : alpha_angle); }
                }
                return result;
            }},
        {"edge_apply_cu", [&](auto d, auto e, auto c, auto t) { edge_apply_cu(d, e, c, t, theta, phi, lambda, gamma); },
            mqt([&](auto& q, auto c, auto t) { q.cu(theta, phi, lambda, c, t); q.p(gamma, c); })}, // Controlled e^{i gamma} U
        {"edge_apply_crx", [&](auto d, auto e, auto c, auto t) { edge_apply_crx(d, e, c, t, theta); },
            mqt([&](auto& q, auto c, auto t) { q.crx(theta, c, t); })},
        {"edge_apply_cry", [&](auto d, auto e, auto c, auto t) { edge_apply_cry(d, e, c, t, theta); },
            mqt([&](auto& q, auto c, auto t) { q.cry(theta, c, t); })},
        {"edge_apply_crz", [&](auto d, auto e, auto c, auto t) { edge_apply_crz(d, e, c, t, theta); },
            mqt([&](auto& q, auto c, auto t) { q.crz(theta, c, t); })},
        {"edge_apply_swap", [](auto d, auto e, auto c, auto t) { edge_apply_swap(d, e, c, t); },
            mqt([](auto& q, auto c, auto t) { q.swap(c, t); })},
    };

    dd::Package<> package(N_QUBITS);
    int total_wrong = 0;
    for (bool fresh_diagrams : {false, true}) {
        cout << (fresh_diagrams ? "A fresh diagram for each state" : "One diagram for the whole run")
             << " (scalar threshold " << scalar_threshold << "):" << endl;
        random_engine.seed(7);
        Diagram* diagram = new_diagram();
        for (const auto& [name, gate, reference] : gates) {
            int wrong[2] = {0, 0}, total[2] = {0, 0}; // [0]: control above the target, [1]: control below the target
            double worst[2] = {0, 0};
            for (int k = 0; k < STATES; k++) {
                if (fresh_diagrams) { diagram_free(diagram); diagram = new_diagram(); }
                LIMDDEdge* state = random_state(diagram);
                for (size_t control = 0; control < N_QUBITS; control++) {
                    for (size_t target = 0; target < N_QUBITS; target++) {
                        if (control == target) { continue; }
                        LIMDDEdge* result = edge_create_copy(state);
                        DenseVector input = dense(diagram, result);
                        gate(diagram, result, control, target);
                        double error = max_difference(dense(diagram, result), reference(input, control, target, package));
                        int below = control < target ? 1 : 0;
                        total[below]++;
                        if (error > TOLERANCE) { wrong[below]++; }
                        worst[below] = max(worst[below], error);
                        edge_free(result);
                    }
                }
                edge_free(state);
            }
            printf("  %-31s control above target: %3d/%3d wrong (worst error %.2g) | control below target: %3d/%3d wrong (worst error %.2g)\n",
                   name.c_str(), wrong[0], total[0], worst[0], wrong[1], total[1], worst[1]);
            total_wrong += wrong[0] + wrong[1];
        }
        diagram_free(diagram);
    }

    if (total_wrong > 0) {
        cerr << total_wrong << " wrong result(s)" << endl;
        return 1;
    }
    cout << "Every controlled gate of QolDDer gave the right result" << endl;
    return 0;
}
