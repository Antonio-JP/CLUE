#include "Linalg.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <stdexcept>

#include "dd/GateMatrixDefinitions.hpp"
#include "operations/CompoundOperation.hpp"

/******************************************************************************************************************/
// Translation of mqt-core circuits into QolDDer gates
//
// Every operation is applied in place to a LIMDD root edge, with the same matrix as mqt-core gives it (so that
// LIMDDSubspace and DDSubspace compute the same results). Qubit q of mqt-core is qubit q of QolDDer (in both,
// qubit 0 is the least significant bit). Negative controls are turned into positive ones by applying X before
// and after the gate (X only changes the root label of a LIMDD). Gates with two or more controls use QolDDer's
// native multi-controlled gates (mcx, mcy, mcz, mcp) where they exist, and are decomposed into them otherwise.

using GateMatrix = dd::GateMatrix; // Matrix [[m[0], m[1]], [m[2], m[3]]] of a single-qubit gate
using Complex = std::complex<double>;

static constexpr double MATRIX_TOLERANCE = 1e-12;

static string gate_name(qc::OpType type) { return qc::toString(type); }

/* The matrix mqt-core uses for a single-qubit gate (cf. getStandardOperationDD in mqt-core's dd/Operations.hpp) */
static GateMatrix single_qubit_matrix(qc::OpType type, const vector<dd::fp>& parameter) {
    switch (type) {
        case qc::I: return dd::I_MAT;
        case qc::H: return dd::H_MAT;
        case qc::X: return dd::X_MAT;
        case qc::Y: return dd::Y_MAT;
        case qc::Z: return dd::Z_MAT;
        case qc::S: return dd::S_MAT;
        case qc::Sdg: return dd::SDG_MAT;
        case qc::T: return dd::T_MAT;
        case qc::Tdg: return dd::TDG_MAT;
        case qc::V: return dd::V_MAT;
        case qc::Vdg: return dd::VDG_MAT;
        case qc::SX: return dd::SX_MAT;
        case qc::SXdg: return dd::SXDG_MAT;
        case qc::U: return dd::uMat(parameter[2], parameter[1], parameter[0]); // parameters (theta, phi, lambda)
        case qc::U2: return dd::u2Mat(parameter[1], parameter[0]); // parameters (phi, lambda)
        case qc::P: return dd::pMat(parameter[0]);
        case qc::RX: return dd::rxMat(parameter[0]);
        case qc::RY: return dd::ryMat(parameter[0]);
        case qc::RZ: return dd::rzMat(parameter[0]);
        default: throw logic_error("LIMDDSubspace: '" + gate_name(type) + "' is not a single-qubit gate");
    }
}
/**
 * Angles with m = e^{i gamma} U(theta, phi, lambda) for a unitary 2x2 matrix m, where U is the U gate of OpenQASM:
 * U(theta, phi, lambda) = [[cos(theta/2), -e^{i lambda} sin(theta/2)], [e^{i phi} sin(theta/2), e^{i (phi + lambda)} cos(theta/2)]]
*/
static void u_angles(const GateMatrix& m, double& theta, double& phi, double& lambda, double& gamma) {
    theta = 2 * atan2(abs(m[2]), abs(m[0]));
    if (abs(m[0]) > MATRIX_TOLERANCE) {
        gamma = arg(m[0]);
        if (abs(m[2]) > MATRIX_TOLERANCE) {
            phi = arg(m[2]) - gamma;
            lambda = arg(-m[1]) - gamma;
        } else { // Diagonal matrix: only phi + lambda matters
            phi = 0;
            lambda = arg(m[3]) - gamma;
        }
    } else { // Anti-diagonal matrix: only phi - lambda matters
        gamma = 0;
        phi = arg(m[2]);
        lambda = arg(-m[1]);
    }
}

/* Applies an uncontrolled single-qubit gate */
static void apply_single_qubit(Diagram* diagram, LIMDDEdge* state, qc::OpType type, size_t target, const vector<dd::fp>& parameter) {
    switch (type) {
        case qc::I: return;
        case qc::X: edge_apply_x(state, target); return;
        case qc::Y: edge_apply_y(state, target); return;
        case qc::Z: edge_apply_z(state, target); return;
        case qc::H: edge_apply_h(diagram, state, target); return;
        case qc::S: edge_apply_s(diagram, state, target); return;
        case qc::Sdg: edge_apply_sdg(diagram, state, target); return;
        case qc::T: edge_apply_t(diagram, state, target); return;
        case qc::Tdg: edge_apply_tdg(diagram, state, target); return;
        case qc::V: edge_apply_ps_rx(diagram, state, target, qc::PI_2); return; // V = RX(pi/2)
        case qc::Vdg: edge_apply_ps_rx(diagram, state, target, -qc::PI_2); return;
        case qc::SX: edge_apply_ps_sx(diagram, state, target); return;
        case qc::SXdg: edge_apply_ps_sxdg(diagram, state, target); return;
        case qc::U: edge_apply_ps_u(diagram, state, target, parameter[0], parameter[1], parameter[2]); return;
        case qc::U2: edge_apply_ps_u(diagram, state, target, qc::PI_2, parameter[0], parameter[1]); return;
        case qc::P: edge_apply_p(diagram, state, target, parameter[0]); return;
        case qc::RX: edge_apply_ps_rx(diagram, state, target, parameter[0]); return;
        case qc::RY: edge_apply_ps_ry(diagram, state, target, parameter[0]); return;
        case qc::RZ: edge_apply_rz(diagram, state, target, parameter[0]); return;
        default: throw logic_error("LIMDDSubspace: the gate '" + gate_name(type) + "' is not supported");
    }
}
/* Applies the single-qubit gate with matrix m on `target`, controlled by `control` */
static void apply_controlled_matrix(Diagram* diagram, LIMDDEdge* state, size_t control, size_t target, const GateMatrix& m) {
    if (abs(m[1]) < MATRIX_TOLERANCE && abs(m[2]) < MATRIX_TOLERANCE) {
        Scalar alpha{{m[0].real(), m[0].imag()}}, beta{{m[3].real(), m[3].imag()}};
        edge_apply_controlled_diagonal(diagram, state, control, target, &alpha, &beta);
    } else {
        double theta, phi, lambda, gamma;
        u_angles(m, theta, phi, lambda, gamma);
        edge_apply_cu(diagram, state, control, target, theta, phi, lambda, gamma);
    }
}
/* Applies a single-qubit gate with one (positive) control */
static void apply_controlled(Diagram* diagram, LIMDDEdge* state, qc::OpType type, size_t control, size_t target, const vector<dd::fp>& parameter) {
    switch (type) {
        case qc::I: return;
        case qc::X: edge_apply_cnot(diagram, state, control, target); return;
        case qc::Y: edge_apply_cy(diagram, state, control, target); return;
        case qc::Z: edge_apply_cz(diagram, state, control, target); return;
        case qc::S: edge_apply_cp(diagram, state, control, target, qc::PI_2); return;
        case qc::Sdg: edge_apply_cp(diagram, state, control, target, -qc::PI_2); return;
        case qc::T: edge_apply_cp(diagram, state, control, target, qc::PI_4); return;
        case qc::Tdg: edge_apply_cp(diagram, state, control, target, -qc::PI_4); return;
        case qc::P: edge_apply_cp(diagram, state, control, target, parameter[0]); return;
        case qc::RX: edge_apply_crx(diagram, state, control, target, parameter[0]); return;
        case qc::RY: edge_apply_cry(diagram, state, control, target, parameter[0]); return;
        case qc::RZ: edge_apply_crz(diagram, state, control, target, parameter[0]); return;
        default: apply_controlled_matrix(diagram, state, control, target, single_qubit_matrix(type, parameter)); return;
    }
}
/* Applies a Toffoli gate (the Clifford+T decomposition used by QolDDer's qasm simulator) */
/**
 * Angles with m = e^{i alpha} RZ(beta) RY(gamma) RZ(delta) for a unitary 2x2 matrix m (ZYZ decomposition), where
 * RZ(beta) RY(gamma) RZ(delta) = [[e^{-i(beta+delta)/2} cos(gamma/2), -e^{-i(beta-delta)/2} sin(gamma/2)],
 *                                 [e^{i(beta-delta)/2} sin(gamma/2),   e^{i(beta+delta)/2} cos(gamma/2)]]
*/
static void zyz_angles(const GateMatrix& m, double& alpha, double& beta, double& gamma, double& delta) {
    alpha = arg(m[0] * m[3] - m[1] * m[2]) / 2; // det(m) = e^{2 i alpha}
    Complex a = m[0] * std::polar(1., -alpha), b = m[2] * std::polar(1., -alpha); // First column of the SU(2) part
    gamma = 2 * atan2(abs(b), abs(a));
    double sum = abs(a) > MATRIX_TOLERANCE ? -2 * arg(a) : 0;       // beta + delta (free when cos(gamma/2) = 0)
    double difference = abs(b) > MATRIX_TOLERANCE ? 2 * arg(b) : 0; // beta - delta (free when sin(gamma/2) = 0)
    beta = (sum + difference) / 2;
    delta = (sum - difference) / 2;
}
/**
 * Applies the single-qubit gate with matrix m on `target`, controlled by two or more (positive) `controls`, using
 * QolDDer's native multi-controlled gates:
 *   - X, Y and Z become mcx, mcy and mcz;
 *   - a diagonal matrix diag(a, b) becomes mcp(controls, arg a) . mcp(controls + target, arg b - arg a);
 *   - any other matrix uses C^k(m) = mcp(controls, alpha) . A . C^k(X) . B . C^k(X) . C, with the ZYZ decomposition
 *     m = e^{i alpha} RZ(beta) RY(gamma) RZ(delta), A = RZ(beta) RY(gamma/2), B = RY(-gamma/2) RZ(-(delta+beta)/2)
 *     and C = RZ((delta-beta)/2), so that A B C = I and A X B X C = RZ(beta) RY(gamma) RZ(delta) (Barenco et al.,
 *     1995, Lemma 5.1); A, B and C are uncontrolled.
*/
static void apply_multi_controlled(Diagram* diagram, LIMDDEdge* state, qc::OpType type, const vector<size_t>& controls, size_t target, const vector<dd::fp>& parameter) {
    switch (type) {
        case qc::I: return;
        case qc::X: edge_apply_mcx(diagram, state, controls.data(), controls.size(), target); return;
        case qc::Y: edge_apply_mcy(diagram, state, controls.data(), controls.size(), target); return;
        default: break;
    }
    vector<size_t> all_qubits = controls;
    all_qubits.push_back(target);
    if (type == qc::Z) { edge_apply_mcz(diagram, state, all_qubits.data(), all_qubits.size()); return; }

    GateMatrix m = single_qubit_matrix(type, parameter);
    if (abs(m[1]) < MATRIX_TOLERANCE && abs(m[2]) < MATRIX_TOLERANCE) {
        double phase_0 = arg(m[0]), phase_1 = arg(m[3]) - arg(m[0]);
        if (abs(phase_0) > MATRIX_TOLERANCE) { edge_apply_mcp(diagram, state, controls.data(), controls.size(), phase_0); }
        if (abs(phase_1) > MATRIX_TOLERANCE) { edge_apply_mcp(diagram, state, all_qubits.data(), all_qubits.size(), phase_1); }
        return;
    }
    double alpha, beta, gamma, delta;
    zyz_angles(m, alpha, beta, gamma, delta);
    edge_apply_rz(diagram, state, target, (delta - beta) / 2);                     // C
    edge_apply_mcx(diagram, state, controls.data(), controls.size(), target);
    edge_apply_rz(diagram, state, target, -(delta + beta) / 2);                    // B
    edge_apply_ps_ry(diagram, state, target, -gamma / 2);
    edge_apply_mcx(diagram, state, controls.data(), controls.size(), target);
    edge_apply_ps_ry(diagram, state, target, gamma / 2);                           // A
    edge_apply_rz(diagram, state, target, beta);
    if (abs(alpha) > MATRIX_TOLERANCE) { edge_apply_mcp(diagram, state, controls.data(), controls.size(), alpha); }
}
/* Applies a gate whose controls are all positive */
static void apply_positive_controlled(Diagram* diagram, LIMDDEdge* state, qc::OpType type, const vector<size_t>& controls, const vector<size_t>& targets, const vector<dd::fp>& parameter) {
    if (type == qc::GPhase) {
        // mqt-core's simulation ignores the controls of a global phase: we refuse them rather than disagree
        if (!controls.empty()) {
            throw logic_error("LIMDDSubspace: controlled global phases are not supported");
        }
        Scalar phase{{cos(parameter[0]), sin(parameter[0])}};
        edge_scale(state, &phase);
        return;
    }
    if (type == qc::SWAP && !controls.empty()) { // Controlled SWAP(a, b) = CX(b, a) . (controls + a)-controlled X(b) . CX(b, a)
        vector<size_t> extended_controls = controls;
        extended_controls.push_back(targets[0]);
        edge_apply_cnot(diagram, state, targets[1], targets[0]);
        apply_positive_controlled(diagram, state, qc::X, extended_controls, {targets[1]}, parameter);
        edge_apply_cnot(diagram, state, targets[1], targets[0]);
        return;
    }
    if (qc::isTwoQubitGate(type)) {
        if (!controls.empty()) {
            throw logic_error("LIMDDSubspace: the controlled two-qubit gate '" + gate_name(type) + "' is not supported");
        }
        switch (type) {
            case qc::SWAP: edge_apply_swap(diagram, state, targets[0], targets[1]); return;
            case qc::RZZ: edge_apply_rzz(diagram, state, targets[0], targets[1], parameter[0]); return;
            case qc::RXX: edge_apply_composed_rxx(diagram, state, targets[0], targets[1], parameter[0]); return;
            case qc::RYY: edge_apply_composed_ryy(diagram, state, targets[0], targets[1], parameter[0]); return;
            default: throw logic_error("LIMDDSubspace: the two-qubit gate '" + gate_name(type) + "' is not supported");
        }
    }
    switch (controls.size()) {
        case 0: apply_single_qubit(diagram, state, type, targets[0], parameter); return;
        case 1: apply_controlled(diagram, state, type, controls[0], targets[0], parameter); return;
        default: apply_multi_controlled(diagram, state, type, controls, targets[0], parameter); return;
    }
}
/* Applies one operation of a circuit to `state`, in place */
static void apply_operation(Diagram* diagram, LIMDDEdge* state, const qc::Operation& operation) {
    if (const auto* compound = dynamic_cast<const qc::CompoundOperation*>(&operation)) {
        for (const auto& inner : *compound) { apply_operation(diagram, state, *inner); }
        return;
    }
    qc::OpType type = operation.getType();
    if (type == qc::Barrier) { return; }
    if (!operation.isStandardOperation() || operation.isSymbolicOperation()) {
        throw logic_error("LIMDDSubspace: the operation '" + operation.getName() + "' is not a unitary gate with numeric parameters");
    }

    vector<size_t> controls, negative_controls, targets;
    for (const qc::Control& control : operation.getControls()) {
        controls.push_back(control.qubit);
        if (control.type == qc::Control::Type::Neg) { negative_controls.push_back(control.qubit); }
    }
    for (qc::Qubit target : operation.getTargets()) { targets.push_back(target); }

    for (size_t qubit : negative_controls) { edge_apply_x(state, qubit); } // Negative controls become positive
    apply_positive_controlled(diagram, state, type, controls, targets, operation.getParameter());
    for (size_t qubit : negative_controls) { edge_apply_x(state, qubit); }
}
/* Whether a permutation of qubits maps every qubit to itself */
static bool is_identity(const qc::Permutation& permutation) {
    for (const auto& [from, to] : permutation) {
        if (from != to) { return false; }
    }
    return true;
}

/******************************************************************************************************************/
// LIMDDSubspace

/* Node-table load factor at which garbage is collected (the same value as QolDDer's qasm simulator) */
static constexpr double GC_LOAD_FACTOR = 0.7;

LIMDDSubspace::LIMDDSubspace(luint qbits, double error, Diagram* dgm) :
    Subspace<LIMDDEdge, qc::QuantumComputation, dd::ComplexValue>(static_cast<luint>(pow(2, qbits)), error),
    nQbits(qbits),
    diagram(dgm), // Computation on this subspace work with a particular diagram
    gc_load_factor(GC_LOAD_FACTOR) { }

double LIMDDSubspace::norm(LIMDDEdge* v) {
    Scalar* normsq = normsq_edge(this->diagram, v); // QolDDer caches the squared norm of every node
    double result = sqrt(normsq->c.real);
    scalar_free(normsq);
    return result;
}
LIMDDEdge* LIMDDSubspace::apply(LIMDDEdge* v, qc::QuantumComputation& M) {
    // QolDDer only checks qubit indices with asserts (disabled in release builds)
    if (M.getNqubits() > this->nQbits) {
        throw logic_error("LIMDDSubspace: the circuit has " + to_string(M.getNqubits()) + " qubits, but the vectors have " + to_string(this->nQbits));
    }
    // mqt-core's simulation resolves qubit layouts and permutations, which the translation of gates does not
    if (!is_identity(M.initialLayout) || !is_identity(M.outputPermutation) ||
        any_of(M.getGarbage().begin(), M.getGarbage().end(), [](bool garbage) { return garbage; })) {
        throw logic_error("LIMDDSubspace: circuits with a qubit layout, an output permutation or garbage qubits are not supported");
    }
    // As mqt-core's simulation (used by DDSubspace), the global phase of M is not applied: only GPhase operations are

    LIMDDEdge* result = this->track(edge_create_copy(v)); // QolDDer applies gates in place: we work on a copy
    try {
        for (const auto& operation : M) {
            apply_operation(this->diagram, result, *operation);
            this->collect_garbage_if_needed(); // Long circuits create many intermediate nodes
        }
    } catch (...) {
        this->free_vector(result);
        throw;
    }
    return result;
}
LIMDDEdge* LIMDDSubspace::scale(LIMDDEdge* v, dd::ComplexValue c) {
    LIMDDEdge* result = edge_create_copy(v); // edge_scale works in place: we scale a copy
    Scalar factor{{c.r, c.i}};
    edge_scale(result, &factor); // Only the root label changes: no new nodes are created
    return this->track(result);
}
LIMDDEdge* LIMDDSubspace::add(LIMDDEdge* u, LIMDDEdge* v) {
    LIMDDEdge* result = this->track(edges_plus(this->diagram, u, v));
    this->collect_garbage_if_needed();
    return result;
}
dd::ComplexValue LIMDDSubspace::inner_product(LIMDDEdge* u, LIMDDEdge* v) {
    // QolDDer's edges_inner_product(a, b) computes sum_i a_i * conj(b_i) = <b|a>, while mqt-core's
    // innerProduct(x, y) (used by DDSubspace) computes <x|y>. We swap the arguments to compute <u|v>.
    Scalar* product = edges_inner_product(this->diagram, v, u);
    dd::ComplexValue result(product->c.real, product->c.imag);
    scalar_free(product);
    return result;
}
LIMDDEdge* LIMDDSubspace::conjugate(LIMDDEdge* v) {
    LIMDDEdge* result = this->track(edge_conjugate(this->diagram, v));
    this->collect_garbage_if_needed();
    return result;
}
void LIMDDSubspace::free_vector(LIMDDEdge* v) {
    this->live_vectors.erase(v);
    edge_free(v);
}
string LIMDDSubspace::print_vector(LIMDDEdge* v) {
    Scalar* amplitudes = edge_to_vector(this->diagram, v); // Array of 2^n amplitudes, allocated with malloc
    vector<dd::ComplexValue> dense(this->dim);
    for (luint i = 0; i < this->dim; i++) {
        dense[i] = dd::ComplexValue(amplitudes[i].c.real, amplitudes[i].c.imag);
    }
    free(amplitudes);
    return vector_to_string(dense);
}

LIMDDEdge* LIMDDSubspace::track(LIMDDEdge* v) {
    this->live_vectors.insert(v);
    return v;
}
void LIMDDSubspace::collect_garbage_if_needed() {
    if (nodetable_load_factor(this->diagram->nodetable) > this->gc_load_factor) {
        this->collect_garbage();
    }
}
void LIMDDSubspace::collect_garbage() {
    vector<NodeID> roots;
    roots.reserve(this->live_vectors.size());
    for (LIMDDEdge* edge : this->live_vectors) {
        roots.push_back(edge->node_id);
    }
    // Many live vectors share their root node (e.g. scaled copies of a basis vector)
    sort(roots.begin(), roots.end());
    roots.erase(unique(roots.begin(), roots.end()), roots.end());
    diagram_protect_and_gc_n_roots(this->diagram, roots.data(), roots.size());

    // The live vectors may keep the table above the threshold. Collecting again only once the table has
    // grown as much again keeps the cost of collections (proportional to the live nodes) amortized.
    this->gc_load_factor = max(GC_LOAD_FACTOR, 2 * nodetable_load_factor(this->diagram->nodetable));
}
