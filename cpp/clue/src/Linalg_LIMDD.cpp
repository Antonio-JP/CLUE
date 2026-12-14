#include "Linalg.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>

/******************************************************************************************************************/
// LIMDDSubspace

/* Node-table load factor at which garbage is collected (the same value as QolDDer's qasm simulator) */
static constexpr double GC_LOAD_FACTOR = 0.7;

/**
 * Applies one operation of a circuit to `state`, in place.
 *
 * TODO: translate mqt-core operations into QolDDer gates (including the global phase of the circuit).
 * Until then, every operation is rejected.
*/
static void apply_operation(Diagram* diagram, LIMDDEdge* state, const qc::Operation& operation) {
    (void) diagram; (void) state;
    throw logic_error("LIMDDSubspace: the operation '" + operation.getName() + "' cannot be applied to a LIMDD yet");
}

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
