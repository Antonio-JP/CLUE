/**
 * Tests for LIMDDSubspace: its vector operations are compared with the dense vectors
 * that QolDDer's edges represent.
*/
#include "Linalg.hpp"

#include <cmath>
#include <complex>
#include <cstdlib>
#include <iostream>
#include <stdexcept>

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

        qc::QuantumComputation circuit(n);
        circuit.h(0);
        bool rejected = false;
        try { space.apply(u, circuit); } catch (const logic_error&) { rejected = true; }
        check(rejected, "apply rejects gates that are not translated yet");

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
    Diagram* diagram = diagram_init_args(1 << 8, 1 << 8, 1e-14, NORM_LOW, true);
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

int main() {
    test_operations();
    test_subspace();
    test_garbage_collection();

    if (failures > 0) {
        cerr << failures << " check(s) failed" << endl;
        return 1;
    }
    cout << "All LIMDDSubspace checks passed" << endl;
    return 0;
}
