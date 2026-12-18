#include "experiments/Experiment.hpp"

#include <boost/algorithm/string.hpp>
#include <memory>
#include "dd/FunctionalityConstruction.hpp"
#include "dd/Simulation.hpp"

// Auxiliar method to convert time clocks into double time
double time_to_double(clock_t& init, clock_t& end) {
    return (double(end - init) / double(CLOCKS_PER_SEC));
}

ExperimentType ExperimentType_fromString(string value) {
    string upper = boost::to_upper_copy<std::string>(value);
    if (upper == "DDSIM") {
        return ExperimentType::DDSIM;
    } else if (upper == "CLUE") {
        return ExperimentType::CLUE;
    } else if (upper == "DIRECT") {
        return ExperimentType::DIRECT;
    } else if (upper == "DDSIM_ALONE") {
        return ExperimentType::DDSIM_ALONE;
    } else if (upper == "LIMDD") {
        return ExperimentType::LIMDD;
    } else if (upper == "LIMDD_ALONE") {
        return ExperimentType::LIMDD_ALONE;
    } else {
        throw logic_error("Unrecognize experiment type from string (" + value + ")");
    }
}
string ExperimentType_toString(ExperimentType type) {
    switch (type) {
        case ExperimentType::CLUE:
            return "clue";
        case ExperimentType::DDSIM:
            return "ddsim";
        case ExperimentType::DIRECT:
            return "direct";
        case ExperimentType::DDSIM_ALONE:
            return "full_ddsim";
        case ExperimentType::LIMDD:
            return "limdd";
        case ExperimentType::LIMDD_ALONE:
            return "full_limdd";
        default:
            throw logic_error("Unrecognized type for experiment");
    }
}
// IMPLEMENTATION OF GENERIC METHODS OF CLASS Experiment

// PROTECTED METHODS
/* Method to get the observable for use with CLUE */
CCSparseVector Experiment::clue_observable() {
    CCSparseVector result = CCSparseVector(static_cast<luint>(pow(2, this->size())));
    if (this->observable == "H") {
        CC c = CC(1/sqrt(result.dimension()));
        for (luint i = 0; i < result.dimension(); i++) {
            result.set_value(i, c);
        }
    } else {
        result.set_value(stoul(this->observable), CC(1));
    }
    return result;
}
/**
 * The value of each qubit in the basis state given by a (non "H") observable for the DD backends.
 *
 * Note: the last qubit gets the least significant bit of the observable, so this state is not the basis vector
 * that clue_observable() uses (except for palindromic bit strings such as 0).
*/
static vector<bool> observable_bits(const string& observable, luint size) {
    int val = stoi(observable);
    vector<bool> binary = vector<bool>(size, false);
    for (luint i = size; i > 0 && val > 0; i--) {
        binary[i-1] = (val % 2 == 1);
        val /= 2;
    }
    return binary;
}
/* Method to get the observable for use with DD */
dd::vEdge Experiment::dd_observable() {
    dd::vEdge obs;
    if (this->observable == "H") {
        obs = this->package->makeBasisState(this->size(), vector<dd::BasisStates>(this->size(), dd::BasisStates::plus), 0);
    } else {
        obs = this->package->makeBasisState(this->size(), observable_bits(this->observable, this->size()), 0);
    }
    return obs;
}
/* Method to get the observable for use with LIMDD: the same state as dd_observable, on `diagram` */
LIMDDEdge* Experiment::limdd_observable(Diagram* diagram) {
    LIMDDEdge* obs = diagram_create_all_zero_state_edge(diagram, this->size());
    if (this->observable == "H") {
        for (luint q = 0; q < this->size(); q++) { edge_apply_h(diagram, obs, q); }
    } else {
        vector<bool> binary = observable_bits(this->observable, this->size());
        for (luint q = 0; q < this->size(); q++) {
            if (binary[q]) { edge_apply_x(obs, q); } // Qubit q is bit q of the index, as in mqt-core
        }
    }
    return obs;
}

// PRIVATE METHODS
/* Method that runs the CLUE reduction (only used when this->type == CLUE) */
void Experiment::run_clue() {
    cerr << "+++ [clue @ " << this->name << "] Computing CLUE reduction for " << this->name << endl;
    clock_t begin = clock();
    cerr << "+++ [clue @ " << this->name << "] Setting up observable (" << this->observable << ") and system..."<< endl;
    CCSparseVector obs = this->clue_observable();
    vector<CCSparseVector> U = this->matrix();
    // cerr << "+++ \t" << matrix_to_string(U) << endl;
    luint dimension = static_cast<luint>(pow(2, this->size()));

    cerr << "+++ [clue @ " << this->name << "] Computing lumping... (" << this->correct_size() << "/" << this->bound_size() << ") ";
    clock_t b_lumping = clock();
    CCSubspace lumping = CCSubspace(dimension);
    vector<vector<CCSparseVector>> matrices = {U};
    lumping.absorb_new_vector(&obs);
    lumping.minimal_invariant_space(matrices);
    cerr << " (" << lumping.dimension() << ")" << endl;
    cerr << "+++ [clue @ " << this->name << "] Getting the reduced U_P..." << endl;
    dd::CMat Uhat = lumping.reduced_matrix(U);
    clock_t a_lumping = clock();
    this->reduced = Uhat;

    cerr << "+++ [clue @ " << this->name << "] Getting the reduced U_B..." << endl;
    dd::CMat UB = this->matrix_B(Uhat);
    dd::CMat U_full = matmul(Uhat, UB);

    cerr << "+++ [clue @ " << this->name << "] Computing the iteration (U_P*U_B)^iterations..." << endl;
    clock_t b_iteration = clock();
    matrix_power(U_full, this->iterations);
    clock_t a_iteration = clock();

    clock_t end = clock();

    // We store the data
    this->red_ratio = static_cast<double>(lumping.dimension()) / static_cast<double>(dimension);
    this->red_time = time_to_double(b_lumping, a_lumping);
    this->it_time = time_to_double(b_iteration, a_iteration);
    this->tot_time = time_to_double(begin, end);

    cerr << "+++ [clue @ " << this->name << "] Full execution:\t ((" << this->to_csv() << "))" << endl;
 
    return;
}
/* Method that runs the DDSIM reduction (only used when this->type == DDSIM) */
void Experiment::run_ddsim() {
    cerr << "+++ [ddsim @ " << this->name << "] Computing DDSIM reduction for " << this->name << endl;
    clock_t begin = clock();
    cerr << "+++ [ddsim @ " << this->name << "] Setting up observable (" << this->observable << ") and system..."<< endl;
    dd::vEdge obs = this->dd_observable();
    double par_value = 1./(pow(2., static_cast<double>(this->size()))*static_cast<double>(10*this->iterations));
    double par_value_lump = 1./static_cast<double>(this->bound_size());
    qc::QuantumComputation* U_to_lump = this->quantum(par_value_lump);
    // cerr << "++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++" << endl << *U_to_lump << endl;
    // dd::mEdge circuit_dd = buildFunctionality(U_to_lump, *this->package);
    // dd::CMat unitary = circuit_dd.getMatrix(); 
    // assert(is_diagonal(unitary));
    // dd::CVec diagonal = get_diagonal(unitary);
    // cerr << "+++ [ddsim @ " << this->name << "] The diagonal: " << endl << vector_to_string(diagonal) << endl;
    qc::QuantumComputation* U = this->quantum(par_value);
    luint dimension = static_cast<luint>(pow(2, this->size()));

    cerr << "+++ [ddsim @ " << this->name << "] Computing lumping... (" << this->correct_size() << "/" << this->bound_size() << ") ";
    clock_t b_lumping = clock();
    DDSubspace lumping = DDSubspace(this->size(), 5e-5, this->package);
    vector<qc::QuantumComputation> circuits = {*U_to_lump};
    lumping.absorb_new_vector(&obs);
    lumping.minimal_invariant_space(circuits);
    cerr << "(" << lumping.dimension() << ")" << endl;
    cerr << "+++ [ddsim @ " << this->name << "] Getting the reduced U_P..." << endl;
    vector<vector<dd::ComplexValue>> or_Uhat = lumping.reduced_matrix(*U);
    dd::CMat Uhat = ComplexValue_to_complex(or_Uhat);
    clock_t a_lumping = clock();
    this->reduced = Uhat;
    this->basis_nodes = 0;
    this->max_basis_nodes = 0;
    for (dd::vEdge* vector : lumping.basis) { // Not timed: only for comparing the size of the diagrams
        long nodes = static_cast<long>(vector->size()); // Nodes of the diagram (the terminal included)
        this->basis_nodes += nodes;
        this->max_basis_nodes = max(this->max_basis_nodes, nodes);
    }
    cerr << "+++ [ddsim @ " << this->name << "] Basis of the lumping: " << this->basis_nodes << " nodes in total, at most " << this->max_basis_nodes << " in one vector" << endl;

    cerr << "+++ [ddsim @ " << this->name << "] Getting the reduced U_B..." << endl;
    dd::CMat UB = this->matrix_B(Uhat);
    dd::CMat U_full = matmul(Uhat, UB);

    cerr << "+++ [ddsim @ " << this->name << "] Computing the iteration (U_P*U_B)^iterations... (iterations = " << this->iterations << ")" << endl;
    clock_t b_iteration = clock();
    matrix_power(U_full, this->iterations);
    clock_t a_iteration = clock();

    clock_t end = clock();

    // We store the data
    this->red_ratio = static_cast<double>(lumping.dimension()) / static_cast<double>(dimension);
    this->red_time = time_to_double(b_lumping, a_lumping);
    this->it_time = time_to_double(b_iteration, a_iteration);
    this->tot_time = time_to_double(begin, end);

    if (U != U_to_lump) {
        delete U;
    }
    delete U_to_lump;
 
    return;
}
/* Method that runs the DIRECT reduction (only used when this->type == DIRECT) */
void Experiment::run_direct() {
    cerr << "+++ [direct @ " << this->name << "] Computing direct reduction for " << this->name << endl;
    clock_t begin = clock();
    luint dimension = static_cast<luint>(pow(2, this->size()));

    cerr << "+++ [direct @ " << this->name << "] Computing lumping... (" << this->correct_size() << "/" << this->bound_size() << ") " << endl;
    clock_t b_lumping = clock();
    array<dd::CMat, 2U> reduction = this->direct();
    dd::CMat& lumping = reduction[0];
    cerr << "+++ [direct @ " << this->name << "] Getting the reduced U_P..." << endl;
    dd::CMat& Uhat = reduction[1];
    clock_t a_lumping = clock();
    this->reduced = Uhat;

    cerr << "+++ [direct @ " << this->name << "] Getting the reduced U_B..." << endl;
    dd::CMat UB = this->matrix_B(Uhat);
    dd::CMat U_full = matmul(Uhat, UB);

    cerr << "+++ [direct @ " << this->name << "] Computing the iteration (U_P*U_B)^iterations..." << endl;
    clock_t b_iteration = clock();
    matrix_power(U_full, this->iterations);
    clock_t a_iteration = clock();

    clock_t end = clock();

    // We store the data
    this->red_ratio = static_cast<double>(lumping.size()) / static_cast<double>(dimension);
    this->red_time = time_to_double(b_lumping, a_lumping);
    this->it_time = time_to_double(b_iteration, a_iteration);
    this->tot_time = time_to_double(begin, end);
 
    return;
}
/* Method that runs the CLUE reduction (only used when this->type == DDSIM_ALONE) */
void Experiment::run_ddsim_alone() {
    cerr << "+++ [ddsim-only @ " << this->name << "] Computing DDSIM ONLY execution for " << this->name << endl;
    clock_t begin = clock();
    cerr << "+++ [ddsim-only @ " << this->name << "] Setting up observable (" << this->observable << ") and system..."<< endl;
    dd::vEdge obs = this->dd_observable();
    double par_value = 1./(pow(2., static_cast<double>(this->size()))*static_cast<double>(10*this->iterations));
    qc::QuantumComputation* U_P = this->quantum(par_value);
    qc::QuantumComputation* U_B = this->quantum_B(par_value);

    cerr << "+++ [ddsim-only @ " << this->name << "] Computing the iteration (U_P*U_B)^iterations..." << endl;
    clock_t b_iteration = clock();
    dd::vEdge current = obs; // We create a new vector for the current
    for (luint i = 0; i < this->iterations; i++) {
        current = dd::simulate<>(U_P, current, *package);
        current = dd::simulate<>(U_B, current, *package);
    }
    clock_t a_iteration = clock();
    clock_t end = clock();

    // We store the data
    this->red_time = 0.0;
    this->it_time = time_to_double(b_iteration, a_iteration);
    this->tot_time = time_to_double(begin, end);
 
    delete U_P; delete U_B;

    return;
}
/**
 * Method that runs the LIMDD reduction (only used when this->type == LIMDD).
 *
 * It is the DDSIM reduction with the vectors stored as LIMDDs (QolDDer) instead of QMDDs. Each execution uses a
 * diagram of its own (as the apps create a dd::Package for each execution), freed at the end.
*/
void Experiment::run_limdd() {
    cerr << "+++ [limdd @ " << this->name << "] Computing LIMDD reduction for " << this->name << endl;
    unique_ptr<Diagram, decltype(&diagram_free)> diagram(diagram_init(), diagram_free);
    clock_t begin = clock();
    cerr << "+++ [limdd @ " << this->name << "] Setting up observable (" << this->observable << ") and system..."<< endl;
    unique_ptr<LIMDDEdge, decltype(&edge_free)> obs(this->limdd_observable(diagram.get()), edge_free);
    double par_value = 1./(pow(2., static_cast<double>(this->size()))*static_cast<double>(10*this->iterations));
    double par_value_lump = 1./static_cast<double>(this->bound_size());
    qc::QuantumComputation* U_to_lump = this->quantum(par_value_lump);
    qc::QuantumComputation* U = this->quantum(par_value);
    auto free_circuits = [&]() { // As in run_ddsim
        if (U != U_to_lump) {
            delete U;
        }
        delete U_to_lump;
    };
    luint dimension = static_cast<luint>(pow(2, this->size()));

    try {
        cerr << "+++ [limdd @ " << this->name << "] Computing lumping... (" << this->correct_size() << "/" << this->bound_size() << ") ";
        clock_t b_lumping = clock();
        LIMDDSubspace lumping = LIMDDSubspace(this->size(), 5e-5, diagram.get());
        vector<qc::QuantumComputation> circuits = {*U_to_lump};
        lumping.absorb_new_vector(obs.get());
        lumping.minimal_invariant_space(circuits);
        cerr << "(" << lumping.dimension() << ")" << endl;
        cerr << "+++ [limdd @ " << this->name << "] Getting the reduced U_P..." << endl;
        vector<vector<dd::ComplexValue>> or_Uhat = lumping.reduced_matrix(*U);
        dd::CMat Uhat = ComplexValue_to_complex(or_Uhat);
        clock_t a_lumping = clock();
        this->reduced = Uhat;
        this->basis_nodes = 0;
        this->max_basis_nodes = 0;
        for (LIMDDEdge* vector : lumping.basis) { // Not timed: only for comparing the size of the diagrams
            long nodes = static_cast<long>(diagram_get_span_size(diagram.get(), vector->node_id)); // The terminal included
            this->basis_nodes += nodes;
            this->max_basis_nodes = max(this->max_basis_nodes, nodes);
        }
        cerr << "+++ [limdd @ " << this->name << "] Basis of the lumping: " << this->basis_nodes << " nodes in total, at most " << this->max_basis_nodes << " in one vector" << endl;

        cerr << "+++ [limdd @ " << this->name << "] Getting the reduced U_B..." << endl;
        dd::CMat UB = this->matrix_B(Uhat);
        dd::CMat U_full = matmul(Uhat, UB);

        cerr << "+++ [limdd @ " << this->name << "] Computing the iteration (U_P*U_B)^iterations... (iterations = " << this->iterations << ")" << endl;
        clock_t b_iteration = clock();
        matrix_power(U_full, this->iterations);
        clock_t a_iteration = clock();

        clock_t end = clock();

        // We store the data
        this->red_ratio = static_cast<double>(lumping.dimension()) / static_cast<double>(dimension);
        this->red_time = time_to_double(b_lumping, a_lumping);
        this->it_time = time_to_double(b_iteration, a_iteration);
        this->tot_time = time_to_double(begin, end);
    } catch (...) {
        free_circuits();
        throw;
    }
    free_circuits();

    return;
}
/**
 * Method that runs the iteration on LIMDD without reduction (only used when this->type == LIMDD_ALONE).
 *
 * It is the DDSIM_ALONE execution with the state stored as a LIMDD (QolDDer) instead of a QMDD. As in run_limdd, the
 * execution uses a diagram of its own, freed at the end.
*/
void Experiment::run_limdd_alone() {
    cerr << "+++ [limdd-only @ " << this->name << "] Computing LIMDD ONLY execution for " << this->name << endl;
    unique_ptr<Diagram, decltype(&diagram_free)> diagram(diagram_init(), diagram_free);
    clock_t begin = clock();
    cerr << "+++ [limdd-only @ " << this->name << "] Setting up observable (" << this->observable << ") and system..."<< endl;
    unique_ptr<LIMDDEdge, decltype(&edge_free)> obs(this->limdd_observable(diagram.get()), edge_free);
    double par_value = 1./(pow(2., static_cast<double>(this->size()))*static_cast<double>(10*this->iterations));
    unique_ptr<qc::QuantumComputation> U_P(this->quantum(par_value));
    unique_ptr<qc::QuantumComputation> U_B(this->quantum_B(par_value));

    cerr << "+++ [limdd-only @ " << this->name << "] Computing the iteration (U_P*U_B)^iterations..." << endl;
    // The subspace only applies the circuits: it keeps the current state safe from its garbage collection
    LIMDDSubspace simulator = LIMDDSubspace(this->size(), diagram.get());
    clock_t b_iteration = clock();
    LIMDDEdge* current = nullptr; // The current state, a vector of `simulator` (nullptr while it is still `obs`)
    try {
        for (luint i = 0; i < this->iterations; i++) {
            current = this->iterate_limdd(simulator, current == nullptr ? obs.get() : current, current != nullptr, *U_P);
            current = this->iterate_limdd(simulator, current, true, *U_B);
        }
    } catch (...) {
        if (current != nullptr) { simulator.release(current); }
        throw;
    }
    clock_t a_iteration = clock();
    clock_t end = clock();
    NodeID final_node = current == nullptr ? obs->node_id : current->node_id; // Not timed: only for comparing sizes
    cerr << "+++ [limdd-only @ " << this->name << "] Final state: " << diagram_get_span_size(diagram.get(), final_node) << " nodes" << endl;
    if (current != nullptr) { simulator.release(current); }

    // We store the data
    this->red_time = 0.0;
    this->it_time = time_to_double(b_iteration, a_iteration);
    this->tot_time = time_to_double(begin, end);

    return;
}
/* Applies `circuit` to `current` and returns the result (a vector of `simulator`); `current` is released if `owned` */
LIMDDEdge* Experiment::iterate_limdd(LIMDDSubspace& simulator, LIMDDEdge* current, bool owned, qc::QuantumComputation& circuit) {
    LIMDDEdge* next = simulator.simulate(current, circuit); // If this throws, `current` stays alive (the caller frees it)
    if (owned) { simulator.release(current); }
    return next;
}

// PUBLIC METHODS
/* Method that runs the experiment */
void Experiment::run() {
    if (!this->executed) {
        cerr << "+++ Executing experiment " << this->name << " of type " << ExperimentType_toString(this->type) << endl;
        switch (this->type)
        {
        case ExperimentType::CLUE:
            run_clue();
            break;
        case ExperimentType::DDSIM:
            run_ddsim();
            break;
        case ExperimentType::DIRECT:
            run_direct();
            break;
        case ExperimentType::DDSIM_ALONE:
            run_ddsim_alone();
            break;
        case ExperimentType::LIMDD:
            run_limdd();
            break;
        case ExperimentType::LIMDD_ALONE:
            run_limdd_alone();
            break;
        default:
            throw logic_error("Unexpected value for type of Experiment");
        }
        this->executed = true; // We avoid repeating computations
    }
    return;
}
/* Method that generate the CSV row for this experiment */
string Experiment::to_csv(char delimiter) {
    stringstream stream;
    stream << this->size()       << delimiter <<
              this->bound_size() << delimiter <<
              this->name         << delimiter << 
              this->observable   << delimiter <<
              this->red_time     << delimiter <<
              this->red_ratio    << delimiter <<
              this->iterations   << delimiter <<
              this->it_time      << delimiter <<
              this->tot_time     << delimiter <<
              this->to_string();

    return stream.str();
}