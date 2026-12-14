/**
 * Runs the same experiment instances with the DDSIM reduction (vectors as QMDDs, mqt-core) and with the LIMDD
 * reduction (vectors as LIMDDs, QolDDer) and compares them: the dimension of the lumping, the reduced matrix, the
 * number of nodes of the basis vectors and the time of the reduction.
 *
 * Usage:
 *     CLUE_compare_backends <sat|maxcut|search|benchmark name> [-m min] [-M max] [-r repeats] [-obs observable] [-seed seed]
 *
 * It writes one CSV row per instance to the standard output (the experiments log to the standard error), and a
 * summary in lines starting with '#'. Run it from build/apps: benchmark circuits are read from a path relative to it.
*/
#include <iostream>
#include <vector>
#include <boost/algorithm/string.hpp>
#include <cmath>
#include <cstdlib>
#include <string>

#include "experiments/Experiment.hpp"
#include "experiments/SATExperiment.hpp"
#include "experiments/CUTExperiment.hpp"
#include "experiments/GroverExperiment.hpp"
#include "experiments/BenchmarkExperiment.hpp"

using namespace std;

/* Largest difference between entries of the reduced matrices for which both reductions agree */
static constexpr double MATRIX_TOLERANCE = 1e-6;

/* The same instances as main_script for the same state of rand() */
static Experiment* generate_example(string name, luint size, ExperimentType type, string observable, dd::Package<>* package) {
    string upper = boost::to_upper_copy<std::string>(name);
    if (upper == "SAT") {
        return SATFormula::random(size, static_cast<luint>(rand())%(2*size) + size, true, 3UL, type, package);
    } else if (upper == "MAXCUT") {
        return UndirectedGraph::random(size, 1./3., type, package);
    } else if (upper == "SEARCH") {
        return QuantumSearch::random(size, type, package);
    } else {
        try {
            return new BenchmarkExperiment(size, name, observable, type, package);
        } catch (const domain_error& err) {
            throw logic_error("The given class of experiments is not recognized.");
        }
    }
}

struct Result {
    string error;       // Empty if the reduction succeeded
    luint dimension = 0;
    long nodes = -1, max_nodes = -1;
    double reduction_time = -1.;
    dd::CMat reduced;
};

/* Runs the instance given by `seed` with the reduction `type` */
static Result run_instance(const string& name, luint size, ExperimentType type, const string& observable, unsigned seed) {
    Result result;
    dd::Package<>* package = new dd::Package<>(size);
    Experiment* experiment = nullptr;
    try {
        srand(seed); // The same seed gives the same random instance for both reductions
        experiment = generate_example(name, size, type, observable, package);
        experiment->run();
        result.reduced = experiment->reduced_matrix();
        result.dimension = result.reduced.size();
        result.nodes = experiment->basis_node_count();
        result.max_nodes = experiment->max_basis_node_count();
        result.reduction_time = experiment->reduction_time();
    } catch (const exception& e) {
        result.error = e.what();
        if (result.error.empty()) { result.error = "unknown error"; }
    }
    delete experiment;
    delete package;
    return result;
}

/* Largest difference between the entries of two matrices of the same size */
static double max_difference(const dd::CMat& A, const dd::CMat& B) {
    double result = 0.;
    for (luint i = 0; i < A.size(); i++) {
        for (luint j = 0; j < A[i].size(); j++) {
            result = max(result, abs(A[i][j] - B[i][j]));
        }
    }
    return result;
}

/* Text without the CSV delimiter nor line breaks */
static string csv_text(string text) {
    replace(text.begin(), text.end(), ',', ';');
    replace(text.begin(), text.end(), '\n', ' ');
    return text;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        cerr << "Usage: " << argv[0] << " <sat|maxcut|search|benchmark name> [-m min] [-M max] [-r repeats] [-obs observable] [-seed seed]" << endl;
        return -1;
    }
    string name = argv[1], observable = "H";
    luint m = 5, M = 5, repeats = 1;
    unsigned seed = 1;
    for (int i = 2; i < argc; i += 2) {
        string option = argv[i];
        if (i + 1 >= argc) { cerr << "Missing value for " << option << endl; return -1; }
        string value = argv[i+1];
        if (option == "-m") { m = stoul(value); }
        else if (option == "-M") { M = stoul(value); }
        else if (option == "-r" || option == "-repeats") { repeats = stoul(value); }
        else if (option == "-obs") { observable = value; }
        else if (option == "-seed") { seed = static_cast<unsigned>(stoul(value)); }
        else { cerr << "Error in arguments: found " << option << endl; return -1; }
    }

    cout << "experiment,size,seed,status,dim_ddsim,dim_limdd,matrix_difference,"
         << "nodes_ddsim,nodes_limdd,max_nodes_ddsim,max_nodes_limdd,time_ddsim,time_limdd" << endl;
    luint agree = 0, differ = 0, errors = 0;
    for (luint size = m; size <= M; size++) {
        for (luint execution = 0; execution < repeats; execution++, seed++) {
            Result dd = run_instance(name, size, ExperimentType::DDSIM, observable, seed);
            Result limdd = run_instance(name, size, ExperimentType::LIMDD, observable, seed);

            string status;
            double difference = -1.;
            if (!dd.error.empty()) {
                status = "ddsim error: " + dd.error;
            } else if (!limdd.error.empty()) {
                status = "limdd error: " + limdd.error;
            } else if (dd.dimension != limdd.dimension) {
                status = "dimensions differ";
            } else {
                difference = max_difference(dd.reduced, limdd.reduced);
                status = (difference <= MATRIX_TOLERANCE) ? "agree" : "matrices differ";
            }
            if (status == "agree") { agree++; }
            else if (dd.error.empty() && limdd.error.empty()) { differ++; }
            else { errors++; }

            auto known = [](bool known, auto value) { return known ? std::to_string(value) : string(""); };
            bool dd_ok = dd.error.empty(), limdd_ok = limdd.error.empty();
            cout << name << "," << size << "," << seed << "," << csv_text(status) << ","
                 << known(dd_ok, dd.dimension) << "," << known(limdd_ok, limdd.dimension) << ","
                 << (difference >= 0. ? std::to_string(difference) : string("")) << ","
                 << known(dd_ok, dd.nodes) << "," << known(limdd_ok, limdd.nodes) << ","
                 << known(dd_ok, dd.max_nodes) << "," << known(limdd_ok, limdd.max_nodes) << ","
                 << known(dd_ok, dd.reduction_time) << "," << known(limdd_ok, limdd.reduction_time) << endl;
        }
    }
    cout << "# " << agree << " instance(s) agree, " << differ << " differ, " << errors << " could not be run with both reductions" << endl;
    return differ > 0 ? 1 : 0;
}
