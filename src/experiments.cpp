#include "experiments.hpp"



experiments::ExperimentResult experiments::AnalyzeConvergence(
    const function &f, const function &f_derivative,
    const function &f_second_derivative, 
    double a, double b, 
    root_finding::RootFindingMethod method) {

    std::vector<double> tols = {
        1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 
        1e-6, 1e-7, 1e-8, 1e-9, 1e-10
    };

    experiments::ExperimentResult exp_res;

    for (double tol : tols) {
        const auto roots_find_res = root_finding::FindRoots(
            f, f_derivative, f_second_derivative,
            a, b, tol, method);
            exp_res.tols_and_iters.emplace_back(
                tol, roots_find_res.TotalIterationsCount());
    }

    return exp_res;
}

