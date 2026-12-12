#include "experiments.hpp"

#include "extrema.hpp"

namespace {
    constexpr double kTolerances[] = {
        1e-1, 1e-2, 1e-3, 1e-4, 1e-5,
        1e-6, 1e-7, 1e-8, 1e-9, 1e-10
    };
}
experiments::ExperimentResult experiments::AnalyzeConvergence(
    const function &f, const function &f_derivative,
    const function &f_second_derivative, 
    double a, double b, 
    root_finding::RootFindingMethod method) {

    experiments::ExperimentResult exp_res;

    for (double tol : kTolerances) {
        const auto roots_find_res = root_finding::FindRoots(
            f, f_derivative, f_second_derivative,
            a, b, tol, method);
            exp_res.tols_and_iters.emplace_back(
                tol, roots_find_res.TotalIterationsCount());
    }

    return exp_res;
}

experiments::JacobianExperimentResult experiments::AnalyzeJacobianConvergence(
    const VectorFunction& gradient, const JacobiFunction& analytical_jacobian,
    const Eigen::Vector2d& initial_guess, double hessian_step, int max_iterations) {
    JacobianExperimentResult results;
    for (double tol : kTolerances) {
        int analytical_iterations = -1;
        int numerical_iterations = -1;
        extrema::FindMinimumNewton(
            gradient, analytical_jacobian, initial_guess, tol, tol, max_iterations,
            &analytical_iterations);
        extrema::FindMinimumNewton(
            gradient, initial_guess, hessian_step, tol, tol, max_iterations,
            &numerical_iterations);
        results.analytical.tols_and_iters.emplace_back(tol, analytical_iterations);
        results.numerical.tols_and_iters.emplace_back(tol, numerical_iterations);
    }
    return results;
}
