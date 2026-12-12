#pragma once

#include "types.hpp"
#include "nonlinear_solver.hpp"

namespace experiments {
    struct ExperimentResult {
        std::vector<std::pair<double, int>> tols_and_iters;
    };

    struct JacobianExperimentResult {
        ExperimentResult analytical;
        ExperimentResult numerical;
    };

    ExperimentResult AnalyzeConvergence(
        const function &f, const function &f_derivative,
        const function &f_second_derivative, 
        double a, double b, 
        root_finding::RootFindingMethod method
    );

    // An iteration count of -1 indicates that the run did not find a minimum.
    JacobianExperimentResult AnalyzeJacobianConvergence(
        const VectorFunction& gradient, const JacobiFunction& analytical_jacobian,
        const Eigen::Vector2d& initial_guess, double hessian_step, int max_iterations);

}
