#pragma once

#include "types.hpp"
#include "nonlinear_solver.hpp"

namespace experiments {
    struct ExperimentResult {
        std::vector<std::pair<double, int>> tols_and_iters;
    };

    //void CompareIterationCounts(...);

    ExperimentResult AnalyzeConvergence(
        const function &f, const function &f_derivative,
        const function &f_second_derivative, 
        double a, double b, 
        root_finding::RootFindingMethod method
    );

    //void CompareAbsoluteErrors(...);

    //void CompareExecutionTimes(...);

    //ExperimentResult CompareRootFindingMethods(...);
}