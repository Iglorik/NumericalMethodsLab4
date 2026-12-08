#pragma once

#include "types.hpp"

#include <optional>



namespace root_finding {
    enum class RootFindingMethod {
        Bisection,
        Chord,
        FixedPointIteration,
        Newton,
        Secant
    };

    struct RootFindingResult {
        double root;
        int iterations_count;
        int preparation_iterations_count = 0;

        int TotalIterationsCount() const {
            return iterations_count + preparation_iterations_count;
        }
    };

    struct RootsFindingResult {
        std::vector<RootFindingResult> roots;

        int TotalIterationsCount() const {
            int count = 0;

            for (const auto& result : roots) {
                count += result.TotalIterationsCount();
            }

            return count;
        }
    };


    // Per-interval limit. Defaults to 1000 for fixed-point iteration and 100 otherwise.
    root_finding::RootsFindingResult FindRoots(
        const function& f, const function& f_derivative, 
        const function& f_second_derivative,
        double a, double b, double tol,
        RootFindingMethod method = RootFindingMethod::Newton,
        std::optional<int> max_iterations = std::nullopt);
}



