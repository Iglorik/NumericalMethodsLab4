#pragma once

#include "types.hpp"

#include <optional>

enum class RootFindingMethod {
    Bisection,
    Chord,
    FixedPointIteration,
    Newton,
    Secant
};

namespace root_finding {
    // Per-interval limit. Defaults to 1000 for fixed-point iteration and 100 otherwise.
    std::vector<double> FindRoots(
        const function& f, const function& f_derivative, 
        const function& f_second_derivative,
        double a, double b, double toll,
        RootFindingMethod method = RootFindingMethod::Newton,
        std::optional<int> max_iterations = std::nullopt);
}



