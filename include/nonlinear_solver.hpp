#pragma once

#include "types.hpp"

enum class RootFindingMethod {
    Bisection,
    Chord,
    FixedPointIteration,
    Newton,
    Secant
};

namespace root_finding {
    std::vector<double> FindRoots(
        const function& f, const function& f_derivative, 
        const function& f_second_derivative,
        double a, double b, double toll,
        RootFindingMethod method = RootFindingMethod::Newton);
}



