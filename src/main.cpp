#include "function.hpp"
#include "io.hpp"
#include "nonlinear_solver.hpp"

#include <cstdlib>
#include <exception>
#include <iostream>

int main() {
    try {
        const double a = 1e-7, b = 2;
        const double tol = 1e-6;

        using root_finding::RootFindingMethod;
        const struct {
            RootFindingMethod method;
            const char* label;
        } methods[] = {
            {RootFindingMethod::Bisection, "Bisection"},
            {RootFindingMethod::FixedPointIteration, "FPI"},
            {RootFindingMethod::Newton, "Newton"},
            {RootFindingMethod::Secant, "Secant"},
            {RootFindingMethod::Chord, "Chord"},
        };

        for (const auto& [method, label] : methods) {
            const auto roots = root_finding::FindRoots(
                Func, FuncDerivative, FuncSecondDerivative, a, b, tol, method);
            PrintRoots(roots, label);
        }
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
