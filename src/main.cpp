#include "experiments.hpp"
#include "function.hpp"
#include "io.hpp"
#include "nonlinear_solver.hpp"

#include <cstdlib>
#include <exception>
#include <filesystem>
#include <iostream>

int main() {
    try {
        const double a = 1e-7, b = 2;
        const double tol = 1e-6;

        using root_finding::RootFindingMethod;
        const struct {
            RootFindingMethod method;
            const char* label;
            const char* filename;
        } methods[] = {
            {RootFindingMethod::Bisection, "Bisection", "bisection.txt"},
            {RootFindingMethod::FixedPointIteration, "FPI", "fixed_point_iteration.txt"},
            {RootFindingMethod::Newton, "Newton", "newton.txt"},
            {RootFindingMethod::Secant, "Secant", "secant.txt"},
            {RootFindingMethod::Chord, "Chord", "chord.txt"},
        };

        const std::filesystem::path data_dir = LAB4_DATA_DIR;
        std::filesystem::create_directories(data_dir);

        for (const auto& [method, label, filename] : methods) {
            const auto roots = root_finding::FindRoots(
                Func, FuncDerivative, FuncSecondDerivative, a, b, tol, method);
            PrintRoots(roots, label);

            const auto results = experiments::AnalyzeConvergence(
                Func, FuncDerivative, FuncSecondDerivative, a, b, method);
            WriteExperimentResults(data_dir / filename, results);
        }

        std::cout << "Experiment results saved to " << data_dir.string() << '\n';
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
