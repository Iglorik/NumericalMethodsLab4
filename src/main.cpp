#include "experiments.hpp"
#include "extrema.hpp"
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

        const Eigen::Vector2d lower_bound{0.0, -2.0};
        const Eigen::Vector2d upper_bound{2.0, 0.0};
        const Eigen::Vector2d initial_guess = 0.5 * (lower_bound + upper_bound);
        constexpr bool use_exact_hessian = true;
        constexpr double hessian_step = 1e-7;
        constexpr int max_iterations = 100;
        const auto jacobian_experiment = experiments::AnalyzeJacobianConvergence(
            GradF, HessianF, initial_guess, hessian_step, max_iterations);
        WriteExperimentResults(data_dir / "newton_analytical_jacobian.txt", jacobian_experiment.analytical);
        WriteExperimentResults(data_dir / "newton_numerical_jacobian.txt", jacobian_experiment.numerical);

        std::cout << "Experiment results saved to " << data_dir.string() << '\n';

        const auto minimum = use_exact_hessian
            ? extrema::FindMinimumNewton(GradF, HessianF, initial_guess, tol, tol, max_iterations)
            : extrema::FindMinimumNewton(GradF, initial_guess, hessian_step, tol, tol, max_iterations);
        if (minimum && (minimum->array() >= lower_bound.array()).all() &&
            (minimum->array() <= upper_bound.array()).all()) {
            std::cout << "Minimum of f(x, y) on [" << lower_bound.x() << ", "
                      << upper_bound.x() << "] x [" << lower_bound.y() << ", "
                      << upper_bound.y() << "] at (" << minimum->x() << ", "
                      << minimum->y() << "): " << Func2D(*minimum) << '\n';
        } else {
            std::cout << "Newton did not find a minimum in the specified region\n";
        }
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
