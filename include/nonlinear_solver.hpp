#pragma once

#include "types.hpp"

#include <optional>
#include <set>
#include <Eigen/Dense>

Eigen::Matrix2d ExactJacobi(
    const function2d& f1_x, const function2d& f1_y,
    const function2d& f2_x, const function2d& f2_y,
    const Eigen::Vector2d& point);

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

        int TotalIterationsCount() const {
            return iterations_count;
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

    std::vector<Eigen::Vector2d> FindSolveNonlinearSystem(
        const VectorFunction& F,
        const JacobiFunction& J,
        double a_x, double b_x,
        double a_y, double b_y,
        double tol_x, double tol_f, int max_iterations);
}



