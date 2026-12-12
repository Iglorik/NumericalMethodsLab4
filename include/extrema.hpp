#pragma once

#include "types.hpp"

#include <optional>

namespace extrema {
    struct ExtremaResults {
        double min_value;
        double max_value;
    };

    ExtremaResults FindExtrema(const function& f, double a, double b);

    ExtremaResults FindExtremaABS(const function& f, double a, double b);

    // On success, returns the minimum and optionally reports the number of Newton steps.
    std::optional<Eigen::Vector2d> FindMinimumNewton(
        const VectorFunction& gradient, const JacobiFunction& hessian,
        const Eigen::Vector2d& initial_guess, double tol_x, double tol_gradient,
        int max_iterations, int* iterations_count = nullptr);

    std::optional<Eigen::Vector2d> FindMinimumNewton(
        const VectorFunction& gradient, const Eigen::Vector2d& initial_guess,
        double hessian_step, double tol_x, double tol_gradient, int max_iterations,
        int* iterations_count = nullptr);

}

