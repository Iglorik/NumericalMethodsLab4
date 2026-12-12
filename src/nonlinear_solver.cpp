#include "nonlinear_solver.hpp"

#include "extrema.hpp"

#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <cmath>


//Helpers
std::vector<std::pair<double, double>> FindMonotonicIntervals(
    const function& f_derivative,
    double a, double b) {

    const int kSamples = 1e3;
    const double h = (b - a) / static_cast<double>(kSamples - 1);
    std::vector<std::pair<double, double>> intervals;

    double interval_start = a;
    double x_prev = a;
    double df_prev = f_derivative(a);
    for (int i = 1; i < kSamples; ++i) {
        double x_cur = a + i * h;
        double df_cur = f_derivative(x_cur);

        if (df_prev == 0.0) {
            interval_start = x_cur;
        } else if (df_cur == 0.0 || df_prev * df_cur < 0.0) {
            if (interval_start < x_prev) {
                intervals.emplace_back(interval_start, x_prev);
            }
            interval_start = x_cur;
        }
        x_prev = x_cur;
        df_prev = df_cur;
    }

    if (interval_start < b) {
        intervals.emplace_back(interval_start, b);
    }
    return intervals;
}

std::vector<std::pair<double, double>> FindRootsIntervals(
    const function& f,
    double a, double b) {

    const int kSamples = 1e3;
    const double h = (b - a) / static_cast<double>(kSamples - 1);
    std::vector<std::pair<double, double>> intervals;

    double x_prev = a;
    double f_prev = f(a);
    
    if (f_prev == 0.0) {
        intervals.emplace_back(x_prev, x_prev);
    }

    for (int i = 1; i < kSamples; ++i) {
        double x_cur = a + i * h;
        double f_cur = f(x_cur);

        if (f_cur == 0.0) {
            intervals.emplace_back(x_cur, x_cur);
        } else if((f_prev < 0.0 && f_cur > 0.0) || 
            (f_prev > 0.0 && f_cur < 0.0)) {
            intervals.emplace_back(x_prev, x_cur);
        }

        x_prev = x_cur;
        f_prev = f_cur;
    }

    return intervals;
}

static bool ContainsSolution(
    const std::vector<Eigen::Vector2d>& solutions,
    const Eigen::Vector2d solution, double tol) {

    for (const auto& sol : solutions) {
        const Eigen::Vector2d delta = solution - sol;
        if (delta.norm() <= tol) {
            return true;
        }
    }

    return false;
}

//Methods
//This realizations of methods has limitations: just func with simple roots!

static root_finding::RootFindingResult Bisection(const function& f, double a, double b, double tol, int max_iterations) {
    double f_left = f(a);
    const double f_right = f(b);

    root_finding::RootFindingResult res = {};

    if (f_left == 0.0) {
        res.iterations_count = 0;
        res.root = a;
        return res;
    }

    if (f_right == 0.0) {
        res.iterations_count = 0;
        res.root = b;
        return res;
    }

    if (!std::isfinite(f_left) || !std::isfinite(f_right) ||
        (f_left < 0.0) == (f_right < 0.0)) {
        throw std::runtime_error("Bisection requires finite endpoint values of opposite signs");
    }

    for (int i = 0; i < max_iterations; ++i) {
        const double half_width = (b - a) / 2.0;
        const double x_mid = a + half_width;
        const double f_mid = f(x_mid);

        if (!std::isfinite(f_mid)) {
            throw std::runtime_error("Bisection encountered a non-finite function value");
        }
        if (f_mid == 0.0 || half_width <= tol) {
            res.iterations_count = i + 1;
            res.root = x_mid;
            return res;
        }

        if (x_mid == a || x_mid == b) {
            throw std::runtime_error("Bisection could not reach the requested tolerance");
        }

        if ((f_left < 0.0) != (f_mid < 0.0)) {
            b = x_mid;
        } else {
            a = x_mid;
            f_left = f_mid;
        }
    }

    throw std::runtime_error("Bisection iteration limit reached");
}

static root_finding::RootFindingResult Newton(
    const function& f, const function& f_derivative,
    double x_prev, double m, double tol, int max_iterations) {

    double f_prev = f(x_prev);
    if (!std::isfinite(f_prev)) {
        throw std::runtime_error("Newton encountered a non-finite function value");
    }

    root_finding::RootFindingResult res = {};

    if (f_prev == 0.0) {
        res.iterations_count = 0;
        res.root = x_prev;
        return res;
    }

    for (int i = 0; i < max_iterations; ++i) {
        const double derivative = f_derivative(x_prev);
        if (!std::isfinite(derivative) || derivative == 0.0) {
            throw std::runtime_error("Newton requires a finite, nonzero derivative");
        }

        const double x_cur = x_prev - f_prev / derivative;
        if (!std::isfinite(x_cur)) {
            throw std::runtime_error("Newton encountered a non-finite approximation");
        }

        const double f_cur = f(x_cur);
        if (!std::isfinite(f_cur)) {
            throw std::runtime_error("Newton encountered a non-finite function value");
        }
        if (f_cur == 0.0 || std::abs(f_cur) <= tol * m) {
            res.iterations_count = i + 1;
            res.root = x_cur;
            return res;
        }
        if (x_cur == x_prev) {
            throw std::runtime_error("Newton could not reach the requested tolerance");
        }

        x_prev = x_cur;
        f_prev = f_cur;
    }

    throw std::runtime_error("Newton iteration limit reached");
}


static root_finding::RootFindingResult FixedPointIteration(
    const function& f, double x_prev,
    double tau, double q, double tol, int max_iterations) {

    root_finding::RootFindingResult res = {};

    for (int i = 0; i < max_iterations; ++i) {
        const double x_cur = x_prev - tau * f(x_prev);
        if (!std::isfinite(x_cur)) {
            throw std::runtime_error("Fixed-point iteration encountered a non-finite approximation");
        }
        if (q * std::abs(x_cur - x_prev) <= (1.0 - q) * tol) {
            res.iterations_count = i + 1;
            res.root = x_cur;
            return res;
        }
        x_prev = x_cur;
    }

    throw std::runtime_error("Fixed-point iteration limit reached");
}


static root_finding::RootFindingResult Secant(
    const function& f, double x_preprev,
    double x_prev, double tol, int max_iterations) {

    double f_preprev = f(x_preprev);
    double f_prev = f(x_prev);

    root_finding::RootFindingResult res = {};

    if (f_preprev == 0.0) {
        res.iterations_count = 0;
        res.root = x_preprev;
        return res;
    }
    if (f_prev == 0.0) {
        res.iterations_count = 0;
        res.root = x_prev;
        return res;
    }
    if (!std::isfinite(f_preprev) || !std::isfinite(f_prev)) {
        throw std::runtime_error("Secant encountered a non-finite function value");
    }

    for (int i = 0; i < max_iterations; ++i) {
        const double denominator = f_prev - f_preprev;
        if (!std::isfinite(denominator) || denominator == 0.0) {
            throw std::runtime_error("Secant requires a finite, nonzero denominator");
        }

        const double numerator = (x_prev - x_preprev) * f_prev;
        const double x_cur = x_prev - numerator / denominator;
        if (!std::isfinite(x_cur)) {
            throw std::runtime_error("Secant encountered a non-finite approximation");
        }

        const double f_cur = f(x_cur);
        if (!std::isfinite(f_cur)) {
            throw std::runtime_error("Secant encountered a non-finite function value");
        }
        if (f_cur == 0.0 || std::abs(x_cur - x_prev) < tol) {
            res.iterations_count = i + 1;
            res.root = x_cur;
            return res;
        }

        if (x_cur == x_prev) {
            throw std::runtime_error("Secant could not reach the requested tolerance");
        }

        x_preprev = x_prev;
        f_preprev = f_prev;
        x_prev = x_cur;
        f_prev = f_cur;
    }

    throw std::runtime_error("Secant iteration limit reached");
}

static root_finding::RootFindingResult Chord(
    const function& f, double x_fixed,
    double x_prev, double tol, int max_iterations) {

    const double f_fixed = f(x_fixed);
    double f_prev = f(x_prev);

    root_finding::RootFindingResult res = {};

    if (f_fixed == 0.0) {
        res.iterations_count = 0;
        res.root = x_fixed;
        return res;
    }
    if (f_prev == 0.0) {
        res.iterations_count = 0;
        res.root = x_prev;
        return res;
    }
    if (!std::isfinite(f_fixed) || !std::isfinite(f_prev)) {
        throw std::runtime_error("Chord encountered a non-finite function value");
    }

    for (int i = 0; i < max_iterations; ++i) {
        const double denominator = f_prev - f_fixed;
        if (!std::isfinite(denominator) || denominator == 0.0) {
            throw std::runtime_error("Chord requires a finite, nonzero denominator");
        }

        const double numerator = (x_prev - x_fixed) * f_prev;
        const double x_cur = x_prev - numerator / denominator;
        if (!std::isfinite(x_cur)) {
            throw std::runtime_error("Chord encountered a non-finite approximation");
        }

        const double f_cur = f(x_cur);
        if (!std::isfinite(f_cur)) {
            throw std::runtime_error("Chord encountered a non-finite function value");
        }
        if (f_cur == 0.0 || std::abs(x_cur - x_prev) < tol) {
            res.iterations_count = i + 1;
            res.root = x_cur;
            return res;
        }
        if (x_cur == x_prev) {
            throw std::runtime_error("Chord could not reach the requested tolerance");
        }

        x_prev = x_cur;
        f_prev = f_cur;
    }

    throw std::runtime_error("Chord iteration limit reached");
}

static root_finding::RootsFindingResult FindRootsBisection(
    const function& f,
    double a, double b, double tol, int max_iterations) {

    if (max_iterations <= 0) {
        throw std::invalid_argument("Bisection iteration limit must be positive");
    }

    auto intervals_roots = FindRootsIntervals(f, a, b);
    root_finding::RootsFindingResult total_res;
    
    for (const auto& [x_left, x_right] : intervals_roots) {
        root_finding::RootFindingResult res = {};

        if (x_left == x_right) {
            res.root = x_left;
        } else {
            res = Bisection(f, x_left, x_right, tol, max_iterations);
        }
        total_res.roots.push_back(res);
    }

    return total_res;
}

static root_finding::RootsFindingResult FindRootsNewton(
    const function& f, const function& f_derivative,
    double a, double b, double tol, int max_iterations) {

    if (max_iterations <= 0) {
        throw std::invalid_argument("Newton iteration limit must be positive");
    }

    auto intervals_roots = FindRootsIntervals(f, a, b);
    root_finding::RootsFindingResult total_res;

    for (const auto& [x_left, x_right] : intervals_roots) {
        root_finding::RootFindingResult res = {};
        if (x_left == x_right) {
            res.root = x_left;
        } else {
            extrema::ExtremaResults ex = extrema::FindExtremaABS(f_derivative, x_left, x_right);
            double m = ex.min_value;
            double initial_guess = (x_left + x_right) / 2.0;
            res = Newton(f, f_derivative, initial_guess, m, tol, max_iterations);
        }
        total_res.roots.push_back(res);
    }

    return total_res;
}


static root_finding::RootsFindingResult FindRootsFPI(
    const function& f, const function& f_derivative,
    double a, double b, double tol, int max_iterations) {

    if (max_iterations <= 0) {
        throw std::invalid_argument("Fixed-point iteration limit must be positive");
    }

    auto intervals_monotonic = FindMonotonicIntervals(f_derivative, a, b);
    root_finding::RootsFindingResult total_res;

    for (auto& [left, right] : intervals_monotonic) {
        root_finding::RootFindingResult res = {};

        if (f(left) == 0.0) {
            res.root = left;
            total_res.roots.push_back(res);
        } else if (f(right) == 0.0) {
            res.root = right;
            total_res.roots.push_back(res);
        } else if ((f(left) > 0.0 && f(right) < 0.0) ||
            (f(left) < 0.0 && f(right) > 0.0)) {
            
            //int bracket_iterations = 0;
            constexpr int kBracketSteps = 4;
            double f_left = f(left);

            for (int i = 0; i < kBracketSteps; ++i) {
                //++bracket_iterations;

                double x_mid = left + (right - left) / 2.0;
                double f_mid = f(x_mid);

                if (f_mid == 0.0) {
                    right = x_mid;
                    break;
                } else if ((f_left < 0.0 && f_mid > 0.0) ||
                    (f_left > 0.0 && f_mid < 0.0)) {
                    right = x_mid;
                } else {
                    left = x_mid;
                    f_left = f_mid;
                }
            }

            if (f(right) == 0.0) {
                res.root = right;
                total_res.roots.push_back(res);
                continue;
            }

            auto ext = extrema::FindExtrema(f_derivative, left, right);

            double m = ext.min_value;
            double M = ext.max_value;

            if (m <= 0.0 && M >= 0.0) {
                throw std::runtime_error("Invalid derivative bounds");
            }

            double tau = 1.0 / (m > 0.0 ? M : m);

            double q = 1.0 -
                std::min(std::abs(m), std::abs(M)) /
                std::max(std::abs(m), std::abs(M));

            std::cout << "q = " << q << "\n";

            double initial_guess = (left + right) / 2.0;

            res = FixedPointIteration(f, initial_guess, tau, q, tol, max_iterations);

            total_res.roots.push_back(res);
        }
    }

    return total_res;
}

static root_finding::RootsFindingResult FindRootsSecant(
    const function& f, double a,
    double b, double tol, int max_iterations) {

    if (max_iterations <= 0) {
        throw std::invalid_argument("Secant iteration limit must be positive");
    }

    auto intervals_roots = FindRootsIntervals(f, a, b);
    root_finding::RootsFindingResult total_res;

    for (const auto& [x_left, x_right] : intervals_roots) {
        root_finding::RootFindingResult res = {};
        if (x_left == x_right) {
            res.root = x_left;
        } else {
            double x_0 = (x_left + x_right) / 2.0;
            double x_1 = (x_left + x_0) / 2.0;
            res = Secant(f, x_0, x_1, tol, max_iterations);
        }
        total_res.roots.push_back(res);
    }

    return total_res;
}

static root_finding::RootsFindingResult FindRootsChord(
    const function& f, const function& f_second_derivative,
    double a, double b, double tol, int max_iterations) {

    if (max_iterations <= 0) {
        throw std::invalid_argument("Chord iteration limit must be positive");
    }

    auto intervals_roots = FindRootsIntervals(f, a, b);
    root_finding::RootsFindingResult total_res;

    for (const auto& [x_left, x_right] : intervals_roots) {
        root_finding::RootFindingResult res = {};
        if (x_left == x_right) {
            res.root = x_left;
        } else {
            double f_second_der_left = f_second_derivative(x_left);
            double x_fixed = 0.0;

            if ((f(x_left) < 0.0 && f_second_der_left < 0.0) || 
                (f(x_left) > 0.0 && f_second_der_left > 0.0)) {
                x_fixed = x_left;
                res = Chord(f, x_fixed, x_right, tol, max_iterations);
            } else if (f(x_right) * f_second_derivative(x_right) > 0.0) {
                res = Chord(f, x_right, x_left, tol, max_iterations);
            } else {
                throw std::runtime_error("Cannot choose fixed endpoint");
            }
        }
        total_res.roots.push_back(res);
    }

    return total_res;
}


root_finding::RootsFindingResult root_finding::FindRoots(
    const function& f, const function& f_derivative,
    const function& f_second_derivative,
    double a, double b, double tol,
    RootFindingMethod method, std::optional<int> max_iterations) {

    root_finding::RootsFindingResult total_res;
    if (method == RootFindingMethod::Bisection) {
        total_res = FindRootsBisection(f, a, b, tol, max_iterations.value_or(100));
    } else if (method == RootFindingMethod::FixedPointIteration) {
        total_res = FindRootsFPI(f, f_derivative, a, b, tol, max_iterations.value_or(1000));
    } else if (method == RootFindingMethod::Newton) {
        total_res = FindRootsNewton(f, f_derivative, a, b, tol, max_iterations.value_or(100));
    } else if (method == RootFindingMethod::Secant) {
        total_res = FindRootsSecant(f, a, b, tol, max_iterations.value_or(100));
    } else if (method == RootFindingMethod::Chord) {
        total_res = FindRootsChord(f, f_second_derivative, a, b, tol, max_iterations.value_or(100));
    }

    return total_res;
}


Eigen::Matrix2d ExactJacobi(
    const function2d& f1_x, const function2d& f1_y,
    const function2d& f2_x, const function2d& f2_y,
    const Eigen::Vector2d& point) {

    const Eigen::Matrix2d jacobi_matrix{
        {f1_x(point.x(), point.y()), f1_y(point.x(), point.y())},
        {f2_x(point.x(), point.y()), f2_y(point.x(), point.y())}
    };
    
    return jacobi_matrix;
}

Eigen::Matrix2d NumericalJacobi(
    const VectorFunction& F,
    const Eigen::Vector2d& x,
    double h) {

    Eigen::Matrix2d J;

    for (int j = 0; j < 2; ++j) {
        const Eigen::Vector2d e =
            Eigen::Vector2d::Unit(j);

        J.col(j) =
            (F(x + h * e) - F(x - h * e)) / (2 * h);
    }

    return J;
}


namespace {
    struct NewtonSystemResult {
        Eigen::Vector2d point;
        int iterations_count;
    };
}

static std::optional<NewtonSystemResult> NewtonSystem(
    const VectorFunction& F,
    const JacobiFunction& J,
    Eigen::Vector2d x,
    double tol_x, double tol_f, int max_iterations) {

    if (!x.allFinite()) {
        return std::nullopt;
    }

    Eigen::Vector2d residual = F(x);
    if (!residual.allFinite()) {
        return std::nullopt;
    }
    if (residual.isZero(0.0)) {
        return NewtonSystemResult{x, 0};
    }

    for (int iteration = 0; iteration < max_iterations; ++iteration) {
        const Eigen::Matrix2d jacobi_matrix = J(x);
        if (!jacobi_matrix.allFinite()) {
            return std::nullopt;
        }

        const Eigen::FullPivLU<Eigen::Matrix2d> lu(jacobi_matrix);
        if (!lu.isInvertible()) {
            return std::nullopt;
        }

        const Eigen::Vector2d delta = lu.solve(-residual);
        x += delta;
        if (!x.allFinite()) {
            return std::nullopt;
        }

        residual = F(x);
        if (!residual.allFinite()) {
            return std::nullopt;
        }
        if (residual.isZero(0.0) || (delta.norm() <= tol_x && residual.norm() <= tol_f)) {
            return NewtonSystemResult{x, iteration + 1};
        }
    }

    return std::nullopt;
}

//hesian step is h
std::optional<Eigen::Vector2d> extrema::FindMinimumNewton(
    const VectorFunction& gradient, const Eigen::Vector2d& initial_guess,
    double hessian_step, double tol_x, double tol_gradient, int max_iterations,
    int* iterations_count) {

    if (!std::isfinite(hessian_step) || hessian_step <= 0.0) {
        throw std::invalid_argument("Hessian step must be finite and positive");
    }

    const JacobiFunction hessian = [&](const Eigen::Vector2d& point) {
        return NumericalJacobi(gradient, point, hessian_step);
    };
    return FindMinimumNewton(
        gradient, hessian, initial_guess, tol_x, tol_gradient, max_iterations, iterations_count);
}

std::optional<Eigen::Vector2d> extrema::FindMinimumNewton(
    const VectorFunction& gradient, const JacobiFunction& hessian,
    const Eigen::Vector2d& initial_guess, double tol_x, double tol_gradient,
    int max_iterations, int* iterations_count) {

    if (max_iterations <= 0) {
        throw std::invalid_argument("Newton iteration limit must be positive");
    }

    const auto result = NewtonSystem(
        gradient, hessian, initial_guess, tol_x, tol_gradient, max_iterations);
    if (!result) {
        return std::nullopt;
    }

    const Eigen::Matrix2d matrix = hessian(result->point);
    if (!matrix.allFinite()) {
        return std::nullopt;
    }

    if (matrix(0, 0) > 0.0 && matrix.determinant() > 0.0) {
        if (iterations_count) {
            *iterations_count = result->iterations_count;
        }
        return result->point;
    }

    return std::nullopt;
}

std::vector<Eigen::Vector2d> root_finding::FindSolveNonlinearSystem(
    const VectorFunction& F,
    const JacobiFunction& J,
    double a_x, double b_x,
    double a_y, double b_y,
    double tol_x, double tol_f, int max_iterations) {

    if (max_iterations <= 0) {
        throw std::invalid_argument("Newton system iteration limit must be positive");
    }

    constexpr int kSamplesX = 100;
    constexpr int kSamplesY = 100;

    const double h_x = (b_x - a_x) / (kSamplesX - 1);
    const double h_y = (b_y - a_y) / (kSamplesY - 1);

    const double tol_duplicate = 10 * tol_x;

    std::vector<Eigen::Vector2d> solutions;
    for (int i = 0; i < kSamplesX; ++i) {
        for (int j = 0; j < kSamplesY; ++j) {
            const Eigen::Vector2d initial_guess = {a_x + i * h_x, a_y + j * h_y};
            const auto result = NewtonSystem(
                F, J, initial_guess, tol_x, tol_f, max_iterations);

            if (!result) {
                std::cout << "Newton did not converge from (" << initial_guess.x()
                          << ", " << initial_guess.y() << ")\n";
                continue;
            }

            const Eigen::Vector2d& solution = result->point;
            if (solution.x() < a_x || solution.x() > b_x ||
                solution.y() < a_y || solution.y() > b_y) {
                continue;
            }

            if (!ContainsSolution(solutions, solution, tol_duplicate)) {
                solutions.push_back(solution);
            }
        }
    }

    return solutions;
}
