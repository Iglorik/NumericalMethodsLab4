#include "nonlinear_solver.hpp"

#include "extrema.hpp"

#include <iostream>
#include <stdexcept>
#include <cmath>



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


//Methods
//This realization method has limitations: just func with simple roots!
double Bisection(const function& f, double a, double b, double toll, int max_iterations) {
    double f_left = f(a);
    const double f_right = f(b);

    if (f_left == 0.0) {
        return a;
    }
    if (f_right == 0.0) {
        return b;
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
        if (f_mid == 0.0 || half_width <= toll) {
            return x_mid;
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

double Newton(
    const function& f, const function& f_derivative,
    double x_prev, double m, double toll, int max_iterations) {

    double f_prev = f(x_prev);
    if (!std::isfinite(f_prev)) {
        throw std::runtime_error("Newton encountered a non-finite function value");
    }
    if (f_prev == 0.0) {
        return x_prev;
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
        if (f_cur == 0.0 || std::abs(f_cur) <= toll * m) {
            return x_cur;
        }
        if (x_cur == x_prev) {
            throw std::runtime_error("Newton could not reach the requested tolerance");
        }

        x_prev = x_cur;
        f_prev = f_cur;
    }

    throw std::runtime_error("Newton iteration limit reached");
}


double FixedPointIteration(
    const function& f, double x_prev,
    double tau, double q, double toll, int max_iterations) {

    for (int i = 0; i < max_iterations; ++i) {
        const double x_cur = x_prev - tau * f(x_prev);
        if (!std::isfinite(x_cur)) {
            throw std::runtime_error("Fixed-point iteration encountered a non-finite approximation");
        }
        if (q * std::abs(x_cur - x_prev) <= (1.0 - q) * toll) {
            return x_cur;
        }
        x_prev = x_cur;
    }

    throw std::runtime_error("Fixed-point iteration limit reached");
}

double Secant(
    const function& f, double x_preprev,
    double x_prev, double toll, int max_iterations) {

    double f_preprev = f(x_preprev);
    double f_prev = f(x_prev);
    if (f_preprev == 0.0) {
        return x_preprev;
    }
    if (f_prev == 0.0) {
        return x_prev;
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
        if (f_cur == 0.0 || std::abs(x_cur - x_prev) < toll) {
            return x_cur;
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

double Chord(
    const function& f, double x_fixed,
    double x_prev, double toll, int max_iterations) {

    const double f_fixed = f(x_fixed);
    double f_prev = f(x_prev);

    if (f_fixed == 0.0) {
        return x_fixed;
    }
    if (f_prev == 0.0) {
        return x_prev;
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
        if (f_cur == 0.0 || std::abs(x_cur - x_prev) < toll) {
            return x_cur;
        }
        if (x_cur == x_prev) {
            throw std::runtime_error("Chord could not reach the requested tolerance");
        }

        x_prev = x_cur;
        f_prev = f_cur;
    }

    throw std::runtime_error("Chord iteration limit reached");
}

std::vector<double> FindRootsBisection(
    const function& f,
    double a, double b, double toll, int max_iterations) {

    if (max_iterations <= 0) {
        throw std::invalid_argument("Bisection iteration limit must be positive");
    }

    auto intervals_roots = FindRootsIntervals(f, a, b);
    std::vector<double> roots;
    
    for (const auto& [x_left, x_right] : intervals_roots) {
        double root = 0.0;

        if (x_left == x_right) {
            root = x_left;
        } else {
            root = Bisection(f, x_left, x_right, toll, max_iterations);
        }
        roots.push_back(root);
    }

    return roots;
}

std::vector<double> FindRootsNewton(
    const function& f, const function& f_derivative,
    double a, double b, double toll, int max_iterations) {

    if (max_iterations <= 0) {
        throw std::invalid_argument("Newton iteration limit must be positive");
    }

    auto intervals_roots = FindRootsIntervals(f, a, b);
    std::vector<double> roots;

    for (const auto& [x_left, x_right] : intervals_roots) {
        double root = 0.0;
        if (x_left == x_right) {
            root = x_left;
        } else {
            extrema::ExtremaResults ex = extrema::FindExtremaABS(f_derivative, x_left, x_right);
            double m = ex.min_value;
            double initial_guess = (x_left + x_right) / 2.0;
            root = Newton(f, f_derivative, initial_guess, m, toll, max_iterations);
        }
        roots.push_back(root);
    }

    return roots;
}


std::vector<double> FindRootsFPI(
    const function& f, const function& f_derivative,
    double a, double b, double toll, int max_iterations) {

    if (max_iterations <= 0) {
        throw std::invalid_argument("Fixed-point iteration limit must be positive");
    }

    auto intervals_monotonic = FindMonotonicIntervals(f_derivative, a, b);
    std::vector<double> roots;
 
    for (auto& [left, right] : intervals_monotonic) {

        if (f(left) == 0.0) {
            roots.push_back(left);
        } else if (f(right) == 0.0) {
            roots.push_back(right);
        } else if ((f(left) > 0.0 && f(right) < 0.0) ||
            (f(left) < 0.0 && f(right) > 0.0)) {

            constexpr int kBracketSteps = 8;
            double f_left = f(left);
            for (int i = 0; i < kBracketSteps; ++i) {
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
                roots.push_back(right);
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

            double initial_guess = (left + right) / 2.0;

            double root = FixedPointIteration(f, initial_guess, tau, q, toll, max_iterations);

            roots.push_back(root);
        }
    }

    return roots;
}

std::vector<double> FindRootsSecant(
    const function& f, double a,
    double b, double toll, int max_iterations) {

    if (max_iterations <= 0) {
        throw std::invalid_argument("Secant iteration limit must be positive");
    }

    auto intervals_roots = FindRootsIntervals(f, a, b);
    std::vector<double> roots;

    for (const auto& [x_left, x_right] : intervals_roots) {
        double root = 0.0;
        if (x_left == x_right) {
            root = x_left;
        } else {
            double x_0 = (x_left + x_right) / 2.0;
            double x_1 = (x_left + x_0) / 2.0;
            root = Secant(f, x_0, x_1, toll, max_iterations);
        }
        roots.push_back(root);
    }

    return roots;
}

std::vector<double> FindRootsChord(
    const function& f, const function& f_second_derivative,
    double a, double b, double toll, int max_iterations) {

    if (max_iterations <= 0) {
        throw std::invalid_argument("Chord iteration limit must be positive");
    }

    auto intervals_roots = FindRootsIntervals(f, a, b);
    std::vector<double> roots;

    for (const auto& [x_left, x_right] : intervals_roots) {
        double root = 0.0;
        if (x_left == x_right) {
            root = x_left;
        } else {
            double f_second_der_left = f_second_derivative(x_left);
            double x_fixed = 0.0;

            if ((f(x_left) < 0.0 && f_second_der_left < 0.0) || 
                (f(x_left) > 0.0 && f_second_der_left > 0.0)) {
                x_fixed = x_left;
                root = Chord(f, x_fixed, x_right, toll, max_iterations);
            } else if (f(x_right) * f_second_derivative(x_right) > 0.0) {
                root = Chord(f, x_right, x_left, toll, max_iterations);
            } else {
                throw std::runtime_error("Cannot choose fixed endpoint");
            }
        }
        roots.push_back(root);
    }

    return roots;
}


std::vector<double> root_finding::FindRoots(
    const function& f, const function& f_derivative,
    const function& f_second_derivative,
    double a, double b, double toll,
    RootFindingMethod method, std::optional<int> max_iterations) {

    std::vector<double> roots;
    if (method == RootFindingMethod::Bisection) {
        roots = FindRootsBisection(f, a, b, toll, max_iterations.value_or(100));
    } else if (method == RootFindingMethod::FixedPointIteration) {
        roots = FindRootsFPI(f, f_derivative, a, b, toll, max_iterations.value_or(1000));
    } else if (method == RootFindingMethod::Newton) {
        roots = FindRootsNewton(f, f_derivative, a, b, toll, max_iterations.value_or(100));
    } else if (method == RootFindingMethod::Secant) {
        roots = FindRootsSecant(f, a, b, toll, max_iterations.value_or(100));
    } else if (method == RootFindingMethod::Chord) {
        roots = FindRootsChord(f, f_second_derivative, a, b, toll, max_iterations.value_or(100));
    }

    return roots;
}
