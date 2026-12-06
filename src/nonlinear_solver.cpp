#include "nonlinear_solver.hpp"

#include "extrema.hpp"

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

//Methods
//This realization method has limitations: just func with simple roots!
double Bisection(const function& f, double a, double b, double toll) {
    double root = 0.0;

    if (std::abs(b - a) <= 2 * toll) {
        root = (a + b) / 2.0;
    }
    else if (f(a) * f(b) < 0) {
    
        double x_mid = (a + b) / 2.0;

        if (f(a) * f(x_mid) <= 0) {
            root = Bisection(f, a, x_mid, toll);
        } else if (f(a) * f(x_mid) > 0) {
            root = Bisection(f, x_mid, b, toll);
        }
    }
    
    return root;
}

double FixedPointIteration(
    const function& f, double x_prev, 
    double tau, double q, double toll) {
    
    constexpr int kMaxIterations = 100'000;
    for (int i = 0; i < kMaxIterations; ++i) {
        const double x_cur = x_prev - tau * f(x_prev);
        if (q * std::abs(x_cur - x_prev) <= (1.0 - q) * toll) {
            return x_cur;
        }
        x_prev = x_cur;
    }

    throw std::runtime_error("Fixed-point iteration did not reach the requested tolerance");
}

std::vector<double> FindRootsBisection(
    const function& f,
    double a, double b, double toll) {

    constexpr int kSamples = 1000;
    const double h = (b - a) / (kSamples - 1);
    std::vector<double> roots;
    double x_prev = a;
    double f_prev = f(a);
    
    if (f_prev == 0.0) {
        roots.push_back(a);
    }

    for (int i = 1; i < kSamples; ++i) {
        double x_cur = a + i * h;
        double f_cur = f(x_cur);

        if (f_cur == 0.0) {
            roots.push_back(x_cur);
        } else if (f_prev * f_cur < 0.0) {
            double root = Bisection(f, x_prev, x_cur, toll);
            roots.push_back(root);
        }

        x_prev = x_cur;
        f_prev = f_cur;
    }

    return roots;
}

std::vector<double> FindRootsFPI(
    const function& f, const function& f_derivative,
    double a, double b, double toll) {
    
    auto intervals_monotonic = FindMonotonicIntervals(f_derivative, a, b);
    std::vector<double> roots;
 
    for (auto& [left, right] : intervals_monotonic) {

        if (f(left) == 0.0) {
            roots.push_back(left);
        } else if (f(right) == 0.0) {
            roots.push_back(right);
        } else if (f(left) * f(right) < 0.0) {

            constexpr int kBracketSteps = 8;
            double f_left = f(left);
            for (int i = 0; i < kBracketSteps; ++i) {
                double x_mid = left + (right - left) / 2.0;
                double f_mid = f(x_mid);

                if (f_mid == 0.0) {
                    right = x_mid;
                    break;
                } else if (f_left * f_mid < 0.0) {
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

            double tau = 2.0 / (M + m);
            double q = std::abs((M - m) / (M + m));

            double initial_guess = (left + right) / 2.0;
            double radius = (right - left) / 2.0;

            // Проверка достаточного условия сходимости
            if (std::abs(tau * f(initial_guess)) >
                (1.0 - q) * radius) {

                tau = 1.0 / (m > 0.0 ? M : m);

                q = 1.0 - std::min(std::abs(m), std::abs(M)) /
                          std::max(std::abs(m), std::abs(M));
            }

            double root = FixedPointIteration(f, initial_guess, tau, q, toll);

            roots.push_back(root);
        }
    }

    return roots;
}

std::vector<double> root_finding::FindRoots(
    const function& f, const function& f_derivative,
    double a, double b, double toll,
    RootFindingMethod method) {

    std::vector<double> roots;
    if (method == RootFindingMethod::Bisection) {
        roots = FindRootsBisection(f, a, b, toll);
    } else if (method == RootFindingMethod::FixedPointIteration) {
        roots = FindRootsFPI(f, f_derivative, a, b, toll);
    }

    return roots;
}
