#include "convergence.hpp"

#include <cmath>

double convergence::ComputeAitkenOrder(double S_N, double S_2N, double S_4N) {
    double numerator = S_4N - S_2N;
    double denum = S_2N - S_N;
    double p = -std::log2(std::abs(numerator / denum));

    return p;
}

double convergence::RungeRefine(double S_N, double S_2N, double p_order) {
    double integrate_value = S_2N + (S_2N - S_N) / (std::pow(2, p_order) - 1);
    return integrate_value; 
}