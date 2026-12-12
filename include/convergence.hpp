#pragma once

namespace convergence {
    double ComputeAitkenOrder(double S_N, double S_2N, double S_4N);

    double RungeRefine(double S_N, double S_2N, double p_order);
}