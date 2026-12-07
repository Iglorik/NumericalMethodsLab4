#include "function.hpp"

#include <cmath>

double Func(double x) {
    return 5 * (x - 1) * (x - 1) * (x - 1) - std::log(x);
}

double FuncDerivative(double x) {
    return 15 * (x - 1) * (x - 1) - 1.0 / x;
}

double FuncSecondDerivative(double x) {
    return 30 * (x - 1)  + 1.0 / (x * x);
}