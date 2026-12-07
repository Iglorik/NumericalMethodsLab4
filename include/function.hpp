#pragma once

namespace constants {
    inline constexpr double kPi = 3.14159265358979323846;
    inline constexpr double kExactIntegral = -0.651694;
}

double Func(double x);

double FuncDerivative(double x);

double FuncSecondDerivative(double x);