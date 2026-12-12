#pragma once

#include "types.hpp"

namespace constants {
    inline constexpr double kPi = 3.14159265358979323846;
    inline constexpr double kExactIntegral = -0.651694;
}

double Func(double x);

double FuncDerivative(double x);

double FuncSecondDerivative(double x);

double Func2D(const Eigen::Vector2d& point);

Eigen::Vector2d GradF(const Eigen::Vector2d& point);

Eigen::Matrix2d HessianF(const Eigen::Vector2d& point);
