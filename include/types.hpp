#pragma once

#include <vector>
#include <functional>
#include <Eigen/Dense>

using function = std::function<double(double)>;
using function2d = std::function<double(double, double)>;

using VectorFunction = std::function<Eigen::Vector2d(const Eigen::Vector2d&)>;
using JacobiFunction =
    std::function<Eigen::Matrix2d(const Eigen::Vector2d&)>;