#include "function.hpp"
#include "nonlinear_solver.hpp"

#include <cmath>
#include <limits>

double Func(double x) {
    return 5 * (x - 1) * (x - 1) * (x - 1) - std::log(x);
}

double FuncDerivative(double x) {
    return 15 * (x - 1) * (x - 1) - 1.0 / x;
}

double FuncSecondDerivative(double x) {
    return 30 * (x - 1)  + 1.0 / (x * x);
}

double Func2D(const Eigen::Vector2d& point) {
    return std::pow(point.squaredNorm(), 2.0 / 3.0) - point.x() + point.y();
}

Eigen::Vector2d GradF(const Eigen::Vector2d& point) {
    if (point.isZero(0.0)) {
        return {-1.0, 1.0};
    }

    const double scale = (4.0 / 3.0) * std::pow(point.squaredNorm(), -1.0 / 3.0);
    return {scale * point.x() - 1.0, scale * point.y() + 1.0};
}

Eigen::Matrix2d HessianF(const Eigen::Vector2d& point) {
    if (point.isZero(0.0)) {
        return Eigen::Matrix2d::Constant(std::numeric_limits<double>::quiet_NaN());
    }

    static const function2d f_xx = [](double x, double y) {
        return (4.0 / 9.0) * (x * x + 3.0 * y * y) * std::pow(x * x + y * y, -4.0 / 3.0);
    };
    static const function2d f_xy = [](double x, double y) {
        return (-8.0 / 9.0) * x * y * std::pow(x * x + y * y, -4.0 / 3.0);
    };
    static const function2d f_yy = [](double x, double y) {
        return (4.0 / 9.0) * (3.0 * x * x + y * y) * std::pow(x * x + y * y, -4.0 / 3.0);
    };

    return ExactJacobi(f_xx, f_xy, f_xy, f_yy, point);
}
