#include "extrema.hpp"

#include <algorithm>



extrema::ExtremaResults extrema::FindExtrema(
    const std::function<double(double)>& f, 
    double a, double b) {

    const int kSamples = 1e4;
    const double h = (b - a) / (kSamples - 1);

    ExtremaResults ex_res = {f(a), f(b)};

    for (int i = 0; i < kSamples; ++i) {
        double x = a + i * h;
        double y = f(x);

        ex_res.max_value = std::max(y, ex_res.max_value);
        ex_res.min_value = std::min(y, ex_res.min_value);
    }

    return ex_res;
}

extrema::ExtremaResults extrema::FindExtremaABS(
    const std::function<double(double)>& f, 
    double a, double b) {

    const int kSamples = 1e4;
    const double h = (b - a) / (kSamples - 1);

    ExtremaResults ex_res = {std::abs(f(a)), std::abs(f(b))};

    for (int i = 0; i < kSamples; ++i) {
        double x = a + i * h;
        double y = std::abs(f(x));

        ex_res.max_value = std::max(y, ex_res.max_value);
        ex_res.min_value = std::min(y, ex_res.min_value);
    }

    return ex_res;
}