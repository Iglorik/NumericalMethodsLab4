#pragma once


#include <functional>

namespace extrema {
    struct ExtremaResults {
        double min_value;
        double max_value;
    };

    ExtremaResults FindExtrema(const std::function<double(double)>& f, double a, double b);
}

