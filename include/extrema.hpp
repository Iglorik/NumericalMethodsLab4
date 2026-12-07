#pragma once

#include "types.hpp"


namespace extrema {
    struct ExtremaResults {
        double min_value;
        double max_value;
    };

    ExtremaResults FindExtrema(const function& f, double a, double b);

    ExtremaResults FindExtremaABS(const function& f, double a, double b);

}

