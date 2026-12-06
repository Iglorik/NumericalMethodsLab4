#include "io.hpp"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <algorithm>
#include <stdexcept>

#pragma GCC push_options
#pragma GCC optimize ("O0") 


void PrintArr(const std::vector<double>& arr) {
    int len = static_cast<int>(arr.size());
    for (int i = 0; i < len; ++i) {
        std::cout << std::setprecision(6) << arr[i] << " ";
    }
    std::cout << "\n";
}

#pragma GCC pop_options