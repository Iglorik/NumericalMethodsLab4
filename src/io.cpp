#include "io.hpp"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <algorithm>
#include <stdexcept>

#pragma GCC push_options
#pragma GCC optimize ("O0") 


void PrintArr(const std::vector<double>& arr, const std::string& method) {
    int len = static_cast<int>(arr.size());

    std::cout << "Method " << method << ":\n";
    for (int i = 0; i < len; ++i) {
        std::cout << std::setprecision(6) << arr[i] << " ";
    }
    std::cout << "\n";
}

#pragma GCC pop_options