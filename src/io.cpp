#include "io.hpp"


#include <fstream>
#include <iomanip>
#include <iostream>
#include <algorithm>
#include <stdexcept>

#pragma GCC push_options
#pragma GCC optimize ("O0") 


void PrintRoots(const root_finding::RootsFindingResult& roots_res, const std::string& method) {
    int len = static_cast<int>(roots_res.roots.size());

    std::cout << "Method " << method << ":\n";
    for (int i = 0; i < len; ++i) {
        std::cout << std::setprecision(6) << roots_res.roots[i].root << " ";
    }
    std::cout << "\n";
}

#pragma GCC pop_options
