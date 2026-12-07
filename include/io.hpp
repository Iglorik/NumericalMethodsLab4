#pragma once

#include "types.hpp"

#include <vector>
#include <string>

void IntegrationErrorsToFile(
    const std::string& path,
    const std::vector<double>& integration_errors);

void PrintArr(const std::vector<double>& arr, const std::string& method);