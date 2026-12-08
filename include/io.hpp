#pragma once

#include "types.hpp"
#include "experiments.hpp"
#include "nonlinear_solver.hpp"

#include <filesystem>
#include <vector>
#include <string>

void IntegrationErrorsToFile(
    const std::string& path,
    const std::vector<double>& integration_errors);

void PrintRoots(const root_finding::RootsFindingResult& roots_res, const std::string& method);

void WriteExperimentResults(
    const std::filesystem::path& path,
    const experiments::ExperimentResult& results);
