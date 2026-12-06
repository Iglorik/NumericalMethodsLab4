//#include "io.hpp"

#include "function.hpp"
#include "io.hpp"
#include "nonlinear_solver.hpp"

#include <iostream>
#include <iomanip>
#include <numbers>

int main() {
    const double a = 1e-7, b = 2;
    const double toll = 1e-6;

    std::vector roots1 = root_finding::FindRoots(
        Func, FuncDerivative, a, b, toll, RootFindingMethod::Bisection);
    std::vector roots2 = root_finding::FindRoots(
        Func, FuncDerivative, a, b, toll, RootFindingMethod::FixedPointIteration);
    PrintArr(roots1);
    PrintArr(roots2);
    return 0;
}