#include "function.hpp"
#include "io.hpp"
#include "nonlinear_solver.hpp"

#include <iostream>



int main() {
    const double a = 1e-7, b = 2;
    const double toll = 1e-6;

    std::vector roots1 = root_finding::FindRoots(
        Func, FuncDerivative, FuncSecondDerivative, a, b, toll, RootFindingMethod::Bisection);
    std::vector roots2 = root_finding::FindRoots(
        Func, FuncDerivative, FuncSecondDerivative, a, b, toll, RootFindingMethod::FixedPointIteration);
    std::vector roots3 = root_finding::FindRoots(
        Func, FuncDerivative, FuncSecondDerivative, a, b, toll, RootFindingMethod::Newton);
    std::vector roots4 = root_finding::FindRoots(
        Func, FuncDerivative, FuncSecondDerivative, a, b, toll, RootFindingMethod::Secant);
    std::vector roots5 = root_finding::FindRoots(
        Func, FuncDerivative, FuncSecondDerivative, a, b, toll, RootFindingMethod::Chord);

    PrintArr(roots1);
    PrintArr(roots2);
    PrintArr(roots3);
    PrintArr(roots4);
    PrintArr(roots5);

    return 0;
}
