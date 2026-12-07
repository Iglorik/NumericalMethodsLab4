#include "function.hpp"
#include "io.hpp"
#include "nonlinear_solver.hpp"

#include <cstdlib>
#include <exception>
#include <iostream>



int main() {
    try {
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

        PrintArr(roots1, "Bisection");
        PrintArr(roots2, "FPI");
        PrintArr(roots3, "Newton");
        PrintArr(roots4, "Secant");
        PrintArr(roots5, "Chord");
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
