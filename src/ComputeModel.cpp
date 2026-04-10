#include "include/model.hpp"
#include "include/integrator.hpp"
#include "include/ComputeModel.hpp"


#include <cmath>
#include <vector>
#include <map>
#include <array>
#include <memory>
#include<unordered_map>


template <typename T_index, typename T_value>
void AssembleMatrix(
    const Model<T_index, T_value>& electrostatics_problem_properties,
    const std::vector<Vertex<T_index, T_value>>& vertices,
    const std::vector<Face<T_index, T_value>>& faces,
    DenseMatrix<T_index, T_value>& A,
    DenseMatrix<T_index, T_value>& b
    ) {
        return; // Placeholder to avoid linker errors until implementation is added

}

template void AssembleMatrix<int, float>(
    const Model<int, float>&,
    const std::vector<Vertex<int, float>>&,
    const std::vector<Face<int, float>>&,
    DenseMatrix<int, float>&,
    DenseMatrix<int, float>&
);

template void AssembleMatrix<int, double>(
    const Model<int, double>&,
    const std::vector<Vertex<int, double>>&,
    const std::vector<Face<int, double>>&,
    DenseMatrix<int, double>&,
    DenseMatrix<int, double>&
);
