#ifndef COMPUTEMODEL_HPP
#define COMPUTEMODEL_HPP


#include <vector>
#include <string>
#include <unordered_map>

#include "include/model.hpp"
#include "include/integrator.hpp"
#include "include/Geometry.hpp"
#include "include/solver.hpp"




template <typename T_index, typename T_value>
void AssembleMatrixLinear(
    const Model<T_index, T_value>& electrostatics_problem_properties,
    const std::vector<Vertex<T_index, T_value>>& vertices,
    const std::vector<FaceFlat<T_index, T_value>>& faces_flat,
    DenseMatrix<T_index, T_value>& A,
    DenseMatrix<T_index, T_value>& b
    );

template <typename T_index, typename T_value>
void AssembleMatrixLinearTr6(
    const Model<T_index, T_value>& electrostatics_problem_properties,
    const std::vector<Vertex<T_index, T_value>>& vertices,
    const std::vector<FaceFlat<T_index, T_value>>& faces_flat,
    DenseMatrix<T_index, T_value>& A,
    DenseMatrix<T_index, T_value>& b
    );


#endif