#ifndef COMPUTEMODEL_HPP
#define COMPUTEMODEL_HPP


#include <vector>
#include <string>
#include "include/model.hpp"

enum class IntegrationMode {
    Linear = 0,
    Tr6 = 1
};


template <typename T_index, typename T_value>
void ComputeNormals(Model<T_index, T_value>& electrostatic_model, std::vector<Vertex<T_index, T_value>>& vertices, std::vector<Face<T_index, T_value>>& faces);


template <typename T_index, typename T_value>
void AssembleMatrix(
    const Model<T_index, T_value>& electrostatics_problem_properties,

    const std::vector<Vertex<T_index, T_value>>& vertices,
    const std::vector<Face<T_index, T_value>>& faces,
    DenseMatrix<T_index, T_value>& A,
    DenseMatrix<T_index, T_value>& b

    ) ;

template <typename T_index, typename T_value>
inline AlgGeo::TriNodes<T_value> GetFaceNodes(const Face<T_index, T_value>& face, 
                                        const std::vector<Vertex<T_index, T_value>>& vertices);
#endif