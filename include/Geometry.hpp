#ifndef GEOMETRY_HPP
#define GEOMETRY_HPP

#include "include/model.hpp"

#include <vector>
#include <map>
#include <array>
#include <memory>
#include <unordered_map>
#include <unordered_set>
#include <iostream>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <cmath>
#include <iomanip>



template <typename T_index, typename T_value>
void ReorderVertices(
    std::vector<Vertex<T_index, T_value>>& vertices,
    std::vector<FaceFlat<T_index, T_value>>& faces_flat,
    std::vector<FaceCurved<T_index, T_value>>& faces_curved,
    const Model<T_index, T_value>& electrostatics_problem_properties);


template <typename T_index, typename T_value>
void PrintGeomSummary(
    const std::vector<Vertex<T_index, T_value>>& vertices,
    const std::vector<FaceFlat<T_index, T_value>>& faces_flat,
    const Model<T_index, T_value>& electrostatics_problem_properties);

#endif 
