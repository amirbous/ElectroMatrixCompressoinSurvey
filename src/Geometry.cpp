#include "../include/Geometry.hpp"
#include "../include/model.hpp"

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
    const Model<T_index, T_value>& electrostatics_problem_properties) 
{
    std::cout << "Reordering mesh for GPU Subparametric assembly..." << std::endl;

    // 1. Identify which indices are Main Vertices
    // booolean array for additive index
    std::vector<bool> is_main_vertex(vertices.size(), false);
    for (const auto& face : faces_flat) {
        is_main_vertex[face.v_main1] = true;
        is_main_vertex[face.v_main2] = true;
        is_main_vertex[face.v_main3] = true;
    }

    // 2. Create the mapping: Old Index -> New Index
    std::vector<T_index> old_to_new_map(vertices.size());
    T_index main_counter = 0;
    T_index aux_counter = electrostatics_problem_properties.n_main_vertices; // Aux nodes start right after Main nodes

    for (size_t i = 0; i < vertices.size(); ++i) {
        if (is_main_vertex[i]) {
            old_to_new_map[i] = main_counter++;
        } else {
            old_to_new_map[i] = aux_counter++;
        }
    }

    // 3. Reorder the Vertices Array
    std::vector<Vertex<T_index, T_value>> reordered_vertices(vertices.size());
    for (size_t i = 0; i < vertices.size(); ++i) {
        T_index new_idx = old_to_new_map[i];
        reordered_vertices[new_idx] = vertices[i];
        reordered_vertices[new_idx].v_id = new_idx; // CRITICAL: Update the internal struct ID too!
    }
    
    // Replace the old messy array with the new perfectly ordered array
    vertices = std::move(reordered_vertices); 

    // 4. Update the Connectivity in the Faces
    for (auto& face : faces_flat) {
        face.v_main1 = old_to_new_map[face.v_main1];
        face.v_main2 = old_to_new_map[face.v_main2];
        face.v_main3 = old_to_new_map[face.v_main3];
    }

    for (auto& face : faces_curved) {
        face.v_main1 = old_to_new_map[face.v_main1];
        face.v_main2 = old_to_new_map[face.v_main2];
        face.v_main3 = old_to_new_map[face.v_main3];
        
        face.v_aux1  = old_to_new_map[face.v_aux1];
        face.v_aux2  = old_to_new_map[face.v_aux2];
        face.v_aux3  = old_to_new_map[face.v_aux3];
    }

}


template void ReorderVertices<int, double>(
    std::vector<Vertex<int, double>>& vertices,
    std::vector<FaceFlat<int, double>>& faces_flat,
    std::vector<FaceCurved<int, double>>& faces_curved,
    const Model<int, double>& electrostatics_problem_properties
);
template void ReorderVertices<int, float>(
    std::vector<Vertex<int, float>>& vertices,
    std::vector<FaceFlat<int, float>>& faces_flat,
    std::vector<FaceCurved<int, float>>& faces_curved,
    const Model<int, float>& electrostatics_problem_properties
);

