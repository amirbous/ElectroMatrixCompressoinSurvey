#include "include/Geometry.hpp"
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

template <typename T_index, typename T_value>
void PrintGeomSummary(
    const std::vector<Vertex<T_index, T_value>>& vertices,
    const std::vector<FaceFlat<T_index, T_value>>& faces_flat,
    const Model<T_index, T_value>& electrostatics_problem_properties) 
{


    if (electrostatics_problem_properties.n_faces == 0) {
        std::cout << "No faces found in the geometry. Cannot compute summary." << std::endl;
        return;
    }

    T_value min_edge = std::numeric_limits<T_value>::max();
    T_value max_edge = 0.0;
    T_value sum_edge = 0.0;
    size_t edge_count = 0;

    T_value min_area = std::numeric_limits<T_value>::max();
    T_value max_area = 0.0;
    T_value sum_area = 0.0;

    for (const auto& face : faces_flat) {

        const auto& v1 = vertices[face.v_main1];
        const auto& v2 = vertices[face.v_main2];
        const auto& v3 = vertices[face.v_main3];

        auto edge_len = [](const auto& a, const auto& b) {
            auto dx = a.x - b.x;
            auto dy = a.y - b.y;
            auto dz = a.z - b.z;
            return std::sqrt(dx*dx + dy*dy + dz*dz);
        };

        T_value e1 = edge_len(v1, v2);
        T_value e2 = edge_len(v2, v3);
        T_value e3 = edge_len(v3, v1);

        std::array<T_value,3> edges = {e1,e2,e3};

        for (auto e : edges) {
            min_edge = std::min(min_edge, e);
            max_edge = std::max(max_edge, e);
            sum_edge += e;
            edge_count++;
        }

        // triangle area
        T_value e1x = v2.x - v1.x;
        T_value e1y = v2.y - v1.y;
        T_value e1z = v2.z - v1.z;

        T_value e2x = v3.x - v1.x;
        T_value e2y = v3.y - v1.y;
        T_value e2z = v3.z - v1.z;

        T_value crx = e1y * e2z - e1z * e2y;
        T_value cry = e1z * e2x - e1x * e2z;
        T_value crz = e1x * e2y - e1y * e2x;

        T_value area = 0.5 * std::sqrt(crx*crx + cry*cry + crz*crz);

        min_area = std::min(min_area, area);
        max_area = std::max(max_area, area);
        sum_area += area;
    }

    T_value avg_edge = sum_edge / edge_count;
    T_value avg_area = sum_area / faces_flat.size();

    std::cout << "-----------------------------------" << std::endl;
    std::cout << "Mesh Statistics" << std::endl;
    std::cout << "Faces:               " << faces_flat.size() << std::endl;
    std::cout << "Vertices:            " << vertices.size() << std::endl;
    std::cout << "Min Edge Length:     " << min_edge << std::endl;
    std::cout << "Max Edge Length (h): " << max_edge << std::endl;
    std::cout << "Avg Edge Length:     " << avg_edge << std::endl;
    std::cout << "Min Triangle Area:   " << min_area << std::endl;
    std::cout << "Max Triangle Area:   " << max_area << std::endl;
    std::cout << "Avg Triangle Area:   " << avg_area << std::endl;
    std::cout << "-----------------------------------" << std::endl;

}


template void PrintGeomSummary<int, double>(
    const std::vector<Vertex<int, double>>& vertices,
    const std::vector<FaceFlat<int, double>>& faces_flat,
    const Model<int, double>& electrostatics_problem_properties
);
template void PrintGeomSummary<int, float>(
    const std::vector<Vertex<int, float>>& vertices,
    const std::vector<FaceFlat<int, float>>& faces_flat,
    const Model<int, float>& electrostatics_problem_properties
);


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

