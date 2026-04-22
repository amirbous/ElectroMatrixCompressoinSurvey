// just for small backup and testing purposes
#include "include/model.hpp"
#include "include/ComputeModel.hpp"
#include "include/integrator.hpp"

// Helper to normalize the array in place
// Note: depending on performance, maybe just use as lambda expression instead
template<typename T_value>
void NormalizeArray(std::array<T_value, 3>& n) {
    double len = std::sqrt((n[0] * n[0] + n[1] * n[1] + n[2] * n[2]));
    if (len > 1e-12) {
        n[0] = (n[0] / len);
        n[1] = (n[1] / len);
        n[2] = (n[2] / len);
    } else {
        n[0] = 0.0; n[1] = 0.0; n[2] = 0.0;
    }
}

template <typename T_index, typename T_value>
void ComputeNormals(Model<T_index, T_value>& electrostatic_model, 
                    std::vector<Vertex<T_index, T_value>>& vertices, 
                    std::vector<Face<T_index, T_value>>& faces) {
    
    // Will decide how to handle this in the future: store the map or sort the indices array
    // indices in fortran are from 1 to n, in c++ from 0 to n-1.
    // TODO
    std::map<T_index, T_index> id_to_index;
    for (T_index i = 0; i < electrostatic_model.total_vertices(); ++i) {
        id_to_index[vertices[i].v_id] = i;
        
        // Reset normals to 0 before accumulation
        vertices[i].normal_vector = {0.0, 0.0, 0.0};
    }

    for (const auto& face : faces) {
        
        // Indices for the 6 nodes
        // c1, c2, c3 = Corners
        // e1, e2, e3 = Midsides (e1 between c1-c2, e2 between c2-c3, e3 between c3-c1)
        T_index idx_c1 = id_to_index[face.v_main1];
        T_index idx_c2 = id_to_index[face.v_main2];
        T_index idx_c3 = id_to_index[face.v_main3];
        T_index idx_e1 = id_to_index[face.v_aux1];
        T_index idx_e2 = id_to_index[face.v_aux2];
        T_index idx_e3 = id_to_index[face.v_aux3];

        const Vertex<T_index, T_value>& c1 = vertices[idx_c1];
        const Vertex<T_index, T_value>& c2 = vertices[idx_c2];
        const Vertex<T_index, T_value>& c3 = vertices[idx_c3];
        const Vertex<T_index, T_value>& e1 = vertices[idx_e1];
        const Vertex<T_index, T_value>& e2 = vertices[idx_e2];
        const Vertex<T_index, T_value>& e3 = vertices[idx_e3];

        // C1
        {
            // Tangent along Edge 1 (c1 -> e1 -> c2)
            T_value tx_u = -3.0*c1.x + 4.0*e1.x - 1.0*c2.x;
            T_value ty_u = -3.0*c1.y + 4.0*e1.y - 1.0*c2.y;
            T_value tz_u = -3.0*c1.z + 4.0*e1.z - 1.0*c2.z;

            // Tangent along Edge 3 reversed (c1 -> e3 -> c3)
            T_value tx_v = -3.0*c1.x + 4.0*e3.x - 1.0*c3.x;
            T_value ty_v = -3.0*c1.y + 4.0*e3.y - 1.0*c3.y;
            T_value tz_v = -3.0*c1.z + 4.0*e3.z - 1.0*c3.z;

            // Cross Product (U x V)
            T_value nx = ty_u * tz_v - tz_u * ty_v;
            T_value ny = tz_u * tx_v - tx_u * tz_v;
            T_value nz = tx_u * ty_v - ty_u * tx_v;

            T_value len = std::sqrt(nx*nx + ny*ny + nz*nz);
            if(len > 1e-12) {
                vertices[idx_c1].normal_vector[0] += static_cast<T_value>(nx / len);
                vertices[idx_c1].normal_vector[1] += static_cast<T_value>(ny / len);
                vertices[idx_c1].normal_vector[2] += static_cast<T_value>(nz / len);
            }
        }

        // C2
        {
            // Tangent along Edge 2 (c2 -> e2 -> c3)
            T_value tx_u = -3.0*c2.x + 4.0*e2.x - 1.0*c3.x;
            T_value ty_u = -3.0*c2.y + 4.0*e2.y - 1.0*c3.y;
            T_value tz_u = -3.0*c2.z + 4.0*e2.z - 1.0*c3.z;

            // Tangent along Edge 1 reversed (c2 -> e1 -> c1)
            T_value tx_v = -3.0*c2.x + 4.0*e1.x - 1.0*c1.x;
            T_value ty_v = -3.0*c2.y + 4.0*e1.y - 1.0*c1.y;
            T_value tz_v = -3.0*c2.z + 4.0*e1.z - 1.0*c1.z;

            T_value nx = ty_u * tz_v - tz_u * ty_v;
            T_value ny = tz_u * tx_v - tx_u * tz_v;
            T_value nz = tx_u * ty_v - ty_u * tx_v;

            T_value len = std::sqrt(nx*nx + ny*ny + nz*nz);
            if(len > 1e-12) {
                vertices[idx_c2].normal_vector[0] += static_cast<T_value>(nx / len);
                vertices[idx_c2].normal_vector[1] += static_cast<T_value>(ny / len);
                vertices[idx_c2].normal_vector[2] += static_cast<T_value>(nz / len);
            }
        }

        // C3
        {
            // Tangent along Edge 3 (c3 -> e3 -> c1)
            T_value tx_u = -3.0*c3.x + 4.0*e3.x - 1.0*c1.x;
            T_value ty_u = -3.0*c3.y + 4.0*e3.y - 1.0*c1.y;
            T_value tz_u = -3.0*c3.z + 4.0*e3.z - 1.0*c1.z;

            // Tangent along Edge 2 reversed (c3 -> e2 -> c2)
            T_value tx_v = -3.0*c3.x + 4.0*e2.x - 1.0*c2.x;
            T_value ty_v = -3.0*c3.y + 4.0*e2.y - 1.0*c2.y;
            T_value tz_v = -3.0*c3.z + 4.0*e2.z - 1.0*c2.z;

            T_value nx = ty_u * tz_v - tz_u * ty_v;
            T_value ny = tz_u * tx_v - tx_u * tz_v;
            T_value nz = tx_u * ty_v - ty_u * tx_v;

            T_value len = std::sqrt(nx*nx + ny*ny + nz*nz);
            if(len > 1e-12) {
                vertices[idx_c3].normal_vector[0] += static_cast<T_value>(nx / len);
                vertices[idx_c3].normal_vector[1] += static_cast<T_value>(ny / len);
                vertices[idx_c3].normal_vector[2] += static_cast<T_value>(nz / len);
            }
        }
    }

    // normalize
    for (auto& vertex : vertices) {
        NormalizeArray<T_value>(vertex.normal_vector);
    }
}

template void ComputeNormals<int, float>(
    Model<int, float>&,
    std::vector<Vertex<int, float>>&,
    std::vector<Face<int, float>>&
);
template void ComputeNormals<int, double>(
    Model<int, double>&,
    std::vector<Vertex<int, double>>&,
    std::vector<Face<int, double>>&
);

template void NormalizeArray<float>(
    std::array<float, 3>&
);

template void NormalizeArray<double>(
    std::array<double, 3>&
);

