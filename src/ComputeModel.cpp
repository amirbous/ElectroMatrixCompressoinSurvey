#include "include/model.hpp"
#include "include/integrator.hpp"
#include "include/ComputeModel.hpp"
#include "include/Geometry.hpp"
#include "include/solver.hpp"


#include <cmath>
#include <vector>
#include <map>
#include <array>
#include <memory>
#include<unordered_map>


template <typename T_value>
inline void IntegrateLinearRegular(
    T_value cx, T_value cy, T_value cz,       // Collocation point
    T_value p1x, T_value p1y, T_value p1z,    // Face node 1
    T_value p2x, T_value p2y, T_value p2z,    // Face node 2
    T_value p3x, T_value p3y, T_value p3z,    // Face node 3
    T_value parallelogram_area,               // ||e1 x e2||
    T_value* c)                               // Output array of size 3
{
    c[0] = T_value(0); c[1] = T_value(0); c[2] = T_value(0);
    const auto qp = IntegratorConstants::Dunavant7<T_value>();

    for (int j = 0; j < 7; ++j) {
        const T_value l1 = qp[j].l1;
        const T_value l2 = qp[j].l2;
        const T_value l3 = qp[j].l3;

        const T_value qx = l1 * p1x + l2 * p2x + l3 * p3x;
        const T_value qy = l1 * p1y + l2 * p2y + l3 * p3y;
        const T_value qz = l1 * p1z + l2 * p2z + l3 * p3z;
        
        const T_value rx = cx - qx;
        const T_value ry = cy - qy;
        const T_value rz = cz - qz;
        const T_value r = std::sqrt(rx*rx + ry*ry + rz*rz); // distance
        
        if (r > T_value(1.0e-10)) {
            // Shortcut: 0.5 * parallelogram_area = actual triangle area
            const T_value vkern = (T_value(0.5) * parallelogram_area * qp[j].w) / r;
            c[0] += vkern * l1;
            c[1] += vkern * l2;
            c[2] += vkern * l3;
        }
    }
}


template <typename T_value>
inline void IntegrateLinearSingular(
    T_value p1x, T_value p1y, T_value p1z,    // Singular corner node
    T_value p2x, T_value p2y, T_value p2z,    // Opposite node 1
    T_value p3x, T_value p3y, T_value p3z,    // Opposite node 2
    T_value parallelogram_area,               // ||e1 x e2||
    T_value* c)                               // Output array of size 3
{
    c[0] = T_value(0); c[1] = T_value(0); c[2] = T_value(0);

    for (int i = 0; i < 8; ++i) {
        const T_value xi = IntegratorConstants::GaussLegendre8_X<T_value>[i];
        const T_value wi = IntegratorConstants::GaussLegendre8_W<T_value>[i];
        
        const T_value l1_base = T_value(1.0) - xi;
        const T_value sx = l1_base * p1x;
        const T_value sy = l1_base * p1y;
        const T_value sz = l1_base * p1z;
        
        for (int j = 0; j < 8; ++j) {
            const T_value eta = IntegratorConstants::GaussLegendre8_X<T_value>[j];
            const T_value wj = IntegratorConstants::GaussLegendre8_W<T_value>[j];
            
            const T_value l2 = xi * (T_value(1.0) - eta);
            const T_value l3 = xi * eta;
            
            const T_value qx = sx + l2 * p2x + l3 * p3x;
            const T_value qy = sy + l2 * p2y + l3 * p3y;
            const T_value qz = sz + l2 * p2z + l3 * p3z;
            
            const T_value rx = qx - p1x;
            const T_value ry = qy - p1y;
            const T_value rz = qz - p1z;
            const T_value r = std::sqrt(rx*rx + ry*ry + rz*rz);
            
            if (r > T_value(1.0e-12)) {
                // Det(Duffy Jacobian) = 2 * TriangleArea * xi.
                // 2 * triangle_area = parallelogram_area
                const T_value dA = parallelogram_area * xi * wi * wj;
                const T_value vkern = dA / r;
                c[0] += vkern * l1_base;
                c[1] += vkern * l2;
                c[2] += vkern * l3;
            }
        }
    }
}

template <typename T_index, typename T_value>
void AssembleMatrixLinear(
    const Model<T_index, T_value>& electrostatics_problem_properties,
    const std::vector<Vertex<T_index, T_value>>& vertices,
    const std::vector<FaceFlat<T_index, T_value>>& faces_flat,
    DenseMatrix<T_index, T_value>& A,
    DenseMatrix<T_index, T_value>& b
) {
    // error checks for empty geometry
    if (electrostatics_problem_properties.n_main_vertices == 0) {
        throw std::invalid_argument("AssembleMatrixLinear: No main vertices in the model");
    }
    if (electrostatics_problem_properties.n_faces == 0) {
        throw std::invalid_argument("AssembleMatrixLinear: No faces in the model");
    }

    for (T_index i = 0; i < electrostatics_problem_properties.n_main_vertices; ++i) {

        const T_value cx = vertices[i].x;
        const T_value cy = vertices[i].y;
        const T_value cz = vertices[i].z;

        // nested loop
        for (T_index j = 0; j < electrostatics_problem_properties.n_faces; ++j) {
            const auto& face = faces_flat[j];
            const T_index v1 = face.v_main1;
            const T_index v2 = face.v_main2;
            const T_index v3 = face.v_main3;

            // Fetch face coordinates
            const T_value p1x = vertices[v1].x, p1y = vertices[v1].y, p1z = vertices[v1].z;
            const T_value p2x = vertices[v2].x, p2y = vertices[v2].y, p2z = vertices[v2].z;
            const T_value p3x = vertices[v3].x, p3y = vertices[v3].y, p3z = vertices[v3].z;

            // Compute Parallelogram Area (||e1 x e2||)
            const T_value e1x = p2x - p1x, e1y = p2y - p1y, e1z = p2z - p1z;
            const T_value e2x = p3x - p1x, e2y = p3y - p1y, e2z = p3z - p1z;
            
            const T_value crx = e1y * e2z - e1z * e2y;
            const T_value cry = e1z * e2x - e1x * e2z;
            const T_value crz = e1x * e2y - e1y * e2x;
            
            const T_value parallelogram_area = std::sqrt(crx*crx + cry*cry + crz*crz);
            
            if (parallelogram_area <= T_value(1.0e-14)) continue;

            T_value c[3] = {T_value(0), T_value(0), T_value(0)};

            // Integration branching
            if (i == v1) {
                IntegrateLinearSingular(p1x, p1y, p1z, p2x, p2y, p2z, p3x, p3y, p3z, parallelogram_area, c);
                A(i, v1) += c[0];
                A(i, v2) += c[1];
                A(i, v3) += c[2];
            } else if (i == v2) {
                // Shift cyclic order to make p2 the singular node
                IntegrateLinearSingular(p2x, p2y, p2z, p3x, p3y, p3z, p1x, p1y, p1z, parallelogram_area, c);
                A(i, v2) += c[0];
                A(i, v3) += c[1];
                A(i, v1) += c[2];
            } else if (i == v3) {
                // Shift cyclic order to make p3 the singular node
                IntegrateLinearSingular(p3x, p3y, p3z, p1x, p1y, p1z, p2x, p2y, p2z, parallelogram_area, c);
                A(i, v3) += c[0];
                A(i, v1) += c[1];
                A(i, v2) += c[2];
            } else {
                IntegrateLinearRegular(cx, cy, cz, p1x, p1y, p1z, p2x, p2y, p2z, p3x, p3y, p3z, parallelogram_area, c);
                A(i, v1) += c[0];
                A(i, v2) += c[1];
                A(i, v3) += c[2];
            }
        }
    }


    for (T_index i = 0; i < electrostatics_problem_properties.n_main_vertices; ++i) {
        b(i, 0) = vertices[i].load_value;
    }
}

template <typename T_index, typename T_value>
void AssembleMatrixTr6(
    const Model<T_index, T_value>& electrostatics_problem_properties,
    const std::vector<Vertex<T_index, T_value>>& vertices,
    const std::vector<FaceFlat<T_index, T_value>>& faces_flat,
    DenseMatrix<T_index, T_value>& A,
    DenseMatrix<T_index, T_value>& b
    ) {


        return; 
}

template void AssembleMatrixLinear<int, float>(
    const Model<int, float>&,
    const std::vector<Vertex<int, float>>&,
    const std::vector<FaceFlat<int, float>>&,
    DenseMatrix<int, float>&,
    DenseMatrix<int, float>&
);

template void AssembleMatrixLinear<int, double>(
    const Model<int, double>&,
    const std::vector<Vertex<int, double>>&,
    const std::vector<FaceFlat<int, double>>&,
    DenseMatrix<int, double>&,
    DenseMatrix<int, double>&
);

template void AssembleMatrixTr6<int, float>(
    const Model<int, float>&,
    const std::vector<Vertex<int, float>>&,
    const std::vector<FaceFlat<int, float>>&,
    DenseMatrix<int, float>&,
    DenseMatrix<int, float>&
);

template void AssembleMatrixTr6<int, double>(
    const Model<int, double>&,
    const std::vector<Vertex<int, double>>&,
    const std::vector<FaceFlat<int, double>>&,
    DenseMatrix<int, double>&,
    DenseMatrix<int, double>&
);



