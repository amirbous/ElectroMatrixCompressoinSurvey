#include "include/gpu/ComputeModel.cuh"
#include "include/gpu/solver.cuh"



#include "include/integrator.hpp"
#include "include/Geometry.hpp"



#include <cuda_runtime.h>

// integration constants in constant memory

struct QP {
    double l1, l2, l3, w;
};

// Dunavant 7-point rule
__constant__ QP Dunavant7[7] =
{
    {1.0/3.0, 1.0/3.0, 1.0/3.0, 0.225},
    {0.470142064105115, 0.470142064105115, 0.059715871789770, 0.132394152788506},
    {0.470142064105115, 0.059715871789770, 0.470142064105115, 0.132394152788506},
    {0.059715871789770, 0.470142064105115, 0.470142064105115, 0.132394152788506},
    {0.101286507323456, 0.101286507323456, 0.797426985353087, 0.125939180544827},
    {0.101286507323456, 0.797426985353087, 0.101286507323456, 0.125939180544827},
    {0.797426985353087, 0.101286507323456, 0.101286507323456, 0.125939180544827}
};

// Gauss-Legendre nodes
__constant__ double GaussLegendre8_X[8] =
{
    0.0198550717512319, 0.101666761293187,
    0.237233795041836, 0.408282678752175,
    0.591717321247825, 0.762766204958164,
    0.898333238706813, 0.980144928248768
};

// Gauss-Legendre weights
__constant__ double GaussLegendre8_W[8] =
{
    0.0506142681451881, 0.111190517226687,
    0.156853322938944, 0.181341891689181,
    0.181341891689181, 0.156853322938944,
    0.111190517226687, 0.0506142681451881
};


// ------------------------------------------------------------------
// Device-side Regular Integration
// ------------------------------------------------------------------
template <typename T_value>
__device__ inline void IntegrateLinearRegular_device(
    T_value cx, T_value cy, T_value cz,       
    T_value p1x, T_value p1y, T_value p1z,    
    T_value p2x, T_value p2y, T_value p2z,    
    T_value p3x, T_value p3y, T_value p3z,    
    T_value parallelogram_area,               
    T_value* c)                               
{
    c[0] = T_value(0); c[1] = T_value(0); c[2] = T_value(0);
    
    // Will figure out how to handle the constants later
    const QP* qp = Dunavant7;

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
        
        const T_value r = sqrt(rx*rx + ry*ry + rz*rz); 
        
        if (r > T_value(1.0e-10)) {
            const T_value vkern = (T_value(0.5) * parallelogram_area * qp[j].w) / r;
            c[0] += vkern * l1;
            c[1] += vkern * l2;
            c[2] += vkern * l3;
        }
    }
}

// ------------------------------------------------------------------
// Device-side Singular Integration
// ------------------------------------------------------------------
template <typename T_value>
__device__ inline void IntegrateLinearSingular_device(
    T_value p1x, T_value p1y, T_value p1z,    
    T_value p2x, T_value p2y, T_value p2z,    
    T_value p3x, T_value p3y, T_value p3z,    
    T_value parallelogram_area,               
    T_value* c)                               
{
    c[0] = T_value(0); c[1] = T_value(0); c[2] = T_value(0);

    for (int i = 0; i < 8; ++i) {
        const T_value xi = GaussLegendre8_X[i];
        const T_value wi = GaussLegendre8_W[i];
        
        const T_value l1_base = T_value(1.0) - xi;
        const T_value sx = l1_base * p1x;
        const T_value sy = l1_base * p1y;
        const T_value sz = l1_base * p1z;
        
        for (int j = 0; j < 8; ++j) {
            const T_value eta = GaussLegendre8_X[j];
            const T_value wj = GaussLegendre8_W[j];
            
            const T_value l2 = xi * (T_value(1.0) - eta);
            const T_value l3 = xi * eta;
            
            const T_value qx = sx + l2 * p2x + l3 * p3x;
            const T_value qy = sy + l2 * p2y + l3 * p3y;
            const T_value qz = sz + l2 * p2z + l3 * p3z;
            
            const T_value rx = qx - p1x;
            const T_value ry = qy - p1y;
            const T_value rz = qz - p1z;
            
            const T_value r = sqrt(rx*rx + ry*ry + rz*rz);
            
            if (r > T_value(1.0e-12)) {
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
__global__ void AssembleMatrixLinearDevice(
    T_index n_main_vertices,
    T_index n_faces,
    const Vertex<T_index, T_value>* vertices,
    const FaceFlat<T_index, T_value>* faces_flat,
    T_value* A_data,
    T_value* b_data // maybe will remove this, and have this done on the cpu at the same time (lightweight)
) {
    // row id in matrix, as well as vertex id in sorted vertices array
    const T_index v_id = blockIdx.x * blockDim.x + threadIdx.x;

    if (v_id >= n_main_vertices) {
        return;
    }

    // preload integration vertex coordinates
    const T_value cx = vertices[v_id].x;
    const T_value cy = vertices[v_id].y;
    const T_value cz = vertices[v_id].z;


    // main integration loop: integrate row_id vertex against all faces and fill matrix A
    for (T_index i = 0; i < n_faces; i++) {
        const T_index v1 = faces_flat[i].v_main1;
        const T_index v2 = faces_flat[i].v_main2;
        const T_index v3 = faces_flat[i].v_main3;

        // does not look promissing for access, not even collicit (T_T)
        const T_value p1x = vertices[v1].x, p1y = vertices[v1].y, p1z = vertices[v1].z;
        const T_value p2x = vertices[v2].x, p2y = vertices[v2].y, p2z = vertices[v2].z;
        const T_value p3x = vertices[v3].x, p3y = vertices[v3].y, p3z = vertices[v3].z;

        const T_value e1x = p2x - p1x, e1y = p2y - p1y, e1z = p2z - p1z;
        const T_value e2x = p3x - p1x, e2y = p3y - p1y, e2z = p3z - p1z;

        const T_value crx = e1y * e2z - e1z * e2y;
        const T_value cry = e1z * e2x - e1x * e2z;
        const T_value crz = e1x * e2y - e1y * e2x;

        const T_value parallelogram_area = sqrt(crx*crx + cry*cry + crz*crz);

        if (parallelogram_area <= T_value(1.0e-14)) {
            continue;
        }

        T_value c[3] = {T_value(0), T_value(0), T_value(0)};

        // no need for atmic, as each thread acts on one row; once at a time 
        // big relief :)
        if (v_id == v1) {
            IntegrateLinearSingular_device(p1x, p1y, p1z, p2x, p2y, p2z, p3x, p3y, p3z, parallelogram_area, c);
            A_data[v_id * n_main_vertices + v1] += c[0];
            A_data[v_id * n_main_vertices + v2] += c[1];
            A_data[v_id * n_main_vertices + v3] += c[2];
        } 
        else if (v_id == v2) {
            IntegrateLinearSingular_device(p2x, p2y, p2z, p3x, p3y, p3z, p1x, p1y, p1z, parallelogram_area, c);
            A_data[v_id * n_main_vertices + v2] += c[0];
            A_data[v_id * n_main_vertices + v3] += c[1];
            A_data[v_id * n_main_vertices + v1] += c[2];
        } 
        else if (v_id == v3) {
            IntegrateLinearSingular_device(p3x, p3y, p3z, p1x, p1y, p1z, p2x, p2y, p2z, parallelogram_area, c);
            A_data[v_id * n_main_vertices + v3] += c[0];
            A_data[v_id * n_main_vertices + v1] += c[1];
            A_data[v_id * n_main_vertices + v2] += c[2];
        } 
        else {
            IntegrateLinearRegular_device(cx, cy, cz, p1x, p1y, p1z, p2x, p2y, p2z, p3x, p3y, p3z, parallelogram_area, c);
            A_data[v_id * n_main_vertices + v1] += c[0];
            A_data[v_id * n_main_vertices + v2] += c[1];
            A_data[v_id * n_main_vertices + v3] += c[2];
        }
    }
}


template __global__ void AssembleMatrixLinearDevice<int, double>(
    int n_main_vertices,
    int n_faces,
    const Vertex<int, double>* vertices,
    const FaceFlat<int, double>* faces_flat,
    double* A_data,
    double* b_data
);

template __global__ void AssembleMatrixLinearDevice<int, float>(
    int n_main_vertices,
    int n_faces,
    const Vertex<int, float>* vertices,
    const FaceFlat<int, float>* faces_flat,
    float* A_data,
    float* b_data
);