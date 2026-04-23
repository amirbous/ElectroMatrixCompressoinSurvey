#ifndef COMPUTEMODEL_CUH
#define COMPUTEMODEL_CUH

#include "include/model.hpp"
#include "include/Geometry.hpp"
#include "include/integrator.hpp"
#include "include/solver.hpp"

#include <cuda_runtime.h>

template <typename T_index, typename T_value>
__global__ void AssembleMatrixLinearDevice(
    T_index n_main_vertices,
    T_index n_faces,
    const Vertex<T_index, T_value>* vertices,
    const FaceFlat<T_index, T_value>* faces_flat,
    T_value* A_data,
    T_value* b_data
);


#endif