#include "include/model.hpp"
#include "include/integrator.hpp"
#include "include/IO.hpp"
#include "include/ComputeModel.hpp"
#include "include/Geometry.hpp"
#include "include/solver.hpp"

#include "include/gpu/ComputeModel.cuh"

#include <iostream>

#include <string>
#include <vector>
#include <unordered_map>
#include <memory>
#include <utility>
#include <math.h>
#include <set>
#include <algorithm>

#include <chrono>

#include <limits>

#include <CLI/CLI.hpp>

#include <cuda_runtime.h>

//CUDA

//#include <cuda_runtime.h>


#define R 10

int main(int argc, char* argv[])  {

    // variables
    using index_type = int;
    using value_type = double;


    Model<index_type, value_type>& electrostatics_problem_properties = *(new Model<index_type, value_type>{});  
    std::vector<Vertex<index_type, value_type>> vertices;
    std::vector<FaceFlat<index_type, value_type>> faces_flat;
    std::vector<FaceCurved<index_type, value_type>> faces_curved;

    Vertex<index_type, value_type> *d_vertices;
    FaceFlat<index_type, value_type> *d_faces_flat;
    value_type *d_A;
    value_type *d_b;


    bool write_matrix_to_file = false;
    bool assemble_gpu = false;
    
    std::chrono::steady_clock::time_point start_assemble, end_assemble, start_solve, end_solve;
    CLI::App app{"C Casopt Electrostatic BEM Solver"};

    // option to write matrix
    app.add_option("-w,--write", write_matrix_to_file, "write matrix. 1 write matrix, 0 (default) do not write matrix")
    ->capture_default_str()
    ->expected(1);

    app.add_option("--assemble-gpu", assemble_gpu, "assemble matrix on GPU. 1 assemble on GPU, 0 (default) assemble on CPU")
       ->capture_default_str()
       ->expected(1);


    CLI11_PARSE(app, argc, argv);
    
    std::cout << "Assemble GPU: " << assemble_gpu << std::endl;

    PrintElectrostaticHeader();


    ReadConfig(electrostatics_problem_properties);
    LoadGeometry(vertices, faces_flat, faces_curved, electrostatics_problem_properties);
    ReorderVertices(vertices, faces_flat, faces_curved, electrostatics_problem_properties);

    std::unique_ptr<DenseMatrix<index_type, value_type>> A = 
                                                std::make_unique<DenseMatrix<index_type, value_type>>(
                                                    electrostatics_problem_properties.n_main_vertices, 
                                                    electrostatics_problem_properties.n_main_vertices,
                                                    value_type{0});
    std::unique_ptr<DenseMatrix<index_type, value_type>> b = 
                                                std::make_unique<DenseMatrix<index_type, value_type>>(
                                                    electrostatics_problem_properties.n_main_vertices, 
                                                    1,
                                                    value_type{0});


    // assemble matrix
    if (assemble_gpu) {

        cudaEvent_t start, stop;
        cudaEventCreate(&start);
        cudaEventCreate(&stop);

        std::cout << "Assembling matrix on GPU..." << std::endl;
        // TODO: fill in GPU assembly flow
        cudaMalloc(&d_vertices, vertices.size() * sizeof(Vertex<index_type, value_type>));
        cudaMalloc(&d_faces_flat, faces_flat.size() * sizeof(FaceFlat<index_type, value_type>));
        cudaMalloc(&d_A, A->rows * A->cols * sizeof(value_type));
        cudaMalloc(&d_b, b->rows * b->cols * sizeof(value_type));

        cudaMemcpy(d_vertices, vertices.data(), vertices.size() * sizeof(Vertex<index_type, value_type>), cudaMemcpyHostToDevice);
        cudaMemcpy(d_faces_flat, faces_flat.data(), faces_flat.size() * sizeof(FaceFlat<index_type, value_type>), cudaMemcpyHostToDevice);
        //cudaMemcpy(d_A, A->data(), A->rows * A->cols * sizeof(value_type), cudaMemcpyHostToDevice);
        //cudaMemcpy(d_b, b->data(), b->rows * b->cols * sizeof(value_type), cudaMemcpyHostToDevice);


        cudaEventRecord(start, 0);  // 0 = default stream

        // Kernel launch
        AssembleMatrixLinearDevice<<<128, 128>>>(
            electrostatics_problem_properties.n_main_vertices,
            electrostatics_problem_properties.n_faces,
            d_vertices,
            d_faces_flat,
            d_A,
            d_b
        );

        // Record stop event
        cudaEventRecord(stop, 0);

        cudaMemcpy(A->data.data(),
                d_A,
                A->rows * A->cols * sizeof(value_type),
                cudaMemcpyDeviceToHost);

        cudaMemcpy(b->data.data(),
                d_b,
                b->rows * b->cols * sizeof(value_type),
                cudaMemcpyDeviceToHost);

        // Wait until all preceding CUDA work is done
        cudaEventSynchronize(stop);

        // Compute elapsed time
        float milliseconds = 0;
        cudaEventElapsedTime(&milliseconds, start, stop);

        std::cout << "GPU Assembly Time: " << milliseconds << " ms" << std::endl;

    }
    else {
        start_assemble = std::chrono::steady_clock::now();
        AssembleMatrixLinear(electrostatics_problem_properties, vertices, faces_flat, *A, *b);
        end_assemble = std::chrono::steady_clock::now();
        

    }


    for (index_type i = 0; i < electrostatics_problem_properties.n_main_vertices; ++i) {
        (*b)(i, 0) = vertices[i].load_value;
    }

    // x0 for solver
    std::unique_ptr<DenseMatrix<index_type, value_type>> x0 = 
                                                std::make_unique<DenseMatrix<index_type, value_type>>(electrostatics_problem_properties.n_main_vertices, 1);

    // solve
    start_solve = std::chrono::steady_clock::now();
    gmres(*A, *x0, *b, 50, 1000, 1e-6);
    end_solve = std::chrono::steady_clock::now();

    PrintGeomSummary(vertices, faces_flat, electrostatics_problem_properties);
    EvaluteError(value_type(R), vertices[0].load_value, *x0, electrostatics_problem_properties);



    PrintTime(start_assemble, end_assemble, "Assembly");
    PrintTime(start_solve, end_solve, "Solve");

    return 0;

}


