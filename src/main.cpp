#include "include/model.hpp"
#include "include/integrator.hpp"
#include "include/IO.hpp"
#include "include/ComputeModel.hpp"
#include "include/Geometry.hpp"
#include "include/solver.hpp"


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

#define R 1000.0f / 10

int main(int argc, char* argv[])  {

    // variables
    using index_type = int;
    using value_type = double;

    std::string model_name{};

    Model<index_type, value_type>& electrostatics_problem_properties = *(new Model<index_type, value_type>{});  
    std::vector<Vertex<index_type, value_type>> vertices;
    std::vector<FaceFlat<index_type, value_type>> faces_flat;
    std::vector<FaceCurved<index_type, value_type>> faces_curved;

    bool write_matrix_to_file = false;
    
    CLI::App app{"C Casopt Electrostatic BEM Solver"};


    app.add_option("model_name", model_name, "Problem name")
    ->capture_default_str()
    ->expected(1);


    app.add_option("-w,--write", write_matrix_to_file, "write matrix. 1 write matrix, 0 (default) do not write matrix")
       ->capture_default_str()
       ->expected(1);

    CLI11_PARSE(app, argc, argv);
    

    PrintElectrostaticHeader();


    ReadConfig(electrostatics_problem_properties);
    LoadGeometry(vertices, faces_flat, faces_curved, electrostatics_problem_properties);
    ReorderVertices(vertices, faces_flat, faces_curved, electrostatics_problem_properties);

    std::unique_ptr<DenseMatrix<index_type, value_type>> A = 
                                                std::make_unique<DenseMatrix<index_type, value_type>>(electrostatics_problem_properties.n_main_vertices, electrostatics_problem_properties.n_main_vertices);
    std::unique_ptr<DenseMatrix<index_type, value_type>> b = 
                                                std::make_unique<DenseMatrix<index_type, value_type>>(electrostatics_problem_properties.n_main_vertices, 1);

    std::chrono::steady_clock::time_point start_assemble = std::chrono::steady_clock::now();
    AssembleMatrixLinear(electrostatics_problem_properties, vertices, faces_flat, *A, *b);
    std::chrono::steady_clock::time_point end_assemble = std::chrono::steady_clock::now();


    std::unique_ptr<DenseMatrix<index_type, value_type>> x0 = 
                                                std::make_unique<DenseMatrix<index_type, value_type>>(electrostatics_problem_properties.n_main_vertices, 1);

    std::chrono::steady_clock::time_point start_solve = std::chrono::steady_clock::now();
    gmres(*A, *x0, *b, 50, 1000, 1e-6);
    std::chrono::steady_clock::time_point end_solve = std::chrono::steady_clock::now();

    PrintGeomSummary(vertices, faces_flat, electrostatics_problem_properties);

    return 0;

}


