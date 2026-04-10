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

#include "include/model.hpp"
#include "include/integrator.hpp"
#include "include/IO.hpp"
#include "include/ComputeModel.hpp"


#include <CLI/CLI.hpp>



int main(int argc, char* argv[])  {

    // variables
    using index_type = int;
    using value_type = double;

    std::string model_name{};

    Model<index_type, value_type>& electrostatics_problem_properties = *(new Model<index_type, value_type>{});  
    std::vector<Vertex<index_type, value_type>> vertices;
    std::vector<Face<index_type, value_type>> faces;

    bool write_matrix_to_file = false;
    
    // begin flow
    CLI::App app{"C Casopt Electrostatic BEM Solver"};


    app.add_option("model_name", model_name, "Problem name")
    ->capture_default_str()
    ->expected(1);


    app.add_option("-w,--write", write_matrix_to_file, "write matrix. 1 write matrix, 0 (default) do not write matrix")
       ->capture_default_str()
       ->expected(1);

    CLI11_PARSE(app, argc, argv);
    

    PrintCasoptHeader();


    ReadConfig(electrostatics_problem_properties);
    LoadGeometry(vertices, faces, electrostatics_problem_properties);



    //PrintTime(begin_preprocessing, end_preprocessing, "Preprocessing time");
 

    return 0;

}