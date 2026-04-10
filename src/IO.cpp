#include "include/IO.hpp"
#include "include/integrator.hpp"
#include "include/model.hpp"

#include <iostream>

#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <unordered_set>

#include <cstring>
#include <memory>

#include <chrono>

void PrintCasoptHeader() {

    std::cout << "*****************************************" << std::endl;
    std::cout << "*          Electrostatic v1.0           *" << std::endl;
    std::cout << "*****************************************" << std::endl;
    std::cout << std::endl;
}


template <typename T_index, typename T_value>
void LoadGeometry( std::vector<Vertex<T_index, T_value>>& vertices, 
                  std::vector<Face<T_index, T_value>>& faces,
                  Model<T_index, T_value>& electrostatics_problem_properties) {
    
    std::cout << "Loading model geometries: " << electrostatics_problem_properties.model_name << std::endl;

    for (int i = 0; i < electrostatics_problem_properties.n_electrodes; ++i) {

        auto electro_id = electrostatics_problem_properties.electrode_ids[i];
        auto current_load_val = electrostatics_problem_properties.electrode_load_values[i];
        
        std::string filename = electrostatics_problem_properties.model_name + std::to_string(electro_id) + ".vtk";
        std::cout << "Reading " << filename << std::endl;

        std::ifstream file(filename);
        if (!file.is_open()) {
            std::cerr << "Error: Could not open " << filename << std::endl;
            continue;
        }

        int vertex_offset = static_cast<int>(vertices.size());
        std::string line;
        int num_points = 0;
        int num_cells = 0;

        while (std::getline(file, line)) {
            // 1. Parse Vertices
            if (line.find("POINTS") == 0) {
                std::stringstream ss(line);
                std::string keyword, type;
                ss >> keyword >> num_points >> type;

                for (int p = 0; p < num_points; ++p) {
                    double x, y, z;
                    file >> x >> y >> z;
                    
                    int new_v_id = static_cast<int>(vertices.size());
                    vertices.emplace_back(x, y, z, current_load_val, new_v_id);
                }
            }
            // 2. Parse Number of Cells
            else if (line.find("CELLS") == 0) {
                std::stringstream ss(line);
                std::string keyword;
                int connectivity_size;
                ss >> keyword >> num_cells >> connectivity_size;
            }
            // 3. Parse Faces
            else if (line.find("CONNECTIVITY") == 0) {
                for (int c = 0; c < num_cells; ++c) {
                    int m1, m2, m3, a1, a2, a3;
                    file >> m1 >> m2 >> m3 >> a1 >> a2 >> a3;

                    int new_f_id = static_cast<int>(faces.size());
                    faces.emplace_back(
                        m1 + vertex_offset, m2 + vertex_offset, m3 + vertex_offset,
                        a1 + vertex_offset, a2 + vertex_offset, a3 + vertex_offset,
                        new_f_id
                    );
                }
            }
        }
    }


    std::unordered_set<int> unique_main_vertices;
    
    unique_main_vertices.reserve(vertices.size()); 

    for (const auto& face : faces) {
        unique_main_vertices.insert(face.v_main1);
        unique_main_vertices.insert(face.v_main2);
        unique_main_vertices.insert(face.v_main3);
    }

    electrostatics_problem_properties.n_faces = static_cast<int>(faces.size());
    electrostatics_problem_properties.n_main_vertices = static_cast<int>(unique_main_vertices.size());
    

    electrostatics_problem_properties.n_auxiliary_vertices = 
        static_cast<int>(vertices.size()) - electrostatics_problem_properties.n_main_vertices;
    
    std::cout << "Finished loading geometries." << std::endl;
    std::cout << "Total Main Vertices: " << electrostatics_problem_properties.n_main_vertices << std::endl;
    std::cout << "Total Auxiliary Vertices: " << electrostatics_problem_properties.n_auxiliary_vertices << std::endl;
    std::cout << "Total Faces: " << electrostatics_problem_properties.n_faces << std::endl;
}

template <typename T_index, typename T_value>
void ReadConfig(Model<T_index, T_value>& electrostatic_model)
{
    const std::string config_filename = "elec_config.txt";

    std::ifstream config_file(config_filename);
    if (!config_file.is_open()) {
        std::cerr << "Error: Could not open config file: " << config_filename << std::endl;
        return;
    }

    // first line: model name
    config_file >> electrostatic_model.model_name;

    T_index id;
    T_value value;
    int i = 0;

    // read until end of file
    while (config_file >> id >> value) {
        electrostatic_model.electrode_ids[i] = id;
        electrostatic_model.electrode_load_values[i] = value;
        ++i;
    }

    electrostatic_model.n_electrodes = i;

    std::cout << "Finished reading config file: " << config_filename << std::endl;
    std::cout << "Model Name: " << electrostatic_model.model_name << std::endl;
    std::cout << "Electrode IDs and Load Values:" << std::endl;

    for (int j = 0; j < electrostatic_model.n_electrodes; ++j) {
        std::cout << "  Electrode " << j
                  << ": ID = " << electrostatic_model.electrode_ids[j]
                  << ", Load Value = " << electrostatic_model.electrode_load_values[j]
                  << std::endl;
    }
}

void PrintTime(std::chrono::steady_clock::time_point t1, 
                std::chrono::steady_clock::time_point t2,
                const std::string& operation_name) {

    std::chrono::duration<double> elapsed_seconds = t2 - t1;
    std::chrono::microseconds elapsed_us = std::chrono::duration_cast<std::chrono::microseconds>(elapsed_seconds);
    std::chrono::milliseconds elapsed_ms = std::chrono::duration_cast<std::chrono::milliseconds>(elapsed_seconds);
    std::chrono::seconds elapsed_s = std::chrono::duration_cast<std::chrono::seconds>(elapsed_seconds);
    std::cout << std::left  << std::setw(30) << operation_name
              << std::right << std::setw(10) << elapsed_us.count() << " [µs] "
              << std::setw(10) << elapsed_ms.count() << " [ms] "
              << std::setw(10) << elapsed_s.count()  << " [s]"
              << std::endl;
}


template<typename T_index, typename T_value>
void PrintMatrixBlockConsole(std::unique_ptr<DenseMatrix<T_index, T_value>>& A, T_index row_start, T_index row_end, T_index col_start, T_index col_end) {

    std::cout << "Matrix block [" << row_start << ":" << row_end << ", " << col_start << ":" << col_end << "]:" << std::endl;
    for (T_index i = row_start; i < row_end; ++i) {
        for (T_index j = col_start; j < col_end; ++j) {
            std::cout << std::left << std::setw(10) << 
                        std::fixed << std::setprecision(6) << (*A)(i, j) << " ";
            //print_fortran((*A)(i, j));
        }
        std::cout << std::endl;
    }
}


template <typename T_index, typename T_value>
void WriteAmtxText(
    const std::string& filePath,
    const std::unique_ptr<DenseMatrix<T_index, T_value>>& A,
    const std::unique_ptr<DenseMatrix<T_index, T_value>>& b) {
    if (A->rows != A->cols) {
        throw std::runtime_error("WriteAmtxText: matrix must be square");
    }
    if (b->rows != A->rows) {
        throw std::runtime_error("WriteAmtxText: rhs size must match matrix size");
    }

    std::ofstream out(filePath);
    if (!out) {
        throw std::runtime_error("WriteAmtxText: failed to open output file: " + filePath);
    }

    out << std::setw(21) << A->rows << "\n";
    out << std::setprecision(9);

    for (T_index i = 0; i < A->rows; ++i) {
        out << std::setw(21) << (i + 1);
        for (T_index j = 0; j < A->cols; ++j) {
            out << std::setw(18) << (*A)(i, j);
        }
        out << std::setw(18) << (*b)(i, 0) << "\n";
    }
}


template void ReadConfig<int, double>(Model<int, double>& electrostatic_model);
template void ReadConfig<int, float>(Model<int, float>& electrostatic_model);

template void LoadGeometry(std::vector<Vertex<int, double>>& vertices, 
                   std::vector<Face<int, double>>& faces,
                   Model<int, double>& electrostatics_problem_properties);
template void LoadGeometry(std::vector<Vertex<int, float>>& vertices, 
                   std::vector<Face<int, float>>& faces,
                   Model<int, float>& electrostatics_problem_properties);

template void PrintMatrixBlockConsole<int, float>(
    std::unique_ptr<DenseMatrix<int, float>>& A, 
    int row_start, int row_end, int col_start, int col_end
);

template void PrintMatrixBlockConsole<int, double>(
    std::unique_ptr<DenseMatrix<int, double>>& A, 
    int row_start, int row_end, int col_start, int col_end
);



template void WriteAmtxText<int, float>(
    const std::string& filePath,
    const std::unique_ptr<DenseMatrix<int, float>>& A,
    const std::unique_ptr<DenseMatrix<int, float>>& b
);
template void WriteAmtxText<int, double>(
    const std::string& filePath,
    const std::unique_ptr<DenseMatrix<int, double>>& A,
    const std::unique_ptr<DenseMatrix<int, double>>& b
);

