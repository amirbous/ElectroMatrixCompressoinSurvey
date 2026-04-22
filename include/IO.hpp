#ifndef IO_HPP
#define IO_HPP

#include "include/model.hpp"
#include "include/integrator.hpp"
#include "include/solver.hpp"

#include <stdio.h>
#include <string>
#include <vector>
#include <chrono>

void PrintElectrostaticHeader();


void PrintTime(std::chrono::steady_clock::time_point t1, 
                std::chrono::steady_clock::time_point t2,
                const std::string& operation_name);

template <typename T_index, typename T_value>
void WriteAmtxText(
    const std::string& filePath,
    const std::unique_ptr<DenseMatrix<T_index, T_value>>& A,
    const std::unique_ptr<DenseMatrix<T_index, T_value>>& b);

template <typename T_index, typename T_value>
void ReadConfig(Model<T_index, T_value>& electrostatic_model);


template <typename T_index, typename T_value>
void LoadGeometry( std::vector<Vertex<T_index, T_value>>& vertices, 
                  std::vector<FaceFlat<T_index, T_value>>& faces_flat,
                  std::vector<FaceCurved<T_index, T_value>>& faces_curved,
                  Model<T_index, T_value>& electrostatics_problem_properties);  

template<typename T_index, typename T_value>
void PrintMatrixBlockConsole(std::unique_ptr<DenseMatrix<T_index, T_value>>& A, T_index row_start, T_index row_end, T_index col_start, T_index col_end);
#endif



