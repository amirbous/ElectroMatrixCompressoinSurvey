#ifndef SOLVER_HPP
#define SOLVER_HPP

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

#include "include/model.hpp"



template <typename T_index, typename T_value>
struct DenseMatrix {
    T_index rows = 0;
    T_index cols = 0;
    std::vector<T_value> data; // rows*cols

    DenseMatrix() = default;

    DenseMatrix(T_index r, T_index c, T_value init = T_value{})
        : rows(r), cols(c), data(r * c, init) {}

    T_value& operator()(T_index r, T_index c) {
        if (r >= rows || c >= cols) {
            throw std::out_of_range("DenseMatrix index out of range");
        }
        return data[r * cols + c];
    }

    const T_value& operator()(T_index r, T_index c) const {
        if (r >= rows || c >= cols) {
            throw std::out_of_range("DenseMatrix index out of range");
        }
        return data[r * cols + c];
    }
};

template <typename T_index, typename T_value>
void EvaluteError(T_value radius, T_value load_value,
                DenseMatrix<T_index,T_value>& x0, const Model<T_index,T_value>& electrostatics_problem_properties);
                
template<typename T_index, typename T_value>
void gmres(
    const DenseMatrix<T_index,T_value>& A,
    DenseMatrix<T_index,T_value>& x,
    const DenseMatrix<T_index,T_value>& b,
    T_index restart,
    T_index max_iter,
    T_value tol);



#endif