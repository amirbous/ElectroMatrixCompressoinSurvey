#include "include/solver.hpp"
#include "include/model.hpp"
#include "include/integrator.hpp"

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



template<typename T_index, typename T_value>
T_value norm2(const std::vector<T_value>& v)
{
    T_value sum = 0;
    for(auto val : v) sum += val*val;
    return std::sqrt(sum);
}

template<typename T_index, typename T_value>
void matvec(const DenseMatrix<T_index,T_value>& A,
            const std::vector<T_value>& x,
            std::vector<T_value>& y)
{
    T_index n = A.rows;

    for(T_index i=0;i<n;i++)
    {
        y[i] = 0;
        for(T_index j=0;j<n;j++)
            y[i] += A(i,j)*x[j];
    }
}

template<typename T_index, typename T_value>
void gmres(
    const DenseMatrix<T_index,T_value>& A,
    DenseMatrix<T_index,T_value>& x,
    const DenseMatrix<T_index,T_value>& b,
    T_index restart,
    T_index max_iter,
    T_value tol)
{
    // error check for empty matrix
    if (A.cols == 0 || A.rows == 0) {
        throw std::invalid_argument("gmres: Input matrix A must be non-empty");
    }

    T_index n = A.rows; 

    std::vector<T_value> r(n);
    std::vector<T_value> Ax(n);

    std::vector<std::vector<T_value>> V(restart+1,
                                           std::vector<T_value>(n));

    std::vector<std::vector<T_value>> H(restart+1,
                                           std::vector<T_value>(restart));

    std::vector<T_value> cs(restart);
    std::vector<T_value> sn(restart);
    std::vector<T_value> g(restart+1);

    T_value normb = 0;
    for(T_index i=0;i<n;i++)
        // FIX 2: Changed b.at(i,0) to b(i,0)
        normb += b(i,0)*b(i,0); 

    normb = std::sqrt(normb);

    for(T_index outer=0; outer<max_iter; outer++)
    {

        std::vector<T_value> xvec(n);
        for(T_index i=0;i<n;i++)
            // FIX 2: Changed x.at(i,0) to x(i,0)
            xvec[i] = x(i,0); 

        matvec(A, xvec, Ax);

        for(T_index i=0;i<n;i++)
            // FIX 2: Changed b.at(i,0) to b(i,0)
            r[i] = b(i,0) - Ax[i]; 

        T_value beta = norm2<T_index,T_value>(r);

        if(beta / normb < tol)
            return;

        for(T_index i=0;i<n;i++)
            V[0][i] = r[i] / beta;

        std::fill(g.begin(), g.end(), 0);
        g[0] = beta;

        T_index j;

        for(j=0; j<restart; j++)
        {
            std::vector<T_value> w(n);

            matvec(A, V[j], w);

            for(T_index i=0;i<=j;i++)
            {
                H[i][j] = 0;
                for(T_index k=0;k<n;k++)
                    H[i][j] += w[k]*V[i][k];

                for(T_index k=0;k<n;k++)
                    w[k] -= H[i][j]*V[i][k];
            }

            H[j+1][j] = norm2<T_index,T_value>(w);

            if(H[j+1][j] != 0)
                for(T_index k=0;k<n;k++)
                    V[j+1][k] = w[k]/H[j+1][j];

            for(T_index i=0;i<j;i++)
            {
                T_value temp =
                    cs[i]*H[i][j] + sn[i]*H[i+1][j];

                H[i+1][j] =
                    -sn[i]*H[i][j] + cs[i]*H[i+1][j];

                H[i][j] = temp;
            }

            T_value denom =
                std::sqrt(H[j][j]*H[j][j] + H[j+1][j]*H[j+1][j]);

            cs[j] = H[j][j] / denom;
            sn[j] = H[j+1][j] / denom;

            H[j][j] =
                cs[j]*H[j][j] + sn[j]*H[j+1][j];

            H[j+1][j] = 0;

            // givens rotation
            T_value temp =
                cs[j]*g[j] + sn[j]*g[j+1];

            g[j+1] =
                -sn[j]*g[j] + cs[j]*g[j+1];

            g[j] = temp;

            if(std::abs(g[j+1]) / normb < tol)
            {
                j++;
                break;
            }
        }

        std::vector<T_value> y(j);

        for(int k=j-1;k>=0;k--)
        {
            y[k] = g[k];
            for(T_index i=k+1;i<j;i++)
                y[k] -= H[k][i]*y[i];

            y[k] /= H[k][k];
        }

        for(T_index k=0;k<j;k++)
            for(T_index i=0;i<n;i++)
                x(i,0) += V[k][i]*y[k]; 
    }
}

// TODO: for convergence testing: will take the radius of a shhere, and a vector x and get the error
//        by comparing against the actual values
template <typename T_index, typename T_value>
void EvaluteError(T_value radius, T_value load_value,
                DenseMatrix<T_index,T_value>& x0, const Model<T_index,T_value>& electrostatics_problem_properties) {

    // Correct general analytical expression: q = V / (4 * pi * R)
    T_value true_density_analytic = load_value / (4.0 * IntegratorConstants::pi<T_value> * radius);
    
    T_value L2_error{0};
    T_value max_error{0};
    T_value sum_density{0};
    T_index worst_node{0};

    for (T_index i = 0; i < electrostatics_problem_properties.n_main_vertices; ++i) {
        T_value calc = x0(i, 0);
        // Compare against the corrected analytical density
        T_value diff = std::abs(calc - true_density_analytic); 
        
        sum_density += calc;
        L2_error += diff * diff;
        
        if (diff > max_error) {
            max_error = diff;
            worst_node = i;
        }
    }
    
    L2_error = std::sqrt(L2_error / electrostatics_problem_properties.n_main_vertices);
    T_value avg_density = sum_density / electrostatics_problem_properties.n_main_vertices;

    std::cout << "-----------------------------------" << std::endl;
    std::cout << "Analytical Density:   " << true_density_analytic << std::endl;
    std::cout << "True Average Density: " << avg_density << std::endl;
    std::cout << "RMS Error:            " << L2_error << std::endl;
    std::cout << "Max Absolute Error:   " << max_error << " (at Node " << worst_node << ")" << std::endl;
    std::cout << "-----------------------------------" << std::endl;
}

template void gmres<int, float>(
    const DenseMatrix<int,float>& A,
    DenseMatrix<int,float>& x,
    const DenseMatrix<int,float>& b,
    int restart,
    int max_iter,
    float tol);

template void gmres<int, double>(
    const DenseMatrix<int,double>& A,
    DenseMatrix<int,double>& x,
    const DenseMatrix<int,double>& b,
    int restart,
    int max_iter,
    double tol);

template void EvaluteError<int, float>(float radius, float load_value,
                DenseMatrix<int,float>& x0, const Model<int,float>& electrostatics_problem_properties);

template void EvaluteError<int, double>(double radius, double load_value,
                DenseMatrix<int,double>& x0, const Model<int,double>& electrostatics_problem_properties);