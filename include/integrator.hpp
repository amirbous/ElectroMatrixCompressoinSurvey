#ifndef INTEGRATOR_HPP
#define INTEGRATOR_HPP

#include "model.hpp"

#include <vector>
#include <cstddef>
#include <stdexcept>
#include <math.h>
#include <array>
#include <iostream>


namespace IntegratorConstants
{


    template<typename T_value>
    inline constexpr T_value pi = static_cast<T_value>(3.141592653589793238462643383279502884L);

    template<typename T_value>
    inline constexpr T_value pi2 = T_value(2) * pi<T_value>;

    template<typename T_value>
    struct QP {
        T_value l1, l2, l3, w;
    };

    // Variable templates for the base constants
    template<typename T_value> inline constexpr T_value a = static_cast<T_value>(0.470142064105115);
    template<typename T_value> inline constexpr T_value b = static_cast<T_value>(0.059715871789770);
    template<typename T_value> inline constexpr T_value c = static_cast<T_value>(0.101286507323456);
    template<typename T_value> inline constexpr T_value d = static_cast<T_value>(0.797426985353087);

    // 7-point Dunavant-like rule
    template<typename T_value>
    inline constexpr std::array<QP<T_value>, 7> Dunavant7() {
        return {{
            {T_value(1.0)/T_value(3.0), T_value(1.0)/T_value(3.0), T_value(1.0)/T_value(3.0), T_value(0.225)},
            {a<T_value>, a<T_value>, b<T_value>, T_value(0.132394152788506)},
            {a<T_value>, b<T_value>, a<T_value>, T_value(0.132394152788506)},
            {b<T_value>, a<T_value>, a<T_value>, T_value(0.132394152788506)},
            {c<T_value>, c<T_value>, d<T_value>, T_value(0.125939180544827)},
            {c<T_value>, d<T_value>, c<T_value>, T_value(0.125939180544827)},
            {d<T_value>, c<T_value>, c<T_value>, T_value(0.125939180544827)}
        }};
    }

    // 8-point Gauss-Legendre on [0,1]
    template<typename T_value>
    inline constexpr T_value GaussLegendre8_X[8] = {
        T_value(0.0198550717512319), T_value(0.101666761293187), T_value(0.237233795041836), T_value(0.408282678752175),
        T_value(0.591717321247825), T_value(0.762766204958164), T_value(0.898333238706813), T_value(0.980144928248768)
    };

    template<typename T_value>
    inline constexpr T_value GaussLegendre8_W[8] = {
        T_value(0.0506142681451881), T_value(0.111190517226687), T_value(0.156853322938944), T_value(0.181341891689181),
        T_value(0.181341891689181), T_value(0.156853322938944), T_value(0.111190517226687), T_value(0.0506142681451881)
    };
}


namespace AlgGeo
{

    template<typename T_value>
    struct Tri3
    {
        T_value c1 = T_value{0};
        T_value c2 = T_value{0};
        T_value c3 = T_value{0};
    };

    template<typename T_value>
    Vec3<T_value> operator+(const Vec3<T_value> &a, const Vec3<T_value> &b);

    template<typename T_value>
    Vec3<T_value> operator-(const Vec3<T_value> &a, const Vec3<T_value> &b);

    template<typename T_value>
    Vec3<T_value> operator*(T_value s, const Vec3<T_value> &v);

    template<typename T_value>
    T_value Dot(const Vec3<T_value> &a, const Vec3<T_value> &b);

    template<typename T_value>
    Vec3<T_value> Cross(const Vec3<T_value> &a, const Vec3<T_value> &b);

    template<typename T_value>
    T_value Norm(const Vec3<T_value> &v);

    template<typename T_index, typename T_value>
    Vec3<T_value> VertexPos(const Vertex<T_index, T_value> &v);



}

enum class ElectrostaticMode {
    Laplace = 0,
    Poisson = 1
};

enum class BemMode {
    Indirect = 0,
    Direct = 1
};

// algebra matrix stuff
// Minimal dense matrix container (row-major).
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



#endif