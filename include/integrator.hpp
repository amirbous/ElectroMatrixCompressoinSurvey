#ifndef INTEGRATOR_HPP
#define INTEGRATOR_HPP

#include "include/model.hpp"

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



#endif