#include "../include/integrator.hpp"

#include <cmath>
#include <vector>
#include <map>
#include <array>
#include <memory>
#include <unordered_map>


namespace AlgGeo
{


    template<typename T_value>
    Vec3<T_value> operator+(const Vec3<T_value> &a, const Vec3<T_value> &b)
    {
        return {a.x + b.x, a.y + b.y, a.z + b.z};
    }

    template<typename T_value>
    Vec3<T_value> operator-(const Vec3<T_value> &a, const Vec3<T_value> &b)
    {
        return {a.x - b.x, a.y - b.y, a.z - b.z};
    }

    template<typename T_value>
    Vec3<T_value> operator*(T_value s, const Vec3<T_value> &v)
    {
        return {s * v.x, s * v.y, s * v.z};
    }

    template<typename T_value>
    T_value Dot(const Vec3<T_value> &a, const Vec3<T_value> &b)
    {
        return a.x * b.x + a.y * b.y + a.z * b.z;
    }

    template<typename T_value>
    Vec3<T_value> Cross(const Vec3<T_value> &a, const Vec3<T_value> &b)
    {
        return {
            a.y * b.z - a.z * b.y,
            a.z * b.x - a.x * b.z,
            a.x * b.y - a.y * b.x,
        };
    }

    template<typename T_value>
    T_value Norm(const Vec3<T_value> &v)
    {
        return std::sqrt(Dot(v, v));
    }

    template<typename T_value>
    Vec3<T_value> VertexPos(const Vertex<int, T_value> &v)
    {
        return {v.x, v.y, v.z};
    }



}

template AlgGeo::Vec3<float>  AlgGeo::operator+(const AlgGeo::Vec3<float>&,  const AlgGeo::Vec3<float>&);
template AlgGeo::Vec3<double> AlgGeo::operator+(const AlgGeo::Vec3<double>&, const AlgGeo::Vec3<double>&);

template AlgGeo::Vec3<float>  AlgGeo::operator-(const AlgGeo::Vec3<float>&,  const AlgGeo::Vec3<float>&);
template AlgGeo::Vec3<double> AlgGeo::operator-(const AlgGeo::Vec3<double>&, const AlgGeo::Vec3<double>&);

template AlgGeo::Vec3<float>  AlgGeo::operator*(float,  const AlgGeo::Vec3<float>&);
template AlgGeo::Vec3<double> AlgGeo::operator*(double, const AlgGeo::Vec3<double>&);

// vector algebra
template float  AlgGeo::Dot(const AlgGeo::Vec3<float>&,  const AlgGeo::Vec3<float>&);
template double AlgGeo::Dot(const AlgGeo::Vec3<double>&, const AlgGeo::Vec3<double>&);

template AlgGeo::Vec3<float>  AlgGeo::Cross(const AlgGeo::Vec3<float>&,  const AlgGeo::Vec3<float>&);
template AlgGeo::Vec3<double> AlgGeo::Cross(const AlgGeo::Vec3<double>&, const AlgGeo::Vec3<double>&);

template float  AlgGeo::Norm(const AlgGeo::Vec3<float>&);
template double AlgGeo::Norm(const AlgGeo::Vec3<double>&);