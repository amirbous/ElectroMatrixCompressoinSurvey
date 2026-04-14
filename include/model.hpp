#ifndef MODEL_HPP
#define MODEL_HPP

#include <array>
#include <string>
#include <vector>
#include <iostream>
#include <iomanip>

namespace AlgGeo {

template<typename T_value>
struct Vec3 {
    T_value x = 0.0f;
    T_value y = 0.0f;
    T_value z = 0.0f;
};

template<typename T_value>
struct TriNodes {
    Vec3<T_value> p1;
    Vec3<T_value> p2;
    Vec3<T_value> p3;
};

template<typename T_value>
struct Tri6Nodes {
    Vec3<T_value> p1;
    Vec3<T_value> p2;
    Vec3<T_value> p3;
    Vec3<T_value> p4;
    Vec3<T_value> p5;
    Vec3<T_value> p6;
};

}

template<typename T_index, typename T_value>
struct Model {

    std::string model_name;

    T_index n_main_vertices{0};
    T_index n_auxiliary_vertices{0};
    T_index n_faces{0};
    T_index n_electrodes{0};

    T_index total_vertices() const {
        return n_main_vertices + n_auxiliary_vertices;
    }

    std::array<T_index, 50> electrode_ids{};
    std::array<T_value, 50> electrode_load_values{};
    std::array<std::string, 50> material_names;
};

template<typename T_index, typename T_value>
struct Vertex {

    Vertex()
        : x(0.0f), y(0.0f), z(0.0f),
          load_value(0.0f), v_id(0) {}

    Vertex(T_value x, T_value y, T_value z)
        : x(x), y(y), z(z),
          load_value(0.0f), v_id(0) {}

    Vertex(T_value x, T_value y, T_value z, T_index v_id)
        : x(x), y(y), z(z),
          load_value(0.0f), v_id(v_id) {}

    Vertex(T_value x, T_value y, T_value z, T_value load_value, T_index v_id)
        : x(x), y(y), z(z),
          load_value(load_value), v_id(v_id) {}

    Vertex(const Vertex& other)
        : x(other.x), y(other.y), z(other.z),
          load_value(other.load_value), v_id(other.v_id) {}

    Vertex& operator=(const Vertex&) = default;

    bool operator<(const Vertex& other) const {
        return v_id < other.v_id;
    }

    bool operator==(const Vertex& other) const {
        return v_id == other.v_id;
    }

    T_value x;
    T_value y;
    T_value z;

    T_value load_value;
    T_index v_id;
};

template<typename T_index, typename T_value>
struct FaceCurved {

    FaceCurved()
        : v_main1(0), v_main2(0), v_main3(0),
          v_aux1(0), v_aux2(0), v_aux3(0),
          f_id(0) {}

    FaceCurved(T_index v_main1, T_index v_main2, T_index v_main3)
        : v_main1(v_main1), v_main2(v_main2), v_main3(v_main3),
          v_aux1(0), v_aux2(0), v_aux3(0),
          f_id(0) {}

    FaceCurved(T_index v_main1, T_index v_main2, T_index v_main3,
         T_index v_aux1, T_index v_aux2, T_index v_aux3,
         T_index f_id)
        : v_main1(v_main1), v_main2(v_main2), v_main3(v_main3),
          v_aux1(v_aux1), v_aux2(v_aux2), v_aux3(v_aux3),
          f_id(f_id) {}



    FaceCurved(const FaceCurved& other)
        : v_main1(other.v_main1), v_main2(other.v_main2), v_main3(other.v_main3),
          v_aux1(other.v_aux1), v_aux2(other.v_aux2), v_aux3(other.v_aux3),
          f_id(other.f_id) {}

    FaceCurved& operator=(const FaceCurved&) = default;

    bool operator<(const FaceCurved& other) const {
        return f_id < other.f_id;
    }

    bool operator==(const FaceCurved& other) const {
        return f_id == other.f_id;
    }

    T_index v_main1;
    T_index v_main2;
    T_index v_main3;

    T_index v_aux1;
    T_index v_aux2;
    T_index v_aux3;

    T_index f_id;
};


template<typename T_index, typename T_value>
struct FaceFlat {

    FaceFlat()
        : v_main1(0), v_main2(0), v_main3(0),
          f_id(0) {}

    FaceFlat(T_index v_main1, T_index v_main2, T_index v_main3)
        : v_main1(v_main1), v_main2(v_main2), v_main3(v_main3),
          f_id(0) {}

    FaceFlat(T_index v_main1, T_index v_main2, T_index v_main3,
         T_index f_id)
        : v_main1(v_main1), v_main2(v_main2), v_main3(v_main3),
          f_id(f_id) {}

    FaceFlat(const FaceFlat& other)
        : v_main1(other.v_main1), v_main2(other.v_main2), v_main3(other.v_main3),
          f_id(other.f_id) {}

    FaceFlat& operator=(const FaceFlat&) = default;

    bool operator<(const FaceFlat& other) const {
        return f_id < other.f_id;
    }

    bool operator==(const FaceFlat& other) const {
        return f_id == other.f_id;
    }

    T_index v_main1;
    T_index v_main2;
    T_index v_main3;

    T_index f_id;
};
#endif