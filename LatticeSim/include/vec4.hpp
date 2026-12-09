#ifndef VEC4
#define VEC4
#include <cstddef>
#include "vec3.hpp"
template <typename T>

// unused for now
struct vec4 {

    T x, y, z, w;

    vec4(T x, T y, T z, T w)
        : x{x}, y{y}, z{z}, w{w} {}

    vec4(const vec3<T> &v, T w)
        : vec4{v.x, v.y, v.z, w} {}

    vec4<T> operator+(const vec4<T> &v)
    {
        return vec4{
            x + v.x,
            y + v.y,
            z + v.z,
            w + v.w
        };
    }

    vec4<T> operator-(const vec4<T> &v)
    {
        return vec4<T>{
            x - v.x,
            y - v.y,
            z - v.z,
            w - v.w
        };
    }

    vec4<T> operator*(T s)
    {
        return vec4<T>{
            x * s,
            y * s,
            z * s,
            w * s
        };
    }

    vec4<T> operator/(T s)
    {
        return vec4<T>{
            x / s,
            y / s,
            z / s,
            w / s
        };
    }

    vec4<T>& operator+=(const vec4<T> &v)
    {
        x += v.x;
        y += v.y;
        z += v.z;
        w += v.w;
        return *this;
    }

    vec4<T>& operator-=(const vec4<T> &v)
    {
        x -= v.x;
        y -= v.y;
        z -= v.z;
        w -= v.w;
        return *this;
    }

    vec4<T>& operator*=(T s)
    {
        x *= s;
        y *= s;
        z *= s;
        w *= s;
        return *this;
    }

    vec4<T>& operator/=(T s)
    {
        T inv = static_cast<T>(1) / s;
        x *= inv;
        y *= inv;
        z *= inv;
        w *= inv;
        return *this;
    }

    T dot(const vec4<T> &v) const
    {
        return x*v.x + y*v.y + z*v.z + w*v.w;
    }

    T norm() const
    {
        return sqrt(x*x + y*y + z*z + w*w);
    }

    T& operator[](size_t index)
    {
        if (index > 2 || index < 0) {
            throw std::out_of_range("Index out of bounds (Vec4 array op.)");
        }
        switch (index) {
            case 0:
                return x;
            case 1:
                return y;
            case 2:
                return z;
            default:
                return w;
        }
    }
    };

#endif