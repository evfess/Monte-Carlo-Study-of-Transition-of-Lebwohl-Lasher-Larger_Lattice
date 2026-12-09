#ifndef VEC3
#define VEC3
#include <cstddef>
template <typename T>

// A vector class, written when i was learning c++
struct vec3 {

    T x, y, z;

    vec3(T x, T y, T z)
        : x{x}, y{y}, z{z} {}

    vec3<T> operator+(const vec3<T> &v) const
    {
        return vec3{
            x + v.x,
            y + v.y,
            z + v.z
        };
    }

    vec3<T> operator-(const vec3<T> &v) const
    {
        return vec3<T>{
            x - v.x,
            y - v.y,
            z - v.z
        };
    }

    vec3<T> operator*(T s) const
    {
        return vec3<T>{
            x * s,
            y * s,
            z * s
        };
    }

    vec3<T> operator/(T s) const
    {
        return vec3<T>{
            x / s,
            y / s,
            z / s
        };
    }

    vec3<T>& operator+=(const vec3<T> &v)
    {
        x += v.x;
        y += v.y;
        z += v.z;
        return *this;
    }

    vec3<T>& operator-=(const vec3<T> &v)
    {
        x -= v.x;
        y -= v.y;
        z -= v.z;
        return *this;
    }

    vec3<T>& operator*=(T s)
    {
        x *= s;
        y *= s;
        z *= s;
        return *this;
    }

    vec3<T>& operator/=(T s)
    {
        T inv = static_cast<T>(1) / s;
        x *= inv;
        y *= inv;
        z *= inv;
        return *this;
    }

    T dot(const vec3<T> &v) const
    {
        return x*v.x + y*v.y + z*v.z;
    }

    vec3<T> cross(const vec3<T> &v) const 
    {
        return vec3<T>{
            y*v.z - z*v.y,
            z*v.x - x*v.z,
            x*v.y - y*v.x
        };
    }

    T norm() const
    {
        return sqrt(x*x + y*y + z*z);
    }

    T& operator[](size_t index)
    {
        if (index > 2 || index < 0) {
            throw std::out_of_range("Index out of bounds (Vec3 array op.)");
        }
        switch (index) {
            case 0:
                return x;
            case 1:
                return y;
            default:
                return z;
        }
    }
    };

#endif