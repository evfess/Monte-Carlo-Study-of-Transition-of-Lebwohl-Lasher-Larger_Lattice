#ifndef VEC3
#define VEC3
#include <cstddef>
template <typename T>

struct vec3 {

    T x, y, z;

    vec3(T x, T y, T z)
        : x{x}, y{y}, z{z} {}

    vec3<T> operator+(const vec3<T> &v)
    {
        return vec3{
            x + v.x,
            y + v.y,
            z + v.z
        };
    }

    vec3<T> operator-(const vec3<T> &v)
    {
        return vec3<T>{
            x - v.x,
            y - v.y,
            z - v.z
        };
    }

    vec3<T> operator*(T s)
    {
        return vec3<T>{
            x * s,
            y * s,
            z * s
        };
    }

    vec3<T> operator/(T s)
    {
        return vec3<T>{
            x / s,
            y / s,
            z / s
        };
    }

    vec3<T>& operator+=(const vec3<T> &v)
    {
        return vec3<T>{
            x += v.x,
            y += v.y,
            z += v.z
        };
    }

    vec3<T>& operator-=(const vec3<T> &v)
    {
        return vec3<T>{
            x -= v.x,
            y -= v.y,
            z -= v.z
        };
    }

    vec3<T>& operator*=(T s)
    {
        return vec3<T>{
            x *= s,
            y *= s,
            z *= s
        };
    }

    vec3<T>& operator/=(T s)
    {
        return vec3<T>{
            x /= s,
            y /= s,
            z /= s
        };
    }

    T dot(const vec3<T> &v) const
    {
        return x*v.x + y*v.y + z*v.z;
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