#ifndef MOLECULE
#define MOLECULE

#include "angle.hpp"
#include "vec3.hpp"

struct alignas(32) Molecule {

    vec3<double> unitVector;
    double pad = 0.0;

    Molecule() 
    : unitVector{0.0, 0.0, 1.0} {}

    Molecule(double t, double p) 
    : unitVector{sin(t)*cos(p), sin(t)*sin(p), cos(t)} {}

    Molecule(vec3<double> u) 
    : unitVector{u/u.norm()} {}

    double cosAngleBetween(const Molecule &m) const {
        return unitVector.dot(m.unitVector); // /(unitVector.norm() * m.unitVector.norm());
    }

};

#endif