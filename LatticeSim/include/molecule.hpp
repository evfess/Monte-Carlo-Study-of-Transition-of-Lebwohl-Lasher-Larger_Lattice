#ifndef MOLECULE
#define MOLECULE

#include "angle.hpp"
#include "vec3.hpp"

// aligning on byte boundaries helps with leakage
// though uses more memory
struct alignas(32) Molecule {

    vec3<double> unitVector;
    double pad = 0.0; // does nothing

     // initialize with molecule pointing in +z direction
    Molecule() 
    : unitVector{0.0, 0.0, 1.0} {}

    // initializes with molecule pointing in theta and phi direction
    // (unused as of right now)
    Molecule(double t, double p) 
    : unitVector{sin(t)*cos(p), sin(t)*sin(p), cos(t)} {}

    // initializes with molecule pointing in vector u direction
    Molecule(vec3<double> u) 
    : unitVector{u/u.norm()} {}

    // cos(angle between) = v1 dot v2 / |v1||v2| BUT v1 and v2 will already
    // be normalized
    double cosAngleBetween(const Molecule &m) const {
        return unitVector.dot(m.unitVector); // /(unitVector.norm() * m.unitVector.norm());
    }

};

#endif