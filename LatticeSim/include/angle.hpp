#ifndef ANGLE
#define ANGLE

#include "depends.hpp"

struct Angle {

    double radians; // limited from 0 to 2pi

    // Constructs a angle object
    Angle(double rads) 
    : radians {fmod(rads, 2 * M_PI)} {
        if (radians < 0.0) radians += 2 * M_PI;
    }
};

#endif