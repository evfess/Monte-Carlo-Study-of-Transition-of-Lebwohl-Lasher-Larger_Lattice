#ifndef MOLECULE
#define MOLECULE

#include "angle.hpp"
#include "vec3.hpp"

struct Molecule {

    Angle theta; // orientation polar angle
    Angle phi; // orientation azimuthal angle

    Molecule() 
    : theta{Angle{0.0}}, phi{Angle{0.0}} {}

    Molecule(double t, double p) 
    : theta{Angle{t}}, phi{Angle{p}} {}

    double cosAngleBetween(Angle t, Angle p) const {
        double sint1 = sin(theta.radians);
        double sint2 = sin(t.radians);
        double cost1 = cos(theta.radians);
        double cost2 = cos(t.radians);

        double sinp1 = sin(phi.radians);
        double sinp2 = sin(p.radians);
        double cosp1 = cos(phi.radians);
        double cosp2 = cos(p.radians);

        return sint1 * sint2 * (cosp1 * cosp2 + sinp1 * sinp2) + cost1 * cost2;
    }

    double cosAngleBetween(const Molecule &m) const {
        return cosAngleBetween(m.theta, m.phi);
    }

};

#endif