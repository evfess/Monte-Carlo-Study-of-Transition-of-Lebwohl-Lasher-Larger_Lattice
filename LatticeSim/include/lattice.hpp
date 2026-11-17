#ifndef LATTICE
#define LATTICE

#include "depends.hpp"
#include "molecule.hpp"
#include "angle.hpp"
#include "vec3.hpp"
#include "constants.hpp"
#include "xoshiro256pp.hpp"

struct Lattice {

    std::vector<Molecule> lattice;
    std::vector<std::array<int, 6>> neighbors; // Premade table of nearest-neighbors

    size_t size;
    size_t numSites;
    double temperature; // temp is in units k/eps

    double order; // order parameter (<P2>)

    Xoshiro256pp gen{};
    std::uniform_real_distribution<double> symDist;
    std::uniform_real_distribution<double> unitDist;

    // Creates a cubic lattice (NxNxN), N:=number of molecules, 
    // at a certain temperature
    Lattice(size_t n, double temp) 
    : lattice{n*n*n}, neighbors{n*n*n}, size{n}, numSites{n*n*n}
    , temperature{temp}, order{-1.0}
    , gen{std::random_device{}()}, symDist{-1.0, 1.0}, unitDist{0.0, 1.0} {
        
        buildNeighborTable();
        calcOrder();
    }

    // Initialize the cubic lattice with all molecules pointing at (0,0)
    // with temperature 'temp'
    void init(double temp, std::string orderedness) {
        temperature = temp;

        if (orderedness == "ordered") {
            for (Molecule &molecule : lattice) {
            molecule = Molecule{};
            }
        }
        else {
            for (Molecule &molecule : lattice) {

                molecule = genUnitVec();
            }
        }
        
        calcOrder();
    }

    void buildNeighborTable() {
        int s = static_cast<int>(size);

        for (int z = 0; z < s; z++) {
            for (int y = 0; y < s; y++) {
                for (int x = 0; x < s; x++) {
                    neighbors[siteIndex(x, y, z)] = {
                        siteIndex(x+1, y, z),
                        siteIndex(x-1, y, z),
                        siteIndex(x, y+1, z),
                        siteIndex(x, y-1, z),
                        siteIndex(x, y, z+1),
                        siteIndex(x, y, z-1)
                    };
                }
            }
        }
    }

    // Finds and returns a site index at the position (x,y,z) in the lattice,
    // with periodic boundaries (if past bounds, return the one at the other side)
    int siteIndex(int x, int y, int z) {
        int s = static_cast<int>(size);

        // wraps around bounds
        x = (x % s + s) % s;
        y = (y % s + s) % s;
        z = (z % s + s) % s;

        return x + (y * s) + (z * s * s);
        
    }

    // Generates a unit vector randomly distributed across the unit sphere
    vec3<double> genUnitVec() {
        double x1, x2, s;

        do {
            x1 = symDist(gen);
            x2 = symDist(gen);
            s = x1*x1 + x2*x2;
        }
        while (s >= 1.0 || s == 0.0);

        double factor = 2.0 * std::sqrt(1.0 - s);
        return vec3<double>{x1 * factor, x2 * factor, 1.0 - 2.0 * s};
    }

    // Calculates the energy between neighboring molecules E_ij using thier orientations
    double neighborEnergy(const Molecule &m1, const Molecule &m2) const {

        double cosAngle = m1.cosAngleBetween(m2);
        return -(1.5 * cosAngle * cosAngle - 0.5);
    }

    // Calculates the Q-tensor of the system
    Eigen::Matrix3d qTensor() {
        double xx = 0.0, xy = 0.0, xz = 0.0;
        double yy = 0.0, yz = 0.0, zz = 0.0;

        for (size_t i = 0; i < numSites; i++) {
            const vec3<double> &u = lattice[i].unitVector;
            xx += u.x * u.x;
            xy += u.x * u.y;
            xz += u.x * u.z;
            yy += u.y * u.y;
            yz += u.y * u.z;
            zz += u.z * u.z;
        }

        double scale = 1.5 / static_cast<double>(numSites);
        Eigen::Matrix3d Q{};
        Q << scale * xx - 0.5, scale * xy,       scale * xz,
             scale * xy,       scale * yy - 0.5, scale * yz,
             scale * xz,       scale * yz,       scale * zz - 0.5;
        return Q;

    }

    // Calculates the outer product of the orientation vector of a molecule
    Eigen::Matrix3d uOuterProd(int x, int y, int z) {

        Eigen::Matrix3d U{};

        Molecule current = lattice[siteIndex(x, y, z)];

        double ux = current.unitVector.x; // sin(current.theta.radians) * cos(current.phi.radians);
        double uy = current.unitVector.y; // sin(current.theta.radians) * sin(current.phi.radians);
        double uz = current.unitVector.z; //cos(current.theta.radians);

        Eigen::Vector3d littleu{ux, uy, uz};

        U = littleu * littleu.transpose();

        return U;
    }

    // Calculates the order parameter of the system
    void calcOrder() {
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eigensolver(qTensor(), Eigen::EigenvaluesOnly);
        if (eigensolver.info() != Eigen::Success) abort();

        order = eigensolver.eigenvalues()(2);
    }

    double energyDiff(size_t site, const vec3<double> &uCurr, const vec3<double> &uTrial) const {
        const std::array<int, 6> &nbrs = neighbors[site];
        double diffSum = 0.0;

        for (size_t i = 0; i < 6; i++) {
            const vec3<double> &uNbr = lattice[nbrs[i]].unitVector;
            double dotTrial = uTrial.dot(uNbr);
            double dotCurr = uCurr.dot(uNbr);
            diffSum += dotTrial * dotTrial - dotCurr * dotCurr;
        }

        return -1.5 * diffSum;
    }

    // One pass through the lattice, after many passes should
    // reach equilibrium, returns the total energy
    void equilibrate() {
        double invTemp = 1.0 / temperature;

        for (size_t i = 0; i < numSites; i++) {

            vec3<double> uTrial = genUnitVec();
            double difference = energyDiff(i, lattice[i].unitVector, uTrial);

            if (difference < 0.0) {
                lattice[i].unitVector = uTrial;
            } else{
                double exponent = -difference * invTemp;

                if (exponent > -36.0 && unitDist(gen) < std::exp(-difference * invTemp)) {

                    lattice[i].unitVector = uTrial;
                }
            }
        }
    }

    // equilibrates n times
    void equilibrate(size_t n) { 
        for (size_t i = 0; i < n; i++) {
            equilibrate();
        }
    }

    // Calculates the energy of a configuration (one site on the lattice)
    double siteEnergy(int site, const Molecule &current) const {
        double energy = 0.0;

        const std::array<int, 6> &nbrs = neighbors[site];

        for (size_t i = 0; i < 6; i++) {
            energy += neighborEnergy(current, lattice[nbrs[i]]);
        }

        return energy;
    }

    // Calculates the total energy of a configuration
    double totalEnergy() {
        double total = 0.0;

        for (size_t i = 0; i < numSites; i++) {
            total += siteEnergy(i, lattice[i]);
        }
        return total * 0.5;
    }

    // Calculates the average energy of a molecule in the configuration
    double avgEnergy() {
        return totalEnergy() / static_cast<double>(size * size * size);
    }

};

#endif