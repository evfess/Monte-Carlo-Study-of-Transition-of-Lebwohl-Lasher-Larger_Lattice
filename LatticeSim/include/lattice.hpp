#ifndef LATTICE
#define LATTICE

#include "depends.hpp"
#include "molecule.hpp"
#include "angle.hpp"
#include "vec3.hpp"
#include "constants.hpp"

struct Lattice {

    std::vector<Molecule> lattice;
    size_t size;
    double temperature; // temp is in units k/eps

    Angle directorTheta;
    Angle directorPhi;

    double order; // order parameter (<P2>)

    std::mt19937 gen{};
    std::uniform_real_distribution<double> unitDist;

    // Creates a cubic lattice (NxNxN), N:=number of molecules, 
    // at a certain temperature
    Lattice(size_t n, double temp) 
    : lattice{n*n*n}, size{n}, temperature{temp} 
    , directorTheta{0.0}, directorPhi{0.0}, order{-1.0}
    , gen{std::random_device{}()}, unitDist{0.0, 1.0} {
        
        calcDirectorAndOrderParameters();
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

                double randomZ = genZ();
                double r = sqrt(1.0 - randomZ * randomZ);
                double phi = genPhi();
                
                molecule = {vec3<double>{r*cos(phi), r*sin(phi), randomZ}};
            }
        }
        
        calcDirectorAndOrderParameters();
    }

    // Generates a random z-value between -1 and 1
    double genZ()
    {
        return unitDist(gen) * 2.0 - 1.0;
    }

    // Generates a random angle between 0 and 2PI
    double genPhi()
    {
        return 2.0 * M_PI * unitDist(gen);
    }

    // Finds and returns a molecule at the position (x,y,z) in the lattice,
    // with periodic boundaries (if past bounds, return the one at the other side)
    Molecule& atPos(int x, int y, int z) {
        int s = static_cast<int>(size);

        // wraps around bounds
        x = (x % s + s) % s;
        y = (y % s + s) % s;
        z = (z % s + s) % s;

        return lattice[x + (y * size) + (z * size * size)];
    }

    // Calculates the energy between neighboring molecules E_ij using thier orientations
    double neighborEnergy(const Molecule &m1, const Molecule &m2) {

        double cosAngle = m1.cosAngleBetween(m2);
        return -(1.5 * cosAngle * cosAngle - 0.5);
    }

    // Calculates the energy of a configuration (one site on the lattice)
    double siteEnergy(int x, int y, int z, const Molecule &current) {
        double energy = 0.0;

        energy += neighborEnergy(current, atPos(x+1,y,z));
        energy += neighborEnergy(current, atPos(x-1,y,z));
        energy += neighborEnergy(current, atPos(x,y+1,z));
        energy += neighborEnergy(current, atPos(x,y-1,z));
        energy += neighborEnergy(current, atPos(x,y,z+1));
        energy += neighborEnergy(current, atPos(x,y,z-1));

        return energy;
    }

    // Calculates the Q-tensor of the system
    Eigen::Matrix3d qTensor() {
        Eigen::Matrix3d Q{};

        Eigen::Matrix3d totalU{};

        int s = static_cast<int>(size);
        for (int x = 0; x < s; x++) {
            for (int y = 0; y < s; y++) {
                for (int z = 0; z < s; z++) {
                    totalU += uOuterProd(x,y,z);
                }
            }
        }

        Q = (1.5 / static_cast<double>(size * size * size)) * totalU - (0.5 * Eigen::Matrix3d::Identity());
        return Q;

    }

    // Calculates the outer product of the orientation vector of a molecule
    Eigen::Matrix3d uOuterProd(int x, int y, int z) {

        Eigen::Matrix3d U{};

        Molecule current = atPos(x,y,z);

        double ux = current.unitVector.x; // sin(current.theta.radians) * cos(current.phi.radians);
        double uy = current.unitVector.y; // sin(current.theta.radians) * sin(current.phi.radians);
        double uz = current.unitVector.z; //cos(current.theta.radians);

        Eigen::Vector3d littleu{ux, uy, uz};

        U = littleu * littleu.transpose();

        return U;
    }

    // Calculates the director of a system and stores it in lattice as
    // directorPhi and directorTheta
    void calcDirectorAndOrderParameters() {
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eigensolver(qTensor());
        if (eigensolver.info() != Eigen::Success) abort();

        Eigen::Vector3d eigenvalues = eigensolver.eigenvalues();

        int index = 0;
        double max = eigenvalues(0);
        for (int i = 0; i < eigenvalues.size(); i++) {
            if (eigenvalues(i) > max) {
                index = i;
                max = eigenvalues(i);
            }
        }
        order = eigenvalues(index);

        Eigen::Vector3d director = eigensolver.eigenvectors().col(index);

        directorTheta = atan2(director.y(), director.x());

        directorPhi = acos(director.z()/director.norm());

    }

    // One pass through the lattice, after many passes should
    // reach equilibrium, returns the total energy
    void equilibrate() {
        int s = static_cast<int>(size);
        for (int x = 0; x < s; x++) {
            for (int y = 0; y < s; y++) {
                for (int z = 0; z < s; z++) {
                    Molecule current = atPos(x,y,z);
                    double currentEnergy = siteEnergy(x,y,z, current);

                    double randomZ = genZ();
                    double r = sqrt(1.0 - randomZ * randomZ);
                    double phi = genPhi();
                    Molecule trial = Molecule{vec3<double>{r*cos(phi), r*sin(phi), randomZ}};
                    double newEnergy = siteEnergy(x,y,z, trial);

                    double difference = newEnergy - currentEnergy;

                    if (difference < 0) {
                        atPos(x,y,z) = trial;
                    } else {
                        double acceptProb = exp(-difference / temperature); 
                        // temp is in units kT/eps
                        if (unitDist(gen) < acceptProb) {
                            atPos(x,y,z) = trial;
                        }
                    }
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

    // Calculates the total energy of a configuration
    double totalEnergy() {
        double total = 0.0;

        int s = static_cast<int>(size);
        for (int x = 0; x < s; x++) {
            for (int y = 0; y < s; y++) {
                for (int z = 0; z < s; z++) {
                    total += siteEnergy(x,y,z, atPos(x,y,z));
                }
            }
        }
        return total / 2.0;
    }

    // Calculates the average energy of a molecule in the configuration
    double avgEnergy() {
        return totalEnergy() / static_cast<double>(size * size * size);
    }

};

#endif