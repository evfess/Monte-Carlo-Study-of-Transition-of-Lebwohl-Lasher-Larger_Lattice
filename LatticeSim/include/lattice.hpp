#ifndef LATTICE
#define LATTICE

#include "depends.hpp"
#include "molecule.hpp"
#include "angle.hpp"
#include "vec3.hpp"
#include "vec4.hpp"
#include "constants.hpp"
#include "xoshiro256pp.hpp"

struct Lattice {

    std::vector<Molecule> lattice; // actual lattice of molecules
    std::vector<std::array<int, 6>> neighbors; // Premade table of nearest-neighbors

    size_t size; // lattice is size x size x size, called L in paper
    size_t numSites; // size^3, total number of sites
    double temperature; // temp is in units k/eps

    std::vector<int> evenSites; // so we can update using checkerboard
    std::vector<int> oddSites; // odds

    double order; // order parameter (<P2>)

    Xoshiro256pp gen{}; // xoshiro random number generator
    std::vector<Xoshiro256pp> threadGens; // each thread is given random number gen
    std::uniform_real_distribution<double> symDist; // symmetric distribution (-1,1)
    std::uniform_real_distribution<double> unitDist; // unit distribution (0,1)

    // Creates a cubic lattice (NxNxN), N:=number of molecules, 
    // at a certain temperature
    // N MUST be even for parallelization (checkerboard)
    Lattice(size_t n, double temp) 
    : lattice{n*n*n}, neighbors{n*n*n}, size{n}, numSites{n*n*n}
    , temperature{temp}, order{-1.0}
    , gen{std::random_device{}()}, symDist{-1.0, 1.0}, unitDist{0.0, 1.0} {
        

        int maxThreads = omp_get_max_threads();
        std::random_device rd;
        for (int t = 0; t < maxThreads; t++) {
            // all start with random seeds (found on stack overflow)
            uint64_t seed = (static_cast<uint64_t>(rd()) << 32) ^ static_cast<uint64_t>(rd());
            // build the generators for each thread
            threadGens.emplace_back(seed + static_cast<uint64_t>(t) * 0x9e3779b97f4a7c15ULL);
        }

        // build the precomputed neighbor table and checkerboards
        buildNeighborTable();
        buildCheckerboard();
        calcOrder();
    }

    // Initialize the cubic lattice with all molecules pointing at (0,0)
    // with temperature 'temp'
    void init(double temp, std::string orderedness) {
        temperature = temp;

        // if starting ordered, initialize all molecules with u pointing
        // in the z direction
        if (orderedness == "ordered") {
            for (Molecule &molecule : lattice) {
            molecule = Molecule{};
            }
        }
        // if starting disordered, initialize all molecules with u pointing
        // randomly around the unit sphere
        else {
            for (Molecule &molecule : lattice) {

                molecule = genUnitVec(gen);
            }
        }
        
        calcOrder();
    }

    // the neighbor table makes it so we dont have to
    // find every neighbor of every site, so accessing
    // neighbors is just a single array access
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

    // for parallelization, can have half of the threads
    // running through the even sites and the other running
    // through the odd sites. updating sites cannot affect
    // those of the same parity
    void buildCheckerboard() {
        int s = static_cast<int>(size);
        evenSites.reserve(numSites / 2);
        oddSites.reserve(numSites / 2);

        for (int z = 0; z < s; z++) {
            for (int y = 0; y < s; y++) {
                for (int x = 0; x < s; x++) {
                    int index = siteIndex(x, y, z);
                    // if even put in evenSites
                    if ((x + y + z) % 2 == 0) {
                        evenSites.push_back(index);
                    }
                    // if odd put in oddSites
                    else {
                        oddSites.push_back(index);
                    }
                }
            }
        }

    }

    // Finds and returns a site index at the position (x,y,z) in the lattice,
    // with periodic boundaries (if past bounds, return the one at the other side)
    // ALSO so accessing site is just one array access, not a 3D array
    int siteIndex(int x, int y, int z) {
        int s = static_cast<int>(size);

        // wraps around bounds
        x = (x % s + s) % s;
        y = (y % s + s) % s;
        z = (z % s + s) % s;

        return x + (y * s) + (z * s * s);
        
    }

    // Generates a unit vector randomly distributed across the unit sphere
    // using xoshiro random generator
    vec3<double> genUnitVec(Xoshiro256pp &localGenerator) {
        // Marsaglia's method of rejection sampling (found online, source in references)
        double x1, x2, s;
        do {
            x1 = symDist(localGenerator);
            x2 = symDist(localGenerator);
            s = x1*x1 + x2*x2;
        }
        while (s >= 1.0 || s == 0.0);

        double factor = 2.0 * std::sqrt(1.0 - s);
        return vec3<double>{x1 * factor, x2 * factor, 1.0 - 2.0 * s};
    }

    // Rotates a unit vector by a random axis by some delta
    vec3<double> rotateUnitVec(Xoshiro256pp &localGenerator, std::uniform_real_distribution<double> &localSymDist, const vec3<double> &v) {
        
        // Marsaglia's method of rejection sampling
        double x1, x2, s;
        
        do {
            x1 = localSymDist(localGenerator);
            x2 = localSymDist(localGenerator);
            s = x1*x1 + x2*x2;
        }
        while (s >= 1.0 || s == 0.0);

        double factor = 2.0 * sqrt(1.0 - s);
        vec3<double> axis{x1*factor, x2*factor, 1.0-2.0*s};
        // rotates on the random axis by some random number scaled by DELTA
        double angle = localSymDist(localGenerator) * constants::DELTA;
        double c = cos(angle);
        double sn = sin(angle);

        // final director
        vec3<double> rotated = v * c + axis.cross(v) * sn + axis * (axis.dot(v) * (1.0 - c));

        // need it normalized
        double invNorm = 1.0 / sqrt(rotated.dot(rotated));
        return rotated * invNorm;
    }

    // Calculates the energy between neighboring molecules 
    // E_ij using their orientations
    double neighborEnergy(const Molecule &m1, const Molecule &m2) const {
        // this is the second legendre polynomial of cos(theta)
        double cosAngle = m1.cosAngleBetween(m2);
        return -(1.5 * cosAngle * cosAngle - 0.5);
    }

    // Calculates the Q-tensor of the system
    // helper for the order calculation
    Eigen::Matrix3d qTensor() const {
        double xx = 0.0, xy = 0.0, xz = 0.0;
        double yy = 0.0, yz = 0.0, zz = 0.0;

        // Compute the outer product of u and u
        for (size_t i = 0; i < numSites; i++) {
            const vec3<double> &u = lattice[i].unitVector;
            xx += u.x * u.x;
            xy += u.x * u.y;
            xz += u.x * u.z;
            yy += u.y * u.y;
            yz += u.y * u.z;
            zz += u.z * u.z;
        }

        // Subtract 0.5 times the kronecker delta
        double scale = 1.5 / static_cast<double>(numSites);
        Eigen::Matrix3d Q{};
        Q << scale * xx - 0.5, scale * xy,       scale * xz,
             scale * xy,       scale * yy - 0.5, scale * yz,
             scale * xz,       scale * yz,       scale * zz - 0.5;
        return Q;

    }

    // Calculates the order parameter of the system
    void calcOrder() {
        // uses eigen to solve for the eigenvalues
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eigensolver(qTensor(), Eigen::EigenvaluesOnly);
        if (eigensolver.info() != Eigen::Success) abort(); // should never happen

        // the number (2) at the end is ALWAYS the largest eigenvalue
        order = eigensolver.eigenvalues()(2);
        
    }

    // Returns difference in energy between a proposed trial 
    // configuration and the original configuration
    double energyDiff(size_t site, const vec3<double> &uCurr, const vec3<double> &uTrial) const {
        const std::array<int, 6> &nbrs = neighbors[site];
        double diffSum = 0.0;

        // for every neighbor find the cos^2 of the angle between them
        for (size_t i = 0; i < 6; i++) {
            const vec3<double> &uNbr = lattice[nbrs[i]].unitVector;
            double dotTrial = uTrial.dot(uNbr);
            double dotCurr = uCurr.dot(uNbr);
            diffSum += dotTrial * dotTrial - dotCurr * dotCurr;
        }

        // return E_n - E_p
        return -1.5 * diffSum;
    }

    // One pass through the lattice, after many passes should
    // reach equilibrium, returns the total energy
    double equilibrate() {
        size_t accepted = 0; // useless now, 
        // was counting the number of accepted trials at some point
        double invTemp = 1.0 / temperature;

        for (size_t i = 0; i < numSites; i++) {
            vec3<double> uCurr = lattice[i].unitVector;
            vec3<double> uTrial = rotateUnitVec(gen, symDist, uCurr);
            // uCurr + genUnitVec(gen) * constants::DELTA;
            // (used to be but rotating resulted in more stable configurations)

            // E_n - E_p
            double difference = energyDiff(i, uCurr, uTrial);

            // Monte Carlo Method!
            if (difference < 0.0) {
                lattice[i].unitVector = uTrial; // accept trial config
                accepted++;
            } else {
                double exponent = -difference * invTemp;
                // if this is too low for floating point, instant rejection,
                // otherwise accept with Prob=e^(E_n - E_p)/kT
                if (exponent > -36.0 && unitDist(gen) < std::exp(exponent)) {
                    lattice[i].unitVector = uTrial;
                    accepted++;
                }
            }
        }
        return static_cast<double>(accepted) / numSites; 
        // average configurations accepted (unused)
    }

    // equilibrates n times
    double equilibrate(size_t n) { 
        double accepted = 0.0;
        for (size_t i = 0; i < n; i++) {
            accepted += equilibrate();
        }
        return accepted / n;
        // average configurations accepted (unused)
    }

    // One pass through the lattice, after many passes should
    // reach equilibrium, returns the total energy
    // Runs parity in parallel
    double equilibrateParallel(size_t n) {
        double invTemp = 1.0 / temperature;
        size_t accepted = 0;

        // parallelize the equilibrations between even and odd sites
        #pragma omp parallel reduction(+:accepted)
        {
            // each random generator will be different because
            // each threadID is different
            int threadID = omp_get_thread_num();
            // pass in unique seeds
            Xoshiro256pp &localGenerator = threadGens[threadID];
            // create thread local distributions 
            // (I guess they can be corrupted) if accessed simultaneously?
            std::uniform_real_distribution<double> localSymDist{-1.0, 1.0};
            std::uniform_real_distribution<double> localUnitDist{0.0, 1.0};

            for (size_t step = 0; step < n; step++) {
                // Update all EVEN sites in any order:
                #pragma omp for schedule(static)
                for (size_t index = 0; index < evenSites.size(); index++) {

                    int i = evenSites[index];
                    vec3<double> uCurr = lattice[i].unitVector;
                    vec3<double> uTrial = rotateUnitVec(localGenerator, localSymDist, uCurr);
                    // uCurr + genUnitVec(gen) * constants::DELTA;
                    // (used to be but rotating resulted in more stable configurations)

                    // E_n - E_p
                    double difference = energyDiff(i, uCurr, uTrial);

                    // Monte Carlo Method!
                    if (difference < 0.0) {
                        lattice[i].unitVector = uTrial; // accept trial config
                        accepted++;
                    } else{
                        double exponent = -difference * invTemp;
                        // if this is too low for floating point, instant rejection,
                        // otherwise accept with Prob=e^(E_n - E_p)/kT
                        if (exponent > -36.0 && localUnitDist(localGenerator) < std::exp(-difference * invTemp)) {

                            lattice[i].unitVector = uTrial;
                            accepted++;
                        }
                    }
                }
                // End omp

                // Update all EVEN sites in any order:
                #pragma omp for schedule(static)
                for (size_t index = 0; index < oddSites.size(); index++) {
                    int i = oddSites[index];
                    vec3<double> uCurr = lattice[i].unitVector;
                    vec3<double> uTrial = rotateUnitVec(localGenerator, localSymDist, uCurr);
                    // uCurr + genUnitVec(gen) * constants::DELTA;
                    // (used to be but rotating resulted in more stable configurations)

                    double difference = energyDiff(i, uCurr, uTrial);
                    if (difference < 0.0) {
                        lattice[i].unitVector = uTrial;
                        accepted++;
                    } else{
                        double exponent = -difference * invTemp;
                        // if this is too low for floating point, instant rejection,
                        // otherwise accept with Prob=e^(E_n - E_p)/kT
                        if (exponent > -36.0 && localUnitDist(localGenerator) < std::exp(-difference * invTemp)) {

                            lattice[i].unitVector = uTrial;
                            accepted++;
                        }
                    }
                }
                // End omp
            }
        }
        return static_cast<double>(accepted) / (numSites * n);
        // average configurations accepted (unused)
        
    }

    // Calculates the energy of a configuration (one site on the lattice)
    double siteEnergy(int site, const Molecule &current) const {
        double energy = 0.0;

        const std::array<int, 6> &nbrs = neighbors[site];

        // find the total energy of a SINGLE site between all 
        // of its neighbors
        for (size_t i = 0; i < 6; i++) {
            energy += neighborEnergy(current, lattice[nbrs[i]]);
        }

        return energy;
    }

    // Calculates the total energy of a configuration
    double totalEnergy() {
        double total = 0.0;

        // iterates through whole lattice
        for (size_t i = 0; i < numSites; i++) {
            total += siteEnergy(i, lattice[i]);
        }

        // NOTE HERE:
        // divide by two because each interaction is double counted when
        // iterating over every neighbor for every site
        return total * 0.5;
    }

    // Calculates the average energy of a molecule in the configuration
    double avgEnergy() {
        return totalEnergy() / static_cast<double>(size * size * size);
    }

};

#endif