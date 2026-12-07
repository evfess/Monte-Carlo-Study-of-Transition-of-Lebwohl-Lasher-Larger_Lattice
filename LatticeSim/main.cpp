#include "include/latticeLib.hpp"
#include <omp.h>

constexpr size_t STEP_SIZE = 50;

static std::random_device rd;

void printParams(Lattice* lattice);
void collectData(Lattice* current, double initial, double final, double interval, size_t eq, std::string orderedness="ordered");
void recordMultiple(Lattice* current, size_t eq, size_t num);
void timeTrace(Lattice* current, size_t spacing, size_t total_sweeps);

int main(int argc, char* argv[]) {
    if (argc == 4 && std::string(argv[1]) == "r") {
        Lattice atEq{42, 1.0 / std::stod(argv[3])};
        recordMultiple(&atEq, STEP_SIZE, std::stoi(argv[2]));

    } else if (argc == 6 && std::string(argv[1]) == "t") {
        Lattice atEq{42, 0.1};
        atEq.init(1.0 / std::stod(argv[5]), argv[4]);
        timeTrace(&atEq, std::stoi(argv[2]), std::stoi(argv[3]));

    } else {
        Lattice nearEq{36, 0.1};
        Lattice farEq{42, 0.1};
        Lattice* current;
        
        // Data Collection:  initial  final  interval   configurations
        current = &nearEq;
        collectData(current,    0.1,    0.8,    0.1,    8000);
        collectData(current,   0.85,   0.96,   0.01,    50000, "mixed");
        collectData(current,   0.88,   0.90,   0.001,    50000, "mixed");
        collectData(current,    1.0,    2.0,    0.1,    8000);

        current = &farEq;
        collectData(current,    2.0,    4.0,    0.1,    2000);
        collectData(current,    4.0,   10.0,    2.0,    2000);
    }

    return 0;
}

void collectData(Lattice* current, double initial, double final, double interval, size_t eq, std::string orderedness) {

    int num_steps = static_cast<int>(std::floor((final - initial) / interval + 1e-9)) + 1;
    size_t lattice_size = current->size;

    #pragma omp parallel for schedule(dynamic)
    // inv_t's correspond to beta epsilons
    for (size_t i = 0; i < num_steps; i++) {
        double inv_t = initial + i * interval;
        double t = 1.0 / inv_t;

        if (orderedness == "mixed") {
            // Each thread constructs its own lattice
            // One ordered and one disordered
            Lattice localOrdered{lattice_size, t};
            localOrdered.init(t, "ordered");
            localOrdered.equilibrate(eq);
            localOrdered.calcOrder();

            Lattice localDisordered{lattice_size, t};
            localDisordered.init(t, "disordered");
            localDisordered.equilibrate(eq);
            localDisordered.calcOrder();
            // prevent thread from output jumbling
            #pragma omp critical
            {
                printParams(&localOrdered);
                printParams(&localDisordered);
            }
        }
        else {
            Lattice localLattice{lattice_size, t};
            localLattice.init(t, orderedness);
            localLattice.equilibrate(eq);
            localLattice.calcOrder();

            // prevent thread from output jumbling
            #pragma omp critical
            {
                printParams(&localLattice);
            }
        }
    }
}

void recordMultiple(Lattice* current, size_t step_size, size_t num) {
    size_t lattice_size = current->size;
    double temp = current->temperature;

    std::array<std::string, 2> startStates = {"ordered", "disordered"};

    for (const std::string state : startStates) {
        Lattice localLattice{lattice_size, temp};
        localLattice.init(temp, state);

        localLattice.equilibrateParallel(50000);

        for (size_t i = 0; i < num / 2; i++) {
            localLattice.equilibrateParallel(step_size);
            localLattice.calcOrder();

            printParams(&localLattice);
        }

    }

}

void printParams(Lattice* lattice) {
    std::cout << (1.0/lattice->temperature) << ", " << lattice->avgEnergy() << ", " << lattice->order << "\n";
}

/*
    Write new method that records the order parameter as a function of sweep number
    This will show wheter it is equilibrated and flipping between the two states:
    disordered and ordered. 

    Do this for both a disordered and ordered start to see when the system forgets
    its starting configuration.
*/

void timeTrace(Lattice* current, size_t spacing, size_t total_sweeps) {
    size_t num_eq = total_sweeps / spacing;

    for (size_t i = 0; i <= num_eq; i++) {
        double acceptance = current->equilibrateParallel(spacing);
        current->calcOrder();
    
        std::cout << (i * spacing) << ", " << current->order << ", " << acceptance << '\n';
    }

}

/*


    We also want to write a new convergence test. ONce we have the data of wheter the
    lattice is flipping between the states, we need to write a check to see when we
    need to start recording the markov chain. This happens when |<E>_ordered - <E>_disordered|
    is less than some tolerance. This will ensure that the system has forgotten its 
    starting state and reached 'equilibrium'.

    At the transition period, this may not happen for millions of sweeps so cap it at ~100k.


    
*/