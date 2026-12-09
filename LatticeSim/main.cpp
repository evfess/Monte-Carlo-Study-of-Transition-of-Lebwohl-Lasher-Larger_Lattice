#include "include/latticeLib.hpp"
#include <omp.h>

constexpr size_t STEP_SIZE = 100;

static std::random_device rd;

void printParams(Lattice* lattice);
void collectData(Lattice* current, double initial, double final, double interval, size_t eq, std::string orderedness="ordered");
void recordMultiple(Lattice* current, size_t eq, size_t num);
void timeTrace(Lattice* current, size_t spacing, size_t total_sweeps);

// main method called from dataAnalysis.ipynb
int main(int argc, char* argv[]) {
    // For recording Multiple values on one lattice
    // specifically for histograms
    if (argc == 4 && std::string(argv[1]) == "r") {
        Lattice atEq{42, 1.0 / std::stod(argv[3])};
        recordMultiple(&atEq, STEP_SIZE, std::stoi(argv[2]));

    } 
    // A time trace, wasnt used in actual experiment
    // just for sanity checks
    else if (argc == 6 && std::string(argv[1]) == "t") {
        Lattice atEq{42, 0.1};
        atEq.init(1.0 / std::stod(argv[5]), argv[4]);
        timeTrace(&atEq, std::stoi(argv[2]), std::stoi(argv[3]));

    } 
    // Sweep trials!
    else {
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

// collects the data in the interval with specified step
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

// for histograms, records all at the same temperature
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

// prints the parameters (usually to a csv file, 
// but designated in dataAnalysis.ipynb)
void printParams(Lattice* lattice) {
    std::cout << (1.0/lattice->temperature) << ", " << lattice->avgEnergy() << ", " << lattice->order << "\n";
}


// Keeps track of the parameters of a single lattice 
// over time (equilibrations)
void timeTrace(Lattice* current, size_t spacing, size_t total_sweeps) {
    size_t num_eq = total_sweeps / spacing;

    for (size_t i = 0; i <= num_eq; i++) {
        double acceptance = current->equilibrateParallel(spacing);
        current->calcOrder();
    
        std::cout << (i * spacing) << ", " << current->order << ", " << acceptance << '\n';
    }

}