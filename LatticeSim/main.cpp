#include "include/latticeLib.hpp"

constexpr size_t STEP_SIZE = 4000;
constexpr double EQ_TEMP = 0.889;

static std::random_device rd;

void printParams(Lattice* lattice);
void collectData(Lattice* current, double initial, double final, double interval, size_t eq, std::string orderedness="ordered");
void recordMultiple(Lattice* current, size_t eq, size_t num);

int main(int argc, char* argv[]) {
    if (argc == 4 && std::string(argv[1]) == "r") {
        Lattice atEq{20, 1.0 / std::stod(argv[3])};
        recordMultiple(&atEq, STEP_SIZE, std::stoi(argv[2]));

    } else {
        Lattice nearEq{20, 0.1};
        Lattice farEq{10, 0.1};
        Lattice* current;
        
        // Data Collection:  initial  final  interval   configurations
        current = &nearEq;
        collectData(current,    0.1,    0.8,    0.1,    8000);
        collectData(current,   0.85,   0.96,   0.01,    9000, "mixed");
        collectData(current,   0.88,   0.90,   0.001,    9000, "mixed");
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
            localOrdered.calcDirectorAndOrderParameters();

            Lattice localDisordered{lattice_size, t};
            localDisordered.init(t, "disordered");
            localDisordered.equilibrate(eq);
            localDisordered.calcDirectorAndOrderParameters();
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
            localLattice.calcDirectorAndOrderParameters();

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

    #pragma omp parallel
    {
        Lattice localOrdered{lattice_size, temp};
        localOrdered.init(temp, "ordered");
        localOrdered.equilibrate(9000);

        Lattice localDisordered{lattice_size, temp};
        localDisordered.init(temp, "disordered");
        localDisordered.equilibrate(9000);

        #pragma omp for schedule(static)
        for (size_t i = 0; i < num / 2; i++) {
            localOrdered.equilibrate(step_size);
            localOrdered.calcDirectorAndOrderParameters();

            localDisordered.equilibrate(step_size);
            localDisordered.calcDirectorAndOrderParameters();

            #pragma omp critical
            {
                printParams(&localOrdered);
                printParams(&localDisordered);
            }
        }
    }
}

void printParams(Lattice* lattice) {
    std::cout << (1.0/lattice->temperature) << ", " << lattice->avgEnergy() << ", " << lattice->order << "\n";
}