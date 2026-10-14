#include "include/latticeLib.hpp"

constexpr size_t STEP_SIZE = 500;
constexpr double EQ_TEMP = 0.89;

void printParams(Lattice* lattice);
void collectData(Lattice* current, double initial, double final, double interval, size_t eq);
void recordMultiple(Lattice* current, size_t eq, size_t num);

int main(int argc, char* argv[]) {
    if (argc == 3 && std::string(argv[1]) == "r") {
        Lattice atEq{20, 0.1};
        atEq.init(EQ_TEMP);
        atEq.equilibrate(9000);
        recordMultiple(&atEq, STEP_SIZE, std::stoi(argv[2]));

    } else {
        Lattice nearEq{20, 0.1};
        Lattice farEq{10, 0.1};
        Lattice* current;
        
        // Data Collection:  initial  final  interval   configurations
        current = &nearEq;
        collectData(current,    0.1,    0.8,    0.1,    8000);
        collectData(current,   0.85,   0.96,   0.01,    9000);
        collectData(current,    1.0,    2.0,    0.1,    8000);

        current = &farEq;
        collectData(current,    2.0,    4.0,    0.1,    2000);
        collectData(current,    4.0,   10.0,    2.0,    2000);
    }

    return 0;
}

void collectData(Lattice* current, double initial, double final, double interval, size_t eq) {
    // inv_t's correspond to beta epsilons
    for (double inv_t = initial; inv_t <= final; inv_t += interval) {
        double t = 1.0 / inv_t;
        current->init(t);
        current->equilibrate(eq);
        current->calcDirectorAndOrderParameters();
        printParams(current);
    }
}

void recordMultiple(Lattice* current, size_t step_size, size_t num) {
    for (size_t i = 0; i < num; i++) {
        current->equilibrate(step_size);
        current->calcDirectorAndOrderParameters();
        printParams(current);
    }
}

void printParams(Lattice* lattice) {
    std::cout << (1.0/lattice->temperature) << ", " << lattice->avgEnergy() << ", " << lattice->order << "\n";
}