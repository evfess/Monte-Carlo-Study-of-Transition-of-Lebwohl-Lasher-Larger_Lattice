# Soft-Matter-Project
### Nematic-Liquid-Crystal Order - A Monte Carlo Calculation

* __Data Analysis__: in `dataAnalysis.ipynb`, raw data is in the folder `data`. 
* __Lattice Runs__: in `main.cpp`, called in the data analysis section to record data. There are two main experiments:
    1. Sweep command: pass no arguments into ./LatticeSim
    2. Transition Temp Runs command: pass `./LatticeSim r 200000` for my results, but really only need around 20000 data points to get general shape of histograms: quickest command: `./LatticeSim r 20000`.
    _These are both called in Jupyter notebook `dataAnalysis.ipynb`, if examples needed_
* __Source Code__: All code is header only, in the `include` folder:
    * `lattice.hpp` holds the molecules in the cubic lattice, equilibrates, and calculates energies and order
    * `molecule.hpp` defines what a molecule is and its properties (just direction vector)
    * `vec3.hpp` is a general vector struct
    * `latticeLib.hpp` is the library of all the source code in this file
    * `xoshiro256pp.hpp` is an extremely efficient random number generator, cited in references
    * `depends.hpp` is the dependencies list
    * `constants.hpp` defines a few constants
    * `angle.hpp` & `vec4.hpp` are unused, but were originally for the director of the molecule
* __Figures__ are output to the folder figures.

#### Note: if you run the ipynb file `dataAnalysis.ipynb` it will likely overwrite any data saved from my trials, unless you change the naming scheme or save my trials somewhere else. 


