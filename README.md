# Chrom3D
![3D_genome_structure](https://user-images.githubusercontent.com/5373069/97425675-b6af9c80-1912-11eb-8a94-d5550560d949.png)

Chrom3D is a computational framework for efficient reconstruction of 3D genome structures using chromosome contact data (Hi-C, TCC and 5C data) and optionally lamin ChIP-seq data.

**Contents**
- [Installation instructions](#installation-instructions)
  - [Dependencies](#dependencies)
  - [Software for visualization of final structures](#software-for-visualization-of-final-structures)
  - [Installation](#installation)
  - [Reproducibility of results](#reproducibility-of-results)
  - [Test the installation](#test-the-installation)
- [Getting started with a toy example](#getting-started-with-a-toy-example)
- [Preparing input for your own data](#preparing-input-for-your-own-data)
- [Parameter information](#parameter-information)
  - [The random moves](#the-random-moves)
  - [Temperature parameter and cooling rate](#temperature-parameter-and-cooling-rate)
- [Publications](#publications)

## Installation instructions
Chrom3D is tested on macOS & Linux. If you try to install it under Windows, please send us a few words on how it went.  


### Dependencies
Chrom3D only needs a C++ compiler that supports C++11 (for example g++ 4.8.1 or newer, or clang++ 3.3 or newer). It no longer depends on the boost library.

On macOS, the compiler comes with the Xcode Command Line Tools (`xcode-select --install`). On Ubuntu: `sudo apt-get install g++ make`.


### Software for visualization of final structures
The final structures from Chrom3D are saved in "cmm" format that can be visualized in ChimeraX (https://www.rbvi.ucsf.edu/chimerax/). R programming language (https://www.r-project.org/) can also be used to visualize the structures and perform statistical calculations, but this requires customized code.  


### Installation
Download Chrom3D source package here:
https://github.com/Chrom3D/Chrom3D/releases/tag/v1.0.3

Enter Chrom3D directory and compile the program by typing `make` in the terminal. This uses the default C++ compiler (`c++` or `g++`); another compiler can be chosen with, e.g., `make CXX=clang++`. By default, the Makefile compiles with the newest C++ standard your compiler supports (the code itself is C++11); choose one yourself with, e.g., `make CXXSTD=-std=c++11`. Other compiler options can be given in `CXXFLAGS` (default: `-O3`).

The resulting Chrom3D binary should then be created for you in this folder. If you want `Chrom3D` available in your path, you can move the binary to somewhere available in your `$PATH`, for example `~/bin/`.

Errors?  Please report them under [Issues](https://github.com/Chrom3D/Chrom3D/issues)

### Reproducibility of results
Chrom3D is written to give the same results for the same input, options and seed regardless of which compiler is used. To this end, the Makefile always compiles with `-ffp-contract=off`, which stops the compiler from merging multiplications and additions into fused multiply-add instructions on its own (compilers do this differently, depending on the processor and optimization level). On 64-bit ARM processors (e.g., Apple Silicon), Chrom3D uses fused multiply-add explicitly in some calculations, as the earlier versions did there.

The code that replaces boost (used up to v1.0.2) is written to follow the calculations of the earlier versions.

If you compile Chrom3D without the Makefile, keep the option `-ffp-contract=off`, otherwise the results can depend on the compiler.

Results can differ between operating systems and processor types, for example because their math libraries compute functions like `sin` and `exp` slightly differently, and because fused multiply-add is used on 64-bit ARM processors but not on x86-64.


### Test the installation
To make sure that Chrom3D is working properly on your machine:

`./Chrom3D --version`

The output should be as follows:

`./Chrom3D  version: 1.0.3`


## Getting started with a toy example
* As input file, we will use the toy-global-example.gtrack file found in Chrom3D/test_files directory consisting of 2x2 (diploid cell) chromosomes with information on pairwise chromosomal interactions and interactions with lamin B proteins

* To reconstruct this toy-genome, run the following command (explanation below):

`./Chrom3D -o ./test_files/toy-global-example.cmm -r 3.0 -n 50000 -l 5000 --nucleus ./test_files/toy-global-example.gtrack`

> `-o ./test_files/toy-global-example.cmm` gives instructions to save the final output structure in cmm format in Chrom3D/test_files directory. The radius of the nucleus (3.0 µm) is set using `-r 3.0`. Using `--nucleus`, the model will be constrained within the nucleus. The `-n 50000` parameter sets the number of iterations, and `-l 5000` specifies that logging information should be output every 5000 iterations. The input file is specified using "./test_files/toy-global-example.gtrack".

* The output from this command should look like this:


```
# chromosomes: 4
# beads: 400
# interactions: 270
# interactions with given weight: 0
# non-bounded interactions with given distance: 0
# upper-bounded interactions with given distance: 0
# lower-bounded interactions with given distance: 0
# periphery beads: 120
# periphery beads (with weights): 0
# center beads: 280
# center beads (with weights): 0

```

* Use ChimeraX to visualize the final structure:

`<chimerax_install_dir>/bin/chimerax ./test_files/toy-global-example.cmm`


* A tip: To visualize the transparent nuclear boundary in ChimeraX, type the following commands in the command line at the bottom of the ChimeraX window (the structure is model #1, and the sphere becomes model #2):

```
shape sphere center 0,0,0 radius 3.0 color #FFE4B5
transparency #2 70
```

The first command draws a sphere with the nuclear radius given by `-r`, and the second makes it 70% transparent so the beads inside stay visible. If you used a different radius, change `radius 3.0` to match.

![ToyGenomeModel](https://user-images.githubusercontent.com/5373069/97431004-f928a780-1919-11eb-9612-893ea38eed82.png)

Note: The output structure may differ slightly between operating systems and processor types (see "Reproducibility of results" above).

## Preparing input for your own data
The example above uses a ready-made toy `.gtrack` file. To build input files for real data (Hi-C and, optionally, lamin ChIP-seq/LAD data), see:

* **[INC-tutorial](https://github.com/Chrom3D/INC-tutorial)**: a step-by-step guide from raw Hi-C reads to a visualized 3D genome model, using human chromosome 18 as an example. It uses HiC-Pro, Armatus and Chrom3D, and the final structures are visualized in ChimeraX. A full-genome version is available in [INC-tutorial-fullgenome](https://github.com/Chrom3D/INC-tutorial-fullgenome).
* **[preprocess_scripts](https://github.com/Chrom3D/preprocess_scripts)**: helper scripts used to create Chrom3D input from Hi-C data and LADs, such as scripts for making `.gtrack` files, calling significant interactions (NCHG), and adding inter-chromosomal beads.
* The full protocol is in the Nature Protocols paper (see [Publications](#publications)).

## Parameter information

### The random moves

The chromosome/bead moves used by Chrom3D are illustrated below:
![ChromosomeMoves](https://user-images.githubusercontent.com/5373069/97425707-bf07d780-1912-11eb-8234-24574c8bf42d.png)

### Temperature parameter and cooling rate
The default value of temperature T parameter is 1 and cooling rate c is 0. This means that the default optimization is based on Metropolis-Hastings algorithm since T does not influence the acceptance probability of the “bad” move. The default setting is optimal for full-genome optimization and other complex systems. If you wish to use a [simulated annealing](https://en.wikipedia.org/wiki/Simulated_annealing) approach, you need to set the value of the cooling rate c between 0 and 1. The temperature T parameter will decrease gradually during the simulation with the slope determined by c (Tnew = Tprevious*(1-c) for each accepted move). The idea behind cooling down the temperature during optimization is to speed up the convergence at the end of the simulation. It is, however, difficult to determine which cooling rate is appropriate to use, and we recommend trying out different values. The rate will be dependent on the total number of iterations you wish to run during simulation and how quickly you wish to narrow down the search. A simulated annealing approach usually works best in simple systems consisting of one or a few chromosomes. We recommend a smooth decrease of T, obtained by setting the cooling rate to c=5/n, where n is the total number of iterations.


## Publications
If you use Chrom3D in your work, please cite:

Paulsen, J., Sekelja, M., Oldenburg, A.R. et al. **Chrom3D: three-dimensional genome modeling from Hi-C and nuclear lamin-genome contacts**. *Genome Biology* 18, 21 (2017). [doi:10.1186/s13059-016-1146-2](https://doi.org/10.1186/s13059-016-1146-2)

A detailed protocol is described in:

Paulsen, J., Liyakat Ali, T. & Collas, P. **Computational 3D genome modeling using Chrom3D**. *Nature Protocols* 13, 1137–1152 (2018). [doi:10.1038/nprot.2018.009](https://doi.org/10.1038/nprot.2018.009)
