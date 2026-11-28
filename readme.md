# Simplified Resource Balance Analysis of V. natriegens

This repo contains the files and data necessary to reproduce the resource allocation analysis results of: **Multi-omic data fusion reveals the *in vivo* apparent enzyme turnover numbers of *Vibrio natriegens* at the genome-scale** by Wilken et al.

See the supplementary materials of the paper or [Kratochvíl et al., 2025, Oxford Bioinformatics](https://doi.org/10.1093/bioinformatics/btaf056) for a full mathematical description of the simplified resource balance analysis (sRBA) modeling framework used here.

The code uses the Julia language, please activate the environment and update the necessary packages by:
```julia
] activate .
] up
```
Restart Julia to use to ensure that you have a clean build.

The `data` directory contains all the raw data necessary to parameterize the models. The `code` directory contains all the scripts for the sRBA simulations. Below is a brief description of the main functionality of this repo. Note, to speed up the simulation we distribute the sRBA simulations between many different cores. To prevent issues on your local machine, change `number_processes` (line 2 in `code/vnat_simulation.jl` and `code/vnat_vs_ec_kinetics.kl`) to some number that makes sense on your machine.

## Prepare the models
First run the preparation script that configures and build the base models. Note, you will need to use an optimization tool to run the preparation steps, as well as the simulations. We prefer Mosek, because it is much more amenable to high performance computing applications. A [free academic license](https://www.mosek.com/products/academic-licenses/) can the acquired from their website.

```julia
include("code/prepare.jl")
```
If something goes wrong, just delete the directory `tmp` and run the above command to regenerate the models.

## Condition specific sRBA simulations of *V. natriegens*
To run simulations of *V. natriegens* using its condition dependent apparent
kinetics and compare these to its measured proteome and fluxome, run the script below.
```julia
include("code/vnat_simulation.jl")
```
The output of this code is stored in `out/vnat_simulation.csv`.

## Comparison of *V. natriegens* kapp kinetics vs. *E. coli* kmax kinetics
To run simulations of *V. natriegens* using either its condition dependent
apparent kinetics or the kmax values of *E. coli*, run the script below.
```julia
include("code/vnat_vs_ec_kinetics.jl")
```
The output of this code is stored in `out/vnat_vs_ec_kinetics.csv`.
