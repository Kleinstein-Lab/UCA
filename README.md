# UCA

This repository contains code and analysis pipelines for the paper 'Highly scalable phylogenetic estimation of paired chain unmutated ancestral B cells'.

Please cite [](). Data used was previously published. Simulated data is [publicly available on zenodo](https://doi.org/10.5281/zenodo.25060894).

For questions or comments, contact the Kleinstein Lab at Yale University or open an issue on GitHub.

UCAMP is implemented in the R package [Dowser](https://dowser.readthedocs.io), part of the Immcantation framework.

## Simulations (`simulations/`)

Scripts associated with non-VRC01-like simulations are found in this folder. This includes scripts to run UCAMP on various simulated datasets as well as how we ran Linearham. Further within the speed_testing folder are scripts that recorded how long various methods took.

## HIV (`HIV/`)

Scripts for the HIV datasets (VRC01 and PC64) and the simulated VRC01-like dataset, including the scripts used to run UCAMP and Linearham on each of them.

## Convergence (`convergence/`)

Scripts associated with identifying the convergence clusters, obtaining UCAs, and finding shared mutations related to the convergence portion of the manuscript can be found here.

## Figures (`figures/`)

All scripts that were used to create various figures in the manuscript are found here.
