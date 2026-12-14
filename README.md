# Optimal Treatment Assignment for Network Experiments
This repository provides an R implementation of a treatment assignment algorithm for experiments on undirected networks.

The algorithm evaluates the proposed optimality criterion and uses a local exchange search with multiple random initializations to find a treatment assignment.

## Requirements
- R
- The `igraph` package

## Current implementation
The repository includes implementations for two and three treatments. The two-treatment implementation uses labels 1 and 2, and the three-treatment implementation uses labels 1, 2, and 3. Both evaluate the criterion with theta = 10^(-6).

- optimal_design_t=2.R — two treatments
- optimal_design_t=3.R — three treatments

Example scripts for two and three treatments are provided in example_2_treatments.R and example_3_treatments.R, respectively.
