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

## Case Studies

The following scripts illustrate the application of the proposed optimal design algorithm to two real-world networks under a two-treatment setting.

### College Network

- Script: `college_network_2_treatments.R`
- Data source: [Hartvigsen (2021)](https://github.com/GreggHartvigsen/Network-epidemic-model-college-campus)
- Required file: `g.housing.201909.S19.gml`

### Ego-Facebook Network

- Script: `ego_facebook_2_treatments.R`
- Data source: [Stanford Network Analysis Project (SNAP)](https://snap.stanford.edu/data/ego-Facebook.html)
- Required file: `facebook_combined.txt.gz`

### Instructions

1. Download the corresponding dataset from its original source.
2. Place the downloaded file in the working directory containing
   the case study script and `optimal_design_t=2.R`.
3. Run the corresponding case study script.

Each script performs network preprocessing, applies the proposed optimization algorithm using 20 random initializations, and visualizes the network before and after treatment assignment.

The original datasets are not distributed with this repository and remain available from their respective sources. 


## causal Effect Estimation
`Causal_estimation.R`script estimates the TTE, ATE, and AIE under the proposed treatment assignment. The example uses Erdős–Rényi networks. The code can be adapted to other network structures by changing the network generation step.
