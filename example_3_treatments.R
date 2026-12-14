library(igraph)

# Load the three-treatment algorithm
source("optimal_design_t=3.R")

# Create a 20-node ring network
g = make_ring(20)
edges_num = as_edgelist(g, names = FALSE)

# Run the algorithm with five random initializations
set.seed(12)
result = best_design(g, edges_num, R = 5)

# Display the results
print(result)