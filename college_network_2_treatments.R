library(igraph)

# Load the college housing network
set.seed(0)

# Download g.housing.201909.S19.gml from:
# https://github.com/GreggHartvigsen/Network-epidemic-model-college-campus
# Place the downloaded file in the working directory.

g1 = read_graph("g.housing.201909.S19.gml", format = "gml")
N = vcount(g1)


# Initialize the subgraph by randomly selecting 300 nodes
# from the 1,000 highest-degree nodes
deg = degree(g1)
top1000 = order(deg, decreasing = TRUE)[1:1000]

sample_nodes = sample(top1000, 300)
best_edges = ecount(induced_subgraph(g1, sample_nodes))
best_edges


# Iteratively increase the number of edges in the induced subgraph
for (i in 1:10000)
{
  out = sample(sample_nodes, 1)
  newnode = sample(setdiff(1:N, sample_nodes), 1)
  
  candidate = c(setdiff(sample_nodes, out), newnode)
  new_edges = ecount(induced_subgraph(g1, candidate))
  
  if (new_edges > best_edges)
  {
    sample_nodes = candidate
    best_edges = new_edges
    cat("Iter", i, ": edges =", best_edges, "\n")
  }
}

# Extract the final subgraph and remove isolated nodes
g_sub = induced_subgraph(g1, sample_nodes)
vcount(g_sub)
ecount(g_sub)

g = delete_vertices(g_sub, which(degree(g_sub) == 0))
print(vcount(g))
print(ecount(g))

n = vcount(g)


L = layout_with_dh(g)
edges_num = as_edgelist(g, names = FALSE)

# Visualize the college network
plot(g, layout = L, vertex.size = 3, vertex.color ="darkblue",vertex.label = NA,
     edge.width = 0.4, edge.color = "darkgrey")


# Obtain the optimal treatment allocation for two treatments
source("optimal_design_t=2.R")

optim_result = best_design(g, edges_num, R = 20)
optim_t = optim_result$best_treatment

print(optim_result$best_criterion)
print(optim_result$treatment_counts)


# Visualize the optimal treatment allocation
treatment_colors = c("red", "green")
node_colors = treatment_colors[optim_t]

par(mfrow = c(1,1), mar = c(5.1,5,1.5,2.1))
plot(g,layout = L,
     vertex.size = 3,
     vertex.label = NA,
     edge.width = 0.4,
     edge.color = "grey",
     vertex.color = node_colors,
     main = " ")
