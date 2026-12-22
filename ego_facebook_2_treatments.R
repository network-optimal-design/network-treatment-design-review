library(igraph)

# Load the ego-Facebook network

# Download facebook_combined.txt.gz from:
# https://snap.stanford.edu/data/ego-Facebook.html
# Place the downloaded file in the working directory.

# Read the edge list directly from the .gz file
edges = read.table(gzfile("facebook_combined.txt.gz"), header = FALSE)

# Build the graph
ego = graph_from_data_frame(edges, directed = FALSE)

# Randomly select 500 nodes from the original network
set.seed(123)
n_target = 500

sub.v = sample(V(ego), n_target)
g_sub = induced_subgraph(ego, sub.v)


# Extract the largest connected component
comp = components(g_sub, mode = "weak")
biggest_cluster_id = which.max(comp$csize)
vert_ids = V(g_sub)[comp$membership == biggest_cluster_id]

g = induced_subgraph(g_sub, vert_ids)

print(vcount(g))
print(ecount(g))
n = vcount(g)


L = layout_with_fr(g)
edges_num = as_edgelist(g, names = FALSE)


# Visualize the ego-Facebook network
plot(
  g,
  layout = L,
  vertex.size = 2,
  vertex.label = NA,
  main = " ",
  vertex.color = "darkblue",
  edge.color = "darkgrey"
)


# Obtain the optimal treatment allocation for two treatments
source("optimal_design_t=2.R")

set.seed(123)

optim_result = best_design(g, edges_num, R = 20)
optim_t = optim_result$best_treatment

print(optim_result$best_criterion)
print(optim_result$treatment_counts)

# Visualize the optimal treatment allocation
treatment_colors = c("red", "green")
node_colors = treatment_colors[optim_t]

plot(g, layout = L,
     vertex.size = 2,
     vertex.label = NA,
     edge.width = 0.4,
     edge.color = "grey",
     vertex.color = node_colors)