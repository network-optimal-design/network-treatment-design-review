library(igraph)


#------------- Optimality Criterian Tau with m=3-----------------------#
# Function to compute criterion
X = function(t, g, edges_num)
{
  #t = sample(1:3, n, replace = TRUE) 
  V(g)$treatment = t
  
  # Count the nodes for each treatment
  n_i = table((factor(t, levels = c(1,2,3))))
  
  # Extract counts of treatment 1, treatment 2 and treatment 3
  n1 = n_i["1"]
  n2 = n_i["2"]
  n3 = n_i["3"]
  I_1 = prod(n_i)
  
  L_i1 = V(g)[edges_num[, 1]]$treatment
  L_i2 = V(g)[edges_num[, 2]]$treatment 
  
  edge_treatments = t(apply(cbind(L_i1, L_i2), 1, sort))
  
  
  L_ij = table(factor(edge_treatments[, 1], levels = c(1, 2, 3)),
               factor(edge_treatments[, 2], levels = c(1, 2, 3)))
  
  L_ij = as.matrix(L_ij)
  
  m = 3  # Number of treatments
  I_2=0
  term1=0
  term2=0
  theta=10^(-6)
  for (k in 1:m)
  {
    nk = choose(n_i[k], 2)
    
    if (L_ij[k, k] > 0 && nk > 0)
    {
      p_kk = exp(1 + theta * L_ij[k, k]) / (1 + exp(1 + theta * L_ij[k, k]))^2
      
      if (is.finite(p_kk))
      {
        term1 = term1 + nk * L_ij[k, k]^2 * p_kk
      }
    }
  }
  
  for (i in 1:(m - 1))
  {
    for (j in (i + 1):m)
    {
      if (L_ij[i, j] > 0)
      {
        p_ij = exp(theta * L_ij[i, j]) / (1 + exp(theta * L_ij[i, j]))^2
        
        if (is.finite(p_ij))
        {
          term2 = term2 + n_i[i] * n_i[j] * L_ij[i, j]^2 * p_ij
        }
      }
    }
  }
  
  I_2 = term1 + term2
  
  if (!is.finite(I_2))
  {
    return(NA)
  }
  return(I_1 * I_2)
}


#------------------------------------------------------------------------------#
#Step03
optimize_treatment = function(t, g, edges_num)
{
  best_t = t  # Store the best treatment assignment
  best_criterion = X(best_t, g, edges_num)  # Compute initial criterion
  improvement = FALSE  # Track if an improvement is found in this pass
  
  #Perform one pass through the nodes
  for (j in 1:vcount(g)) 
  {  # Iterate over each node
    original_t = best_t[j]  # Store current treatment of node j
    
    # Select a new treatment randomly (different from current one)
    new_t = sample(setdiff(1:3, original_t), 1)
    
    # Apply the new treatment temporarily
    temp_t = best_t  # Copy current assignment
    temp_t[j] = new_t # Swap treatment
    
    # Compute the new criterion
    new_criterion = X(temp_t, g, edges_num)
    
    # Accept or reject the change based on the criterion value
    if (!is.na(new_criterion) && new_criterion > best_criterion)
    { # If < undo the change
      best_t = temp_t  # Accept new assignment
      best_criterion = new_criterion
      improvement = TRUE  # Mark that an improvement occurred
    }
    # If the new criterion is worse, keep original_treatment
  }
  
  
  # Compute final treatment counts
  treatment_counts = table(best_t)
  
  # Return best criterion value and treatment assignment
  return(list(best_treatment = best_t, 
              best_criterion = best_criterion, 
              treatment_counts = treatment_counts,
              improvement = improvement))
}


#-----------Step 04-------------------------
final_criterion = function(t, g, edges_num)
{
  # Initial
  result = optimize_treatment(t, g, edges_num)
  best_t = result$best_treatment
  best_criterion = result$best_criterion
  improvement = TRUE  
  
  while (improvement) 
  {
    improvement = FALSE  
    
    for (j in 1:vcount(g)) 
    {  
      # Iterate over each node
      original_t = best_t[j]  # Store current treatment of node j
      
      # All possible treatments except the one already assigned to this node
      remaining_treatments = setdiff(1:3, original_t)
      
      # We need to check the remaining treatments for this node
      for (new_t in remaining_treatments)
      {  # Check all remaining swaps
        temp_t = best_t  # current assignment
        temp_t[j] = new_t  # Swap treatment
        
        # Compute the new criterion
        new_criterion = X(temp_t, g, edges_num)  
        
        if (!is.na(new_criterion) && new_criterion > best_criterion)
        {
          best_t = temp_t  # Accept new assignment
          best_criterion = new_criterion
          improvement = TRUE  # Mark improvement
        }
      }
    }
  }
  
  # Compute final treatment counts
  treatment_counts = table(factor(best_t, levels = c(1, 2, 3)))
  
  
  return(list(best_treatment = best_t, 
              best_criterion = best_criterion, 
              treatment_counts=treatment_counts))
}

#-----------Step 05-------------------------

best_design = function(g, edges_num, R = 20) 
{
  best_overall_treatment = NULL
  best_overall_criterion = -Inf  # maximization
  
  results = list()  # List to store results for each run
  
  for (i in 1:R)
  {
    # Generate a random initial treatment assignment
    repeat {
      t = sample(1:3, vcount(g), replace = TRUE)
      if (length(unique(t)) == 3) break
    }
    # Optimize the treatment assignment
    final = final_criterion(t, g, edges_num)
    
    # Check if the new result is better than the best found so far
    if (final$best_criterion > best_overall_criterion)
    {  
      best_overall_treatment = final$best_treatment
      best_overall_criterion = final$best_criterion
    }
    
    # Store results for this run
    results[[i]] = list(run = i,
                        best_treatment = final$best_treatment,
                        best_criterion = final$best_criterion,
                        treatment_counts = final$treatment_counts)
    
    print(i)  
  }
  # Get treatment counts
  treatment_counts = table(best_overall_treatment)
  
  # Return the best design found
  return(list(
    all_runs = results,
    best_treatment = best_overall_treatment,
    best_criterion = best_overall_criterion,
    treatment_counts = treatment_counts))
}
