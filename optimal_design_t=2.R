library(igraph)

#-------------------- Optimality Criterion Tau with m=2 --------------------#
X = function(t, g, edges_num)
{ 
  # number of treatments
  m = 2  
  V(g)$treatment = t
  
  n_i = table(factor(t, levels = c(1, 2)))
  n1 = n_i["1"]
  n2 = n_i["2"]
  
  I_1 = prod(n_i)
  
  L_i1 = V(g)[edges_num[, 1]]$treatment
  L_i2 = V(g)[edges_num[, 2]]$treatment
  
  edge_treatments = t(apply(cbind(L_i1, L_i2), 1, sort))
  
  L_ij = table(
    factor(edge_treatments[, 1], levels = c(1, 2)),
    factor(edge_treatments[, 2], levels = c(1, 2))
  )
  L_ij = as.matrix(L_ij)
  
  term1 = 0
  term2 = 0
  theta = 10^(-6)
  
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
  
  if (L_ij[1, 2] == 0 || is.na(L_ij[1, 2]))
  {
    p_12 = 0
  } else {
    p_12 = exp(theta * L_ij[1, 2]) / (1 + exp(theta * L_ij[1, 2]))^2
  }
  
  if (is.finite(p_12))
  {
    term2 = n1 * n2 * L_ij[1, 2]^2 * p_12
  }
  
  I_2 = term1 + term2
  
  if (!is.finite(I_2))
  {
    return(NA)
  }
  
  return(I_1 * I_2)
}

#-------------------- Optimal Design --------------------#
optimize_treatment = function(t, g, edges_num)
{
  best_t = t
  
  #Compute X for the initial assignment
  best_val = X(best_t, g, edges_num)
  
  for (j in 1:vcount(g))
  {
    cand = best_t
    cand[j] = setdiff(1:2, best_t[j])
    val = X(cand, g, edges_num)
    
    if (!is.na(val) && val > best_val)
    {
      best_t = cand
      best_val = val
    }
  }
  
  list(best_treatment = best_t, best_criterion = best_val)
}

final_criterion = function(t, g, edges_num)
{
  res = optimize_treatment(t, g, edges_num)
  improved = TRUE
  
  #Repeat until a complete pass gives no improvement
  while (improved)
  {
    improved = FALSE
    
    for (j in 1:vcount(g))
    {
      cand = res$best_treatment
      
      #Change one node’s treatment and evaluate the candidate
      cand[j] = setdiff(1:2, cand[j])
      val = X(cand, g, edges_num)
      
      #Keep the change if it improves X
      if (!is.na(val) && val > res$best_criterion)
      {
        res$best_treatment = cand
        res$best_criterion = val
        improved = TRUE
      }
    }
  }
  
  list(
    best_treatment = res$best_treatment,
    best_criterion = res$best_criterion,
    treatment_counts = table(factor(res$best_treatment, levels = c(1, 2)))
  )
}

best_design = function(g, edge_num, R = 20)
{
  best_overall_treatment = NULL
  best_overall_criterion = -Inf
  results = list()
  
  for (i in 1:R)
  {
    #Generate an initial random assignment for each r= 1,...,R
    repeat {
      t0 = sample(1:2, vcount(g), replace = TRUE)
      if (length(unique(t0)) == 2) break
    }
    final = final_criterion(t0, g, edge_num)
    
    if (!is.na(final$best_criterion) && final$best_criterion > best_overall_criterion)
    {
      best_overall_treatment = final$best_treatment
      best_overall_criterion = final$best_criterion
    }
    
    #Store the result from each initialization
    results[[i]] = list(
      run = i,
      best_treatment = final$best_treatment,
      best_criterion = final$best_criterion,
      treatment_counts = final$treatment_counts
    )
  }
  
  #Return the best result across the R initializations
  list(
    all_runs = results,
    best_treatment = best_overall_treatment,
    best_criterion = best_overall_criterion,
    treatment_counts = table(factor(best_overall_treatment, levels = c(1, 2)))
  )
}
