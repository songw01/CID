## Original functions from scripts_wms (verbatim), for regression tests.
## R_functions.v5.R: count.normalized; R_functions.v5_optimized.R: exact.normalized.
legacy_v5 <- new.env(); legacy_opt <- new.env()
local({
melt <- reshape2::melt
calculate.dx_contrib <- function(vec,dx,screen.low = T,dthresh = 0.05)
{
  contrib = dx - sapply(1:length(vec),function(ii,x) log2(sum(x[-ii])),x = vec)
  
  # check with dominant terms
  if (screen.low)
  {
    ii = order(vec,decreasing = T)
    vec.sort = vec[ii]
    dx.estim = log2(cumsum(vec.sort)) + (sum(vec.sort) - cumsum(vec.sort))/sum(vec.sort)
    dx.error = (dx - dx.estim)/dx
    valid.idx = ii[which(abs(dx.error) > dthresh)]
    
    # quantify proportion to valid cell types only
    contrib.prop = rep(0,length(vec));names(contrib.prop) = names(vec)
    contrib.prop[valid.idx] = contrib[valid.idx]/sum(contrib[valid.idx])
    
  }else{
    contrib.prop = contrib/sum(contrib)
    names(contrib.prop) = names(vec)
  }
  
  # remove eta
  if (any(names(contrib.prop) == "eta")) {
    contrib.prop = contrib.prop[-which(names(contrib.prop) == "eta")]
    contrib.prop = contrib.prop/sum(contrib.prop)
  }
  
  return(contrib.prop)
}

calculate.dx_weights.gene <- function(bv.j,dv.j,screen.low = F,dthresh = 0.05,prior.count = 2)
{
  
  # get mu and delta from bulk expression per gene
  mu.j =  mean(bv.j,na.rm = T)
  delta = bv.j - mu.j # deviation from mu across the samples
  trans.mu.j = 2^mu.j # transformed mu value for exponential scale
  
  # calculate cell type specific difference from mu per gene 
  
  dv.jj = cbind(dv.j,prior.count) # add in the prior count for completeness
  colnames(dv.jj)[ncol(dv.jj)] = "eta"
  scaled.dv.j = dv.jj/trans.mu.j # scale by transformed mu
  rm(dv.jj)
  
  # quantify contributions from each term
  contrib.prop.mat = matrix(0,nrow = nrow(dv.j),ncol = ncol(dv.j));
  rownames(contrib.prop.mat) = rownames(dv.j);colnames(contrib.prop.mat) = colnames(dv.j)
  for (ii in 1:nrow(scaled.dv.j))
  {
    contrib.prop.mat[ii,] = calculate.dx_contrib(vec = scaled.dv.j[ii,],dx = delta[ii],screen.low = screen.low,dthresh = dthresh)
  }
  
  return(contrib.prop.mat)
}

# FUNCTION 6: Optimized calculate_cid.per.pair_v3
# KEY OPTIMIZATIONS:
# - Vectorized operations where possible
# - Efficient matrix multiplications
# - Pre-computed values for permutation loop
calculate_cid.per.pair_v3 <- function(g1.id, g2.id,
                                      g1.bulk, g2.bulk,
                                      g1.deconv, g2.deconv,
                                      method = c("count.normalized", "exact.normalized"),
                                      prior.count = 2,
                                      screen.low = FALSE, dthresh = 0.05,
                                      ns.min = 5,
                                      nperm = 100, seed = 1234)
{
  genes = c(g1.id, g2.id)
  
  # Check bulk consistency
  if (length(g1.bulk) != length(g2.bulk)) stop("Bulk expressions from the genes don't match in length.")
  if (any(names(g1.bulk) != names(g2.bulk))) stop("Bulk expressions from the genes don't match in sample names.")
  
  # Check deconvoluted expression consistency
  if (any(colnames(g1.deconv) != colnames(g2.deconv))) stop("Deconvolved gene expressions don't match in celltype names")
  if (any(rownames(g1.deconv) != rownames(g2.deconv))) stop("Deconvolved gene expressions don't match in sample names")
  if (any(rownames(g1.deconv) != names(g1.bulk))) stop("Bulk and deconvolved samples do not match.")
  
  # Screen for samples with no expressions
  ii = (rowSums(g1.deconv) < 1E-320) | (rowSums(g2.deconv) < 1E-320)
  
  df = NULL
  
  if (sum(!ii,na.rm = T) >= ns.min)
  {
  
    if (any(ii)) {
      g1.bulk = g1.bulk[!ii]
      g2.bulk = g2.bulk[!ii]
      g1.deconv = rbind(g1.deconv[!ii, ])
      g2.deconv = rbind(g2.deconv[!ii, ])
    }
    
    # Get params
    ns = length(g1.bulk)
    nct = ncol(g1.deconv)
    ct.names = colnames(g1.deconv)
    
    # Get total variance
    var.tot = c(var(g1.bulk, na.rm = TRUE), var(g2.bulk, na.rm = TRUE))
    cor.tot = cor(x = g1.bulk, y = g2.bulk)
    cov.tot = cov(x = g1.bulk, y = g2.bulk)
    
    # Extract bulk centered expressions
    bm = rbind(g1.bulk, g2.bulk)
    rownames(bm) = genes
    bulk.centered = t(apply(bm, 1, function(x) x - mean(x, na.rm = TRUE)))
    
    # Normalize deconvoluted expressions
    if (method[1] == "count.normalized") {
      g1.sums = rowSums(g1.deconv, na.rm = TRUE)
      g2.sums = rowSums(g2.deconv, na.rm = TRUE)
      g1.deconv.norm = g1.deconv / g1.sums
      g2.deconv.norm = g2.deconv / g2.sums
    } else if (method[1] == "exact.normalized") {
      g1.deconv.norm = t(calculate.dx_weights.gene(bv.j = g1.bulk, dv.j = g1.deconv, 
                                                    screen.low = screen.low, dthresh = dthresh, 
                                                    prior.count = prior.count))
      g2.deconv.norm = t(calculate.dx_weights.gene(bv.j = g2.bulk, dv.j = g2.deconv, 
                                                    screen.low = screen.low, dthresh = dthresh, 
                                                    prior.count = prior.count))
    }
    
    # Get fractionated dx
    mlst = list(t(sweep(g1.deconv.norm, MARGIN = 2, bulk.centered[1, ], FUN = "*")),
                t(sweep(g2.deconv.norm, MARGIN = 2, bulk.centered[2, ], FUN = "*")))
    
    # Calculate true covariance fractions
    covm = (t(mlst[[1]]) %*% mlst[[2]]) / (ns - 1)
    covm.decon = covm / sqrt(var.tot[1] * var.tot[2])
    
    df = melt(covm)
    colnames(df) = c("celltype.1", "celltype.2", "ct.cov")
    df = data.frame(gene.1 = rep(g1.id, nrow(df)), 
                    gene.2 = rep(g2.id, nrow(df)), df)
    
    df$ct.cor = melt(covm.decon)[[3]]
    df$tot.cov = cov.tot
    df$tot.cor = cor.tot[1]
    
    # Shuffle samples to test significant fractions
    if (!is.null(nperm)) {
      set.seed(seed)
      norm.c = sqrt(var.tot[1] * var.tot[2])
      
      # Use replicate instead of lapply for cleaner code and potential speed improvement
      covm.r = replicate(nperm, {
        ii = sample(1:ns, ns)
        m = t(mlst[[1]]) %*% mlst[[2]][ii, ] / (ns - 1)
        mf = m / norm.c
        (abs(mf) > abs(covm.decon)) & (sign(mf) == sign(covm.decon))
      }, simplify = FALSE)
      
      pval = Reduce("+", covm.r) / nperm
      pval.df = melt(pval)
      df$p.value = pval.df[[3]]
      df$adj.p.value = p.adjust(df$p.value, "BH")
    }
    
    df = df[order(df$ct.cov, decreasing = TRUE), ]
  }
  return(df)
}
}, envir = legacy_opt)
local({
melt <- reshape2::melt
calculate.dx_contrib <- function(vec,dx,screen.low = T,dthresh = 0.05)
{
  contrib = dx - sapply(1:length(vec),function(ii,x) log2(sum(x[-ii])),x = vec)
  
  # check with dominant terms
  if (screen.low)
  {
    ii = order(vec,decreasing = T)
    vec.sort = vec[ii]
    dx.estim = log2(cumsum(vec.sort)) + (sum(vec.sort) - cumsum(vec.sort))/sum(vec.sort)
    dx.error = (dx - dx.estim)/dx
    valid.idx = ii[which(abs(dx.error) > dthresh)]
    
    # quantify proportion to valid cell types only
    contrib.prop = rep(0,length(vec));names(contrib.prop) = names(vec)
    contrib.prop[valid.idx] = contrib[valid.idx]/sum(contrib[valid.idx])
    
  }else{
    contrib.prop = contrib/sum(contrib)
    names(contrib.prop) = names(vec)
  }
  
  # remove eta
  if (any(names(contrib.prop) == "eta")) {
    contrib.prop = contrib.prop[-which(names(contrib.prop) == "eta")]
    contrib.prop = contrib.prop/sum(contrib.prop)
  }
  
  return(contrib.prop)
}
calculate.dx_weights.gene <- function(bv.j,dv.j,screen.low = F,dthresh = 0.05,prior.count = 2)
{
  
  # get mu and delta from bulk expression per gene
  mu.j =  mean(bv.j,na.rm = T)
  delta = bv.j - mu.j # deviation from mu across the samples
  trans.mu.j = 2^mu.j # transformed mu value for exponential scale
  
  # calculate cell type specific difference from mu per gene 
  
  dv.jj = cbind(dv.j,prior.count) # add in the prior count for completeness
  colnames(dv.jj)[ncol(dv.jj)] = "eta"
  scaled.dv.j = dv.jj/trans.mu.j # scale by transformed mu
  rm(dv.jj)
  
  # quantify contributions from each term
  contrib.prop.mat = matrix(0,nrow = nrow(dv.j),ncol = ncol(dv.j));
  rownames(contrib.prop.mat) = rownames(dv.j);colnames(contrib.prop.mat) = colnames(dv.j)
  for (ii in 1:nrow(scaled.dv.j))
  {
    contrib.prop.mat[ii,] = calculate.dx_contrib(vec = scaled.dv.j[ii,],dx = delta[ii],screen.low = screen.low,dthresh = dthresh)
  }
  
  return(contrib.prop.mat)
}
calculate_cid.per.pair_v3 <- function(g1.id,g2.id,
                                      g1.bulk,g2.bulk,
                                      g1.deconv,g2.deconv,
                                      method = c("count.normalized","exact.normalized"),
                                      prior.count = 2,
                                      screen.low = F,dthresh = 0.05,
                                      nperm = 100,seed = 1234)
{
  genes = c(g1.id,g2.id)
  
  ## check bulk consistency
  if (length(g1.bulk) != length(g2.bulk)) stop("Bulk expressions from the genes don't match in length.")
  if (any(names(g1.bulk) != names(g2.bulk))) stop("Bulk expressions from the genes don't match in sample names.")
  
  ## check deconvoluted expression consistency
  if (any(colnames(g1.deconv) != colnames(g2.deconv))) stop("Deconvolved gene expressions don't match in celltype names")
  if (any(rownames(g1.deconv) != rownames(g2.deconv))) stop("Deconvolved gene expressions don't match in sample names")
  if (any(rownames(g1.deconv) != names(g1.bulk))) stop("Bulk and deconvolved samples do not match.")
  
  ## screen for samples with no expressions
  ii = (rowSums(g1.deconv) < 1E-320) | (rowSums(g2.deconv) < 1E-320)
  
  if (any(ii)) 
  {
    g1.bulk = g1.bulk[!ii]
    g2.bulk = g2.bulk[!ii]
    g1.deconv = g1.deconv[!ii,]
    g2.deconv = g2.deconv[!ii,]
  }
  
  ## get params
  ns = length(g1.bulk)
  nct = ncol(g1.deconv)
  ct.names = colnames(g1.deconv)
  
  # get total variance as the normalization factor
  var.tot = c(var(g1.bulk,na.rm = T),var(g2.bulk,na.rm = T))
  cor.tot = cor(x = g1.bulk,y = g2.bulk)
  cov.tot = cov(x = g1.bulk,y = g2.bulk)
  
  # extract bulk centered expressions
  bm = rbind(g1.bulk,g2.bulk);rownames(bm) = genes
  bulk.centered = t(apply(bm,1,function(x) x-mean(x,na.rm = T)))
  
  # normalize deconvoluted expressions
  if (method == "count.normalized")
  {
    g1.deconv.norm = apply(g1.deconv,1,function(x) x/sum(x,na.rm = T))
    g2.deconv.norm = apply(g2.deconv,1,function(x) x/sum(x,na.rm = T))
  }
  
  if (method == "exact.normalized")
  {
    g1.deconv.norm = t(calculate.dx_weights.gene(bv.j = g1.bulk,dv.j = g1.deconv,screen.low = screen.low,dthresh = dthresh,prior.count = prior.count))
    g2.deconv.norm = t(calculate.dx_weights.gene(bv.j = g2.bulk,dv.j = g2.deconv,screen.low = screen.low,dthresh = dthresh,prior.count = prior.count))
  }
  
  # get fractionated dx
  mlst = list(t(sweep(g1.deconv.norm,MARGIN = 2,bulk.centered[1,],FUN = "*")),t(sweep(g2.deconv.norm,MARGIN = 2,bulk.centered[2,],FUN = "*")))
  
  # calculate true covariance fractions
  covm = (t(mlst[[1]]) %*% mlst[[2]])/(ns - 1)
  covm.decon = covm/sqrt(var.tot[1]*var.tot[2])
  
  df = melt(covm)
  colnames(df) = c("celltype.1","celltype.2","ct.cov")
  df = data.frame(gene.1 = rep(g1.id,nrow(df)),gene.2 = rep(g2.id,nrow(df)),df)
  
  df$ct.cor = melt(covm.decon)[[3]]
  df$tot.cov = cov.tot
  df$tot.cor = cor.tot[1]
  
  # shuffle samples to test significant fractions
  if (!is.null(nperm))
  {
    set.seed(seed)
    idx = lapply(1:nperm,function(n) sample(1:ns,ns))
    
    covm.r = lapply(idx,function(ii,mt,mlst,ns,norm.c) { 
      m = t(mlst[[1]]) %*% mlst[[2]][ii,]/(ns - 1)
      mf = m/norm.c
      
      out = (abs(mf) > abs(mt)) & (sign(mf) == sign(mt))
      return(out)
    },mt = covm.decon,mlst = mlst,norm.c = sqrt(var.tot[1]*var.tot[2]),ns = ns)
    
    pval = Reduce("+",covm.r)/nperm
    
    pval.df = melt(pval)
    df$p.value = pval.df[[3]]
    df$adj.p.value = p.adjust(df$p.value,"BH")
    rm(pval.df,pval,covm.r)
  }
  df = df[order(df$ct.cov,decreasing = T),]
  
  return(df)
}
}, envir = legacy_v5)
