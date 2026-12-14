kGmedian <- function (X, ncenters=2, gamma=NULL, alpha=0.75, nstart = 10, nstartkmeans=10, iter.max=20) 
{
  ### 
  X <- as.matrix(X)
  p <- ncol(X)
  n <- nrow(X)
  
  ### Initialization  
  if (is.matrix(ncenters)==FALSE) {
    k <- ncenters
    centers = kmeans(X, ncenters,nstart=nstartkmeans,iter.max=iter.max,algorithm="MacQueen")$centers
    
  } 
  else {
    k <- nrow(ncenters)
    centers <- ncenters
  }
  ### Default step-size constant, adapted to the scale of the data
  if (is.null(gamma)) gamma <- defaultGamma(X, centers)
  
  Z <- stoKmed_rcpp(X, X, centers, gamma=gamma, alpha = alpha)
  best <- sum(Z$wss)
  
  if (nstart >= 2) {
    for (i in 2:nstart) {
      #      ind.cent = sample(c(k:(m+k)),k)
      #			centers = x[ind.cent,]		
      ind.init = sample(c(1:n),k)
      centers = X[ind.init, , drop=FALSE]
      x0 = X
      ZZ <-  stoKmed_rcpp(x0, X, centers, gamma=gamma, alpha = alpha)
      if ((z <- sum(ZZ$wss)) < best) {
        Z = ZZ
        best = z
      }
    }
  }
  centers = matrix(Z$centers, k)
  dimnames(centers) = list(1L:k, dimnames(X)[[2L]])
  cluster = Z$cl
  #if (!is.null(rn <- rownames(x))) 
  #        names(cluster) <- rn
  out <- list(cluster = cluster, centers = centers, withinsrs = Z$wss, 
              size = Z$nc, gamma = gamma)
  # class(out) <- "kmeans"*/
  return(out)
}

### Default value of the step-size constant: the first steps of the recursive
### algorithm (of length gamma*sqrt(p)) are set to half the median distance
### between the observations and their closest initial centre.
### At most 10000 observations, regularly spaced, are used.
defaultGamma <- function (X, centers) 
{
  if (nrow(X) > 10000) X <- X[round(seq(1, nrow(X), length.out=10000)), , drop=FALSE]
  d <- rep(Inf, nrow(X))
  for (j in 1:nrow(centers)) d <- pmin(d, sqrt(rowSums(sweep(X, 2, centers[j, ])^2)))
  r <- median(d)
  if (r == 0) r <- mean(d)   ### more than half of the points lie on a centre
  if (r == 0) return(1)
  return(0.5*r/sqrt(ncol(X)))
}
