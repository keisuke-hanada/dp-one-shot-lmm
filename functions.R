library(lpSolve)
library(clue)

##################################################################################
### main functions ###
##################################################################################

make_spd_eigen <- function(S, eps = 1e-32) {
  
  S <- (S + t(S)) / 2
  
  eig <- eigen(S, symmetric = TRUE)
  vals <- eig$values
  vecs <- eig$vectors
  
  eps_val <- max(vals)*eps
  
  vals[vals < eps_val] <- eps_val
  
  S_spd <- vecs %*% (vals * t(vecs))
  (S_spd + t(S_spd)) / 2
  
}

### summary statistics for each study ###
ssdp <- function(formula, data, delta=1/2, epsilon=2,
                 perturb_vars = NULL,
                 perturb_intercept = FALSE,
                 perturb_y = TRUE
){
  
  tt <- terms(formula)
  xvars <- attr(tt, "term.labels")
  yvars <- all.vars(formula)[1]
  has_intercept <- attr(tt, "intercept")
  base_args <- if (has_intercept) c("(Intercept)", xvars) else xvars
  
  dat <- model.frame(formula, data)
  
  n <- nrow(dat)
  p_x <- ncol(dat)
  
  dpval <- sqrt(2*log(1.25/delta))
  v <- dpval / epsilon
  
  yval <- model.response(dat)
  xval <- model.matrix(formula, dat)
  
  x_colnames <- colnames(xval)
  
  if (is.null(perturb_vars)) {
    pert_cols <- seq_along(x_colnames)
  } else {
    pert_set <- intersect(perturb_vars, x_colnames)
    
    if (!perturb_intercept) pert_set <- setdiff(pert_set, "(Intercept)")
    
    pert_cols <- match(pert_set, x_colnames)
    pert_cols <- pert_cols[!is.na(pert_cols)]
  }
  
  tri_mask_involving <- function(M, cols){
    tri <- upper.tri(M, diag = TRUE)
    if (length(cols) == 0L) return(matrix(FALSE, nrow(M), ncol(M)))
    idx <- matrix(FALSE, nrow(M), ncol(M))
    idx[cols, ] <- TRUE
    idx[, cols] <- TRUE
    tri & idx
  }
  
  # --- syy ---
  syy <- crossprod(yval)
  if (isTRUE(perturb_y)) {
    syy <- syy + rnorm(1, sd = v)
  }
  
  # --- syx ---
  syx <- crossprod(yval, xval) # 1 x p_x
  if (length(pert_cols) > 0L) {
    noise <- numeric(length(syx))
    noise[pert_cols] <- rnorm(length(pert_cols), sd = v)
    syx <- syx + noise
  }
  
  # --- sxx ---
  sxx <- crossprod(xval) # p_x x p_x
  tri_sxx <- tri_mask_involving(sxx, pert_cols)
  rxx <- matrix(0, nrow=nrow(sxx), ncol=ncol(sxx))
  if (any(tri_sxx)) {
    rxx[tri_sxx] <- rnorm(sum(tri_sxx), sd = v)
    rxx <- rxx + t(rxx) - diag(diag(rxx))
    sxx <- sxx + rxx
  }
  
  # --- Jn ---
  Jn <- matrix(1, nrow=length(yval), ncol=length(yval))
  
  sy1y <- crossprod(Jn %*% yval, yval)
  if (isTRUE(perturb_y)) {
    sy1y <- sy1y + rnorm(1, sd = v)
  }
  
  sy1x <- crossprod(Jn %*% yval, xval)
  if (length(pert_cols) > 0L) {
    noise <- numeric(length(sy1x))
    noise[pert_cols] <- rnorm(length(pert_cols), sd = v)
    sy1x <- sy1x + noise
  }
  
  sx1x <- crossprod(Jn %*% xval, xval)
  tri_sx1x <- tri_mask_involving(sx1x, pert_cols)
  rx1x <- matrix(0, nrow=nrow(sx1x), ncol=ncol(sx1x))
  if (any(tri_sx1x)) {
    rx1x[tri_sx1x] <- rnorm(sum(tri_sx1x), sd = v)
    rx1x <- rx1x + t(rx1x) - diag(diag(rx1x))
    sx1x <- sx1x + rx1x
  }
  
  # --- names ---
  colnames(sxx) <- rownames(sxx) <- colnames(sx1x) <- rownames(sx1x) <- colnames(syx) <- colnames(sy1x) <- base_args
  rownames(syx) <- rownames(sy1x) <- colnames(syy) <- rownames(syy) <- colnames(sy1y) <- rownames(sy1y) <- yvars
  
  return(
    list(
      n=n,
      syy=syy, syx=syx, sxx=sxx,
      sy1y=sy1y, sy1x=sy1x, sx1x=sx1x,
      perturbed_cols = x_colnames[pert_cols],
      perturbed_y = isTRUE(perturb_y)
    )
  )
}



ssdp_old <- function(formula, data, delta=1/2, epsilon=2){
  
  tt <- terms(formula)
  xvars <- attr(tt, "term.labels")
  yvars <- all.vars(formula)[1]
  has_intercept <- attr(tt, "intercept")
  base_args <- if (has_intercept) c("(Intercept)", xvars) else xvars
  
  dat <- model.frame(formula, data)
  
  
  n <- nrow(dat)
  p_x <- ncol(dat)
  
  dpval <- sqrt(2*log(1.25/delta))
  v <- dpval / epsilon
  
  
  
  yval <- model.response(dat)
  xval <- model.matrix(formula, dat)
  syy <- crossprod(yval)
  syy <- syy + rnorm(1, sd=v)
  syx <- crossprod(yval, xval)
  syx <- syx + rnorm(length(syx), sd=v/sqrt(p_x))
  sxx <- crossprod(xval)
  tri_sxx <- upper.tri(sxx, diag=TRUE)
  rxx <- matrix(0, nrow=nrow(sxx), ncol=ncol(sxx))
  rxx[tri_sxx] <- rnorm(sum(tri_sxx), sd=v/sqrt(p_x))
  rxx <- rxx + t(rxx) - diag(diag(rxx))
  sxx <- sxx + rxx

  Jn <- matrix(1, nrow=length(yval), ncol=length(yval))
  sy1y <- crossprod(Jn%*%yval, yval)
  sy1y <- sy1y + rnorm(1, sd=v)
  sy1x <- crossprod(Jn%*%yval, xval)
  sy1x <- sy1x + rnorm(ncol(xval), sd=v/sqrt(p_x))
  sx1x <- crossprod(Jn%*%xval, xval)
  tri_sx1x <- upper.tri(sx1x, diag=TRUE)
  rx1x <- matrix(0, nrow=nrow(sx1x), ncol=ncol(sx1x))
  rx1x[tri_sx1x] <- rnorm(sum(tri_sx1x), sd=v/sqrt(p_x))
  rx1x <- rx1x + t(rx1x) - diag(diag(rx1x))
  sx1x <- sx1x + rx1x

  
  colnames(sxx) <- rownames(sxx) <- colnames(sx1x) <- rownames(sx1x) <- colnames(syx) <- colnames(sy1x) <- base_args
  rownames(syx) <- rownames(sy1x) <- colnames(syy) <- rownames(syy) <- colnames(sy1y) <- rownames(sy1y) <- yvars
  
  
  return(
    list(n=n, syy=syy, syx=syx, sxx=sxx, sy1y=sy1y, sy1x=sy1x, sx1x=sx1x)
  )
}

# ssdp(formula, data=d, vdp=1.0)


### likelihood function ###
make_lldp <- function(formula, data, method="REML") {
  
  tt <- terms(formula)
  yvars <- all.vars(formula)[1]
  xvars <- attr(tt, "term.labels")
  has_intercept <- attr(tt, "intercept")
  
  base_args <- if (has_intercept) c("(Intercept)", xvars) else xvars
  extra <- c("sig2", "tau2")
  
  args <- c(base_args, extra)
  arg_list <- setNames(vector("list", length(args)), args)
  
  
  func <- as.function(c(arg_list, quote({
    
    args <- as.list(environment())
    beta <- unlist(args)
    beta <- beta[base_args]
    sig2 <- exp(sig2)
    tau2 <- exp(tau2)
    
    if (sig2 < 1e-6 || sig2 > 1e6 || tau2 < 1e-8 || tau2 > 1e8) {
      return(-1e12)
    }
    
    strata <- length(data)
    
    lldp <- 0
    xsx <- matrix(0, ncol=length(beta), nrow=length(beta))
    stotal <- matrix(0, ncol=length(beta)+1, nrow=length(beta)+1)

    by1y <- data[[1]]$sy1y[yvars, yvars]
    by1x <- data[[1]]$sy1x[yvars, base_args]
    bx1x <- data[[1]]$sx1x[base_args, base_args]
    ntotal <- data[[1]]$n
    for(k in 2:strata) {
      dsub <- data[[k]]
      ntotal <- ntotal + data[[k]]$n
      by1y <- by1y + dsub$sy1y[yvars, yvars]
      by1x <- by1x + dsub$sy1x[yvars, base_args]
      bx1x <- bx1x + dsub$sx1x[base_args, base_args]
    }
    by1y <- by1y / ntotal
    by1x <- by1x / ntotal
    bx1x <- bx1x / ntotal
    
    for(k in 1:strata) {
      
      dsub <- data[[k]]
      nsub <- data[[k]]$n
      syy <- dsub$syy[yvars, yvars]
      syx <- dsub$syx[yvars, base_args]
      sxx <- dsub$sxx[base_args, base_args]
      sy1y <- dsub$sy1y[yvars, yvars]
      sy1x <- dsub$sy1x[yvars, base_args]
      sx1x <- dsub$sx1x[base_args, base_args]
      
      
      st <- rbind(
        c(syy, syx),
        cbind(syx, sxx)
      )
      tt <- rbind(
        c(sy1y, sy1x),
        cbind(sy1x, sx1x)
      )
      st
      tt
      
      
      denom1 <- 1/sig2
      denom2 <- tau2/(sig2*(sig2+dsub$n*tau2))
      
      stotal <- stotal + denom1 * st - denom2 * tt
      
      xsx <- xsx + denom1*sxx - denom2*sx1x
      
      lldp_k <- -0.5 * ( (dsub$n - 1) * log(sig2) + log(sig2 + dsub$n * tau2) )
      lldp <- lldp + lldp_k
    }
    
    stotal_spd <- make_spd_eigen(stotal)
    lldp <- lldp - c(1,-beta) %*% stotal_spd %*% c(1,-beta)/2
    
    
    if (method=="REML") {
      
      if (any(!is.finite(xsx))) {
        return(-1e12)
      }
      
      ev <- eigen(xsx, symmetric = TRUE, only.values = TRUE)$values
      lambda_min <- min(ev)
      penalty <- 0
      if (lambda_min < 1e-3) {
        penalty <- penalty - 1e4 * (1e-3 - lambda_min)
      }
      
      xsx <- make_spd_eigen(xsx)
      xsx <- suppressWarnings(chol(xsx, pivot=TRUE))
      r_xsx <- attr(xsx, "rank")
      det_xsx <- prod(diag(xsx)[1:r_xsx])
      lldp <- lldp - log(det_xsx) + penalty
      
    } else if (method=="penalized") {
      
      lldp <- lldp - 2*delta/2 * (sum(beta^2) + sig2^2 + tau2^2)
      
    }
    
    return(c(lldp))
    
  })))
  
  return(func)
  
}


### fitting function for ssdp ###
lm_ssdp <- function(formula, ssdata, method="REML") {
  
  tt <- terms(formula)
  xvars <- attr(tt, "term.labels")
  has_intercept <- attr(tt, "intercept")
  base_args <- if (has_intercept) c("(Intercept)", xvars) else xvars
  extra <- c("sig2", "tau2")
  args <- c(base_args, extra)
  arg_list <- setNames(vector("list", length(args)), args)
  init <- lapply(arg_list, function(x) 3)
  
  
  lldp <- make_lldp(formula=formula, data=ssdata, method=method)
  
  
  init <- sapply(arg_list, function(x) 0)
  opt <- suppressWarnings(nlm(f=function(par){- do.call(lldp, as.list(par))}, p=init))
  names(opt$estimate) <- args
  beta <- opt$estimate[base_args]
  sig2 <- exp(opt$estimate["sig2"])
  tau2 <- exp(opt$estimate["tau2"])
  
  
  res <- list(beta=beta, sig2=sig2, tau2=tau2, ll=lldp, loglik=-opt$minimum, ssdata=ssdata, formula=formula)
  class(res) <- "lm_ssdp"
  
  return(res)
}


### coefficients ###
coef.lm_ssdp <- function(object) {
  c(object$beta, object$sig2, object$tau2)
}

### log likelihood function ###
logLik.lm_ssdp <- function(object) {
  object$loglik
}

### print function ###
print.lm_ssdp <- function(object, ...) {
  
  cat("Linear mixed model fit by REML ['lm_ssdp']\n")
  cat("Formula: ", deparse(object$formula), " + random-effect", "\n", sep = "")
  
  cat("   Data: summary statistics (ssdp)\n")
  
  cat("REML criterion at convergence:", sprintf("%.2f", - object$loglik), "\n")
  
  cat("Random effects:\n")
  cat(" Groups   Name        Std.Dev.\n")
  cat(sprintf(" strata   (Intercept) %.4f\n", sqrt(object$tau2)))
  cat(sprintf(" Residual             %.4f\n", sqrt(object$sig2)))
  
  if (!is.null(object$ssdata)) {
    G <- length(object$ssdata)
    N <- sum(sapply(object$ssdata, function(x) x$n))
    cat("Number of obs:", N, ", groups:  strata,", G, "\n")
  }
  
  cat("Fixed Effects:\n")
  beta <- object$beta
  nm <- names(beta)
  cat(paste(sprintf("%15s", nm), collapse = " "), "\n")
  cat(paste(sprintf("%15.3f", beta), collapse = " "), "\n")
  
  invisible(object)
}


### variance-covariance matrix ###
vcov.lm_ssdp <- function(object, type="sandwich") {
  
  ### error check ###
  if (! type %in% c("wald", "sandwich", "CR1", "CR1p", "CR1S")) {
    stop("type is 'sandwich' or 'wald'")
  }
  
  ### data ###
  data <- object$ssdata
  strata <- length(data)
  beta <- object$beta
  sig2 <- object$sig2
  tau2 <- object$tau2
  N <- sum(sapply(data, function(x) x$n))
  
  tt <- terms(object$formula)
  xvars <- attr(tt, "term.labels")
  yvars <- all.vars(object$formula)[1]
  has_intercept <- attr(tt, "intercept")
  base_args <- if (has_intercept) c("(Intercept)", xvars) else xvars
  
  
  
  ### wald-type variance ###
  xsx <- matrix(0, ncol=length(beta), nrow=length(beta))
  for(k in 1:strata) {
    
    dsub <- data[[k]]
    sxx <- dsub$sxx[base_args, base_args]
    sx1x <- dsub$sx1x[base_args, base_args]
    
    denom1 <- 1/sig2
    denom2 <- tau2/(sig2*(sig2+dsub$n*tau2))
    
    xsx <- xsx + denom1*sxx - denom2*sx1x
  }
  # xsx <- make_spd_eigen(xsx)
  xsx <- make_spd_eigen(xsx, eps=1e-6)
  
  
  if (type %in% c("sandwich", "CR1", "CR1p", "CR1S")) {
    ss <- matrix(0, ncol=length(beta), nrow=length(beta))
    
    for(k in 1:strata) {
      
      dsub <- data[[k]]
      syx <- t(as.matrix(dsub$syx[yvars, base_args]))
      sxx <- dsub$sxx[base_args, base_args]
      sy1x <- t(as.matrix(dsub$sy1x[yvars, base_args]))
      sx1x <- dsub$sx1x[base_args, base_args]
      
      denom1 <- 1/sig2
      denom2 <- tau2/(sig2*(sig2+dsub$n*tau2))
      
      xsx_k <- denom1*sxx - denom2*sx1x
      ysx_k <- denom1*syx - denom2*sy1x
      
      ss <- ss + 
        t(ysx_k) %*% ysx_k - 2*t(ysx_k) %*% beta %*% xsx_k + 
        xsx_k %*% beta %*% t(beta) %*% xsx_k
      
    }
    
    ss <- make_spd_eigen(ss)
    xsx <- solve(xsx) %*% ss %*% solve(xsx)
    
    if (type=="CR1") xsx <- (strata)/(strata-1) * xsx
    if (type=="CR1p") xsx <- (strata)/(strata-length(beta)) * xsx
    if (type=="CR1S") xsx <- (strata*(N-1)) / ((strata-1)*(N-length(beta))) * xsx
    
    
  } else if (type == "wald") {
    
    xsx <- solve(xsx)
    
  }
  
  
  return(xsx)
  
}


### pseudo-data approach by Limpoco et al (2025, SiM) ###
pseudo_data_gen <- function (n = 1, mu, Sigma, tol = 1e-06, empirical = FALSE, EISPACK = FALSE) 
{
  p <- length(mu)
  if (!all(dim(Sigma) == c(p, p))) 
    stop("incompatible arguments")
  if (EISPACK) 
    stop("'EISPACK' is no longer supported by R", domain = NA)
  eS <- eigen(Sigma, symmetric = TRUE)
  ev <- eS$values
  if (!all(ev >= -tol * abs(ev[1L]))) 
    stop("'Sigma' is not positive definite")
  X <- matrix(runif(p * n), n) #changed from rnorm to runif
  if (empirical) {
    X <- scale(X, TRUE, FALSE)
    X <- apply(X, 2, function(column) ifelse(is.na(column), 0, column))
    X <- X %*% svd(X, nu = 0, nv = p)$v
    X <- scale(X, FALSE, TRUE)
    X <- apply(X, 2, function(column) ifelse(is.na(column), 0, column))
  }
  X <- drop(mu) + eS$vectors %*% diag(sqrt(pmax(ev, 0)), p) %*% t(X)
  nm <- names(mu)
  if (is.null(nm) && !is.null(dn <- dimnames(Sigma))) nm <- dn[[1L]]
  dimnames(X) <- list(nm, NULL)
  if (n == 1) drop(X) else t(X)
}

pseudo_data_ls_fn <- function(grp_name){
  if(summary_stats[[grp_name]][1,'n'] == 1){
    pseudo_ <- as.data.frame(matrix(summary_stats[[grp_name]][summary_stats[[grp_name]][,'variable'] %in% all.vars(formula), 'mean'], nrow = 1))
    names(pseudo_) <- all.vars(formula)
  } else{
    pseudo_ <- as.data.frame(
      pseudo_data_gen(summary_stats[[grp_name]][1,'n'],
                      mu = summary_stats[[grp_name]][match(all.vars(formula), summary_stats[[grp_name]]$variable), 'mean'],
                      Sigma = var_cov_mat[[grp_name]][all.vars(formula), all.vars(formula)],
                      empirical = TRUE
      )
    )
  }
  pseudo_$clinic_name <- grp_name
  pseudo_
}





### AD reconstruction ###
reconstruct_binary_X_patterns <- function(G, s, n) {
  stopifnot(is.matrix(G), nrow(G) == ncol(G))
  p <- nrow(G)
  stopifnot(length(s) == p)
  stopifnot(all(G == t(G)))
  if (any(diag(G) != s)) stop("diag(G) must equal s for binary data")
  
  U <- as.matrix(do.call(expand.grid, rep(list(0:1), p)))
  R <- nrow(U)
  
  pairs <- which(upper.tri(G, diag = TRUE), arr.ind = TRUE)
  n_pair <- nrow(pairs)
  
  Aeq <- matrix(0, nrow = p + n_pair + 1, ncol = R)
  beq <- numeric(p + n_pair + 1)
  
  for (j in 1:p) {
    Aeq[j, ] <- U[, j]
    beq[j] <- s[j]
  }
  for (t in 1:n_pair) {
    j <- pairs[t, 1]; k <- pairs[t, 2]
    Aeq[p + t, ] <- U[, j] * U[, k]
    beq[p + t] <- G[j, k]
  }
  Aeq[p + n_pair + 1, ] <- 1
  beq[p + n_pair + 1] <- n
  
  f.obj <- rep(0, R)
  
  sol <- lp(direction = "min",
            objective.in = f.obj,
            const.mat = Aeq,
            const.dir = rep("=", nrow(Aeq)),
            const.rhs = beq,
            all.int = TRUE)
  
  if (sol$status != 0) {
    stop(sprintf("No feasible solution (status = %d). Check G and s consistency.", sol$status))
  }
  
  m <- round(sol$solution)
  Xrec <- matrix(0L, nrow = n, ncol = p)
  idx <- 1
  for (r in which(m > 0)) {
    cnt <- m[r]
    Xrec[idx:(idx + cnt - 1), ] <- matrix(U[r, ], nrow = cnt, byrow = TRUE)
    idx <- idx + cnt
  }
  
  Xrec
}


hamming_perm <- function(X, Xhat) {
  n <- nrow(X)
  dist_mat <- matrix(0, n, n)
  for (i in 1:n) {
    for (j in 1:n) {
      dist_mat[i, j] <- sum(X[i, ] != Xhat[j, ])
    }
  }
  assignment <- solve_LSAP(dist_mat, maximum = FALSE)
  
  total_dist <- sum(dist_mat[cbind(1:n, assignment)])
  
  list(distance = total_dist,
       matching = assignment)
}




##################################################################################
### simulation functions ###
##################################################################################


### simulation 1: reconstruction #################################################
simulation_reconstruction <- function(n=2, p=5, delta=0.01) {
  
  form <- as.formula(
    paste("y ~ -1 + ", paste(paste0("x", 1:p), collapse = " + "))
  )
  
  ### data generating ###
  beta <- 0:p
  X <- array(rbinom(n=n*p, size=1, prob=0.5), c(n,p))
  y <- cbind(1,X) %*% beta + rnorm(n=n)
  
  d <- as.data.frame(cbind(y,X))
  colnames(d)[1] <- "y"
  colnames(d)[-1] <- paste("x", 1:p, sep="")
  ipd <- as.matrix(d[,-1])
  
  
  ### aggregate data in each site ###
  ripd_check <- function(formula, data, ipd, delta, epsilon) {
    
    val <- ssdp(form, data, delta=delta, epsilon=epsilon)
    rxx <- round(val$sxx)
    ripd <- try(reconstruct_binary_X_patterns(G=rxx, s=diag(rxx), n=n), silent=TRUE)
    if (class(ripd)[1]=="try-error" | isTRUE(attr(ripd, "class")=="try-error")) {
      ok <- FALSE
      reconstruct <- reconstruct2 <- 0 
    } else {
      ok <- TRUE
      hamming <- hamming_perm(ipd, ripd)
      reconstruct <- ifelse(hamming$distance==0, 1, 0)
      reconstruct2 <- 1 - hamming$distance / (nrow(ipd) * ncol(ipd))
    }
    
    return(list(ripd=ripd, reconstruct=reconstruct, reconstruct2=reconstruct2, ok=ok))
    
  }
  
  
  res0 <- ripd_check(formula=form, data=d, ipd=ipd, delta=delta, epsilon=Inf)
  res1 <- ripd_check(formula=form, data=d, ipd=ipd, delta=delta, epsilon=0.5)
  res2 <- ripd_check(formula=form, data=d, ipd=ipd, delta=delta, epsilon=1)
  res3 <- ripd_check(formula=form, data=d, ipd=ipd, delta=delta, epsilon=2)
  res4 <- ripd_check(formula=form, data=d, ipd=ipd, delta=delta, epsilon=3)
  res5 <- ripd_check(formula=form, data=d, ipd=ipd, delta=delta, epsilon=4)
  res6 <- ripd_check(formula=form, data=d, ipd=ipd, delta=delta, epsilon=5)
  res7 <- ripd_check(formula=form, data=d, ipd=ipd, delta=delta, epsilon=6)
  res8 <- ripd_check(formula=form, data=d, ipd=ipd, delta=delta, epsilon=7)
  res9 <- ripd_check(formula=form, data=d, ipd=ipd, delta=delta, epsilon=8)
  
  res <- rbind(
    data.frame(Method="IPD", delta=0, epsilon=0, reconst=1, reconst2=1),
    data.frame(Method="BFI", delta=0, epsilon=0, reconst=0, reconst2=0),
    data.frame(Method="Non-dp", delta=0, epsilon=0, reconst=res0$reconstruct, reconst2=res0$reconstruct2),
    data.frame(Method="dp", delta=delta, epsilon=0.5, reconst=res1$reconstruct, reconst2=res1$reconstruct2),
    data.frame(Method="dp", delta=delta, epsilon=1.0, reconst=res2$reconstruct, reconst2=res2$reconstruct2),
    data.frame(Method="dp", delta=delta, epsilon=2.0, reconst=res3$reconstruct, reconst2=res3$reconstruct2),
    data.frame(Method="dp", delta=delta, epsilon=3.0, reconst=res4$reconstruct, reconst2=res4$reconstruct2),
    data.frame(Method="dp", delta=delta, epsilon=4.0, reconst=res5$reconstruct, reconst2=res5$reconstruct2),
    data.frame(Method="dp", delta=delta, epsilon=5.0, reconst=res6$reconstruct, reconst2=res6$reconstruct2),
    data.frame(Method="dp", delta=delta, epsilon=6.0, reconst=res7$reconstruct, reconst2=res7$reconstruct2),
    data.frame(Method="dp", delta=delta, epsilon=7.0, reconst=res8$reconstruct, reconst2=res8$reconstruct2),
    data.frame(Method="dp", delta=delta, epsilon=8.0, reconst=res9$reconstruct, reconst2=res9$reconstruct2)
  )
  
  res
  
}

# simulation_reconstruction(n=3, p=8)

##################################################################################




### simulation 2: estimation #####################################################

simulation_estimation  <- function(strata, beta, tau2, sig2, methods, model, fm_val, eps=c(Inf, 20, 16, 12, 10, 8, 6, 4, 2, 1)) {
  
  subres <- data.frame()

  if (fm_val == 1) {
    
    ## model specified
    fm <- y ~ x1 + x2 + x3 + x4 + x5 + x6 + (1|strata)
    formula <- y ~ x1 + x2 + x3 + x4 + x5 + x6
    
  } else if (fm_val == 2) {
    
    ## model mis-speficied
    fm <- y ~ x1 + x2 + (1|strata)
    formula <- y ~ x1 + x2
    
  }
  
  
  ### data generating ###
  d <- data.frame()

  p_n <- rbinom(strata, 1, 0.8)
  n1 <- sample(2:10, size=strata, replace=TRUE)
  n2 <- sample(50:100, size=strata, replace=TRUE)
  n <- p_n * n1 + (1-p_n) * n2
  n
  N <- sum(n)
  
  
  ## random-effects ##
  bk <- rnorm(strata,0,sqrt(tau2))
  
  ## outcome and covariates ##
  for(k in 1:strata) {
    x1 <- rbinom(n[k], 1, 0.5) - 0.5
    x2 <- rnorm(n[k], 0, 1)
    x3 <- rbinom(n[k], 1, 0.3) - 0.3
    x4 <- rbinom(n[k], 1, 0.7) - 0.7
    x5 <- rbinom(n[k], 1, 0.5) - 0.5
    x6 <- rnorm(n[k], 0, 0.5)
    bkx1 <- rnorm(n[k], 0, sqrt(tau2))
    
    if (model == 1) {
      
      ## random intercept model
      y <- beta[1] + beta[2]*x1 + beta[3]*x2 + beta[4]*x3 + beta[5]*x4 + 
        beta[6]*x5 + beta[7]*x6 + bk[k] + rnorm(n[k], sd=sqrt(sig2))
      
    } else if (model == 2) {
      
      ## random intercept + slope model
      y <- beta[1] + beta[2]*x1 + beta[3]*x2 + beta[4]*x3 + beta[5]*x4 + beta[6]*x5 + beta[7]*x6 +
        bk[k] + bkx1*x1 + rnorm(n[k], sd=sqrt(sig2))
      
    } else if (model == 3) {
      
      ## within cluster AR1
      idx <- 1:n[k]
      rho_sig <- 0.7
      Sigma <- sig2 * outer(idx, idx, function(i,j) rho_sig^abs(i-j))
      nu <- 3
      w <- rchisq(1, df=nu)
      epsilon <- as.numeric(mvrnorm(n=1, mu=rep(0,n[k]), Sigma=Sigma)) * sqrt(nu/w)
      y <- beta[1] + beta[2]*x1 + beta[3]*x2 + beta[4]*x3 + beta[5]*x4 + beta[6]*x5 + beta[7]*x6 + bkx1*x1 + bk[k] + epsilon
      
    }
    
    d0 <- data.frame(strata=k, y=y, x1=x1, x2=x2, x3=x3, x4=x4, x5=x5, x6=x6, bk=bk[k])
    d <- rbind(d,d0)
  }
  head(d)
  
  my <- mean(d$y)
  sy <- sd(d$y)
  xvars <- attr(terms(formula), "term.labels")
  int0 <- attr(terms(formula), "intercept")
  my_vec <- numeric(length(xvars)+int0)
  my_vec[1] <- my
  c(my,sy)
  
  d$y <- (d$y - my) / sy
  

  ### analysis ###
  
  ### helper function ###
  
  add_result_or_NA <- function(method_name, expr, coef_name, beta) {
    tryCatch(
      expr = expr,
      error = function(e) {
        data.frame(
          method = method_name,
          coef   = coef_name,
          true   = beta[coef_name],
          val    = NA_real_,
          cil    = NA_real_,
          ciu    = NA_real_
        )
      }
    )
  }
  
  if ("lmer" %in% methods) {
    
    tmp <- add_result_or_NA(
      method_name = "lmer",
      expr = {
        fit     <- lmer(fm, data = d)
        fit_res <- summary(fit)
        coef_name <- names(fit_res$coefficients[, 1])  # ここで coef_name を更新

        vcov_robust <- vcovCR(fit, cluster = d$strata, type = "CR0")
        
        ### shift ###
        fit_res$coefficients[,1] <- fit_res$coefficients[,1] * sy + my_vec
        vcov_robust <- sy^2 * vcov_robust
        
        se_fit      <- sqrt(diag(vcov_robust))
        cl_fit      <- fit_res$coefficients[,1] - qnorm(1 - 0.05/2) * se_fit
        cu_fit      <- fit_res$coefficients[,1] + qnorm(1 - 0.05/2) * se_fit
        
        data.frame(
          method = "lmer",
          coef   = coef_name,
          true   = beta[coef_name],
          val    = fit_res$coefficients[,1],
          cil    = cl_fit,
          ciu    = cu_fit
        )
      },
      coef_name = coef_name,
      beta      = beta
    )
    
    subres <- rbind(subres, tmp)
  }
  
  
  if ("DP" %in% methods) {
    
    for (ep in eps) {
      dN <- 1/N
      ssdp_val <- lapply(1:strata, function(k) {
        dsub <- subset(d, subset=strata==k)
        return( ssdp(formula, dsub, delta=dN, epsilon=ep) )
      })
      
      method_name <- paste("DP-", ep, sep="")
      m <- ifelse(ep==Inf, "REML", "ML")
      
      tmp <- add_result_or_NA(
        method_name = method_name,
        expr = {
          fit      <- lm_ssdp(formula = formula, ssdata = ssdp_val, method = m)
          vcov_fit <- vcov(fit, type = "sandwich")
          coef_name <- names(fit$beta)
          
          
          ### shift ###
          coefs <- sy*coef(fit)[1:ncol(vcov_fit)] + my_vec
          vcov_fit <- sy^2 * vcov_fit
          
          se_fit   <- sqrt(diag(vcov_fit))
          
          cl_fit <- coefs - qnorm(1 - 0.05/2) * se_fit
          cu_fit <- coefs + qnorm(1 - 0.05/2) * se_fit
          
          data.frame(
            method = method_name,
            coef   = coef_name,
            true   = beta[coef_name],
            val    = coefs,
            cil    = cl_fit,
            ciu    = cu_fit
          )
        },
        coef_name = coef_name,
        beta      = beta
      )
      
      subres <- rbind(subres, tmp)
      
    }
    
  }
  
  
  if ("DP2" %in% methods) {
    
    for (ep in eps) {
      dN <- 1/N
      ssdp_val <- lapply(1:strata, function(k) {
        dsub <- subset(d, subset=strata==k)
        return( ssdp(formula, dsub, delta=dN, epsilon=ep, perturb_vars=c("x3", "x4", "x5")) )
      })
      
      method_name <- paste("DP2-", ep, sep="")
      m <- ifelse(ep==Inf, "REML", "ML")
      
      tmp <- add_result_or_NA(
        method_name = method_name,
        expr = {
          fit      <- lm_ssdp(formula = formula, ssdata = ssdp_val, method = m)
          vcov_fit <- vcov(fit, type = "sandwich")
          coef_name <- names(fit$beta)
          
          
          ### shift ###
          coefs <- sy*coef(fit)[1:ncol(vcov_fit)] + my_vec
          vcov_fit <- sy^2 * vcov_fit
          
          se_fit   <- sqrt(diag(vcov_fit))
          
          cl_fit <- coefs - qnorm(1 - 0.05/2) * se_fit
          cu_fit <- coefs + qnorm(1 - 0.05/2) * se_fit
          
          data.frame(
            method = method_name,
            coef   = coef_name,
            true   = beta[coef_name],
            val    = coefs,
            cil    = cl_fit,
            ciu    = cu_fit
          )
        },
        coef_name = coef_name,
        beta      = beta
      )
      
      subres <- rbind(subres, tmp)
      
    }
    
  }
  
  
  if ("BFI" %in% methods) {
    
    tmp <- add_result_or_NA(
      method_name = "BFI",
      expr = {
        ### BFI method ###
        terms_obj <- terms(formula, data = d)
        d_list    <- split(d, d$strata)
        strata    <- length(d_list)
        K         <- strata
        
        theta_hats  <- vector("list", strata)
        A_hats      <- vector("list", strata)
        Lambdas     <- vector("list", strata + 1)
        lambda_grid <- 10^seq(-2, 6, by = 1)  # 0.01 ... 1e6
        
        for (k in seq_len(strata)) {
          dsub <- d_list[[k]]
          X1   <- as.data.frame(model.matrix(terms_obj, data = dsub))
          y1   <- dsub$y
          fit_ok <- FALSE
          
          for (lam in lambda_grid) {
            Lambda1 <- inv.prior.cov(X1, lambda = lam, L = strata, family = "gaussian")
            fit1 <- try(
              MAP.estimation(y = y1, X = X1, family = "gaussian", Lambda = Lambda1),
              silent = TRUE
            )
            if (!inherits(fit1, "try-error")) {
              fit_ok <- TRUE
              break
            }
          }
          
          if (!fit_ok) {
            stop("MAP.estimation failed for all lambda candidates in strata = ", k)
          }
          
          theta_hats[[k]] <- fit1$theta_hat
          A_hats[[k]]     <- fit1$A_hat
          Lambdas[[k]]    <- Lambda1
        }
        
        Lambdas[[K + 1]] <- inv.prior.cov(X1, lambda = 0.01, L = strata, family = "gaussian")
        BFI_fits <- bfi(theta_hats, A_hats, Lambdas, family = "gaussian")
        coef_BFI <- BFI_fits$theta_hat[1, coef_name]
        sd_BFI   <- BFI_fits$sd[coef_name]
        
        ### shift ###
        coef_BFI <- sy*coef_BFI + my_vec
        sd_BFI <- sy * sd_BFI
        
        cl_BFI   <- coef_BFI - qnorm(1 - 0.05/2) * sd_BFI
        cu_BFI   <- coef_BFI + qnorm(1 - 0.05/2) * sd_BFI
        
        data.frame(
          method = "BFI",
          coef   = coef_name,
          true   = beta[coef_name],
          val    = coef_BFI,
          cil    = cl_BFI,
          ciu    = cu_BFI
        )
      },
      coef_name = coef_name,
      beta      = beta
    )
    
    subres <- rbind(subres, tmp)
  }
  
  
  if (sum(c("pseudo", "pseudoCR") %in% methods) > 0) {
    
    pseudo_ok <- TRUE
    
    fit_pseudo <- tryCatch({
      ### pseudo-data approach ###
      pooled_pseudo_data <- data.frame()
      for (k in 1:strata) {
        dsub_pseudo <- subset(d, subset = strata == k)[, c(-1, -ncol(d))]
        mu    <- colMeans(dsub_pseudo)
        Sigma <- cov(dsub_pseudo)
        pseudo_data <- pseudo_data_gen(
          n         = nrow(dsub_pseudo),
          mu        = mu,
          Sigma     = Sigma,
          empirical = TRUE
        )
        pooled_pseudo_data <- rbind(
          pooled_pseudo_data,
          data.frame(strata = k, pseudo_data)
        )
      }
      
      fit_pseudo  <- lmer(fm, data = pooled_pseudo_data)
      fit_res_pseudo <<- summary(fit_pseudo)
      fit_pseudo
    }, error = function(e) {
      pseudo_ok <<- FALSE
      NULL
    })
  }
  
  
  if ("pseudo" %in% methods) {
    
    tmp <- add_result_or_NA(
      method_name = "pseudo",
      expr = {
        if (!pseudo_ok) stop("pseudo fit failed")
        
        ci_pseudo <- confint(fit_pseudo, method = "Wald")
        cl_pseudo <- ci_pseudo[coef_name, 1]
        cu_pseudo <- ci_pseudo[coef_name, 2]
        
        
        ### shift ###
        coefs <- sy*fit_res_pseudo$coefficients[,1] + my_vec
        se_pseudo <- sy * fit_res_pseudo$coefficients[,2]
        cl_pseudo <- coefs - qnorm(0.975)*se_pseudo
        cu_pseudo <- coefs + qnorm(0.975)*se_pseudo
        
        
        data.frame(
          method = "pseudo",
          coef   = coef_name,
          true   = beta[coef_name],
          val    = coefs,
          cil    = cl_pseudo,
          ciu    = cu_pseudo
        )
      },
      coef_name = coef_name,
      beta      = beta
    )
    
    subres <- rbind(subres, tmp)
  }
  
  
  if ("pseudoCR" %in% methods) {
    
    tmp <- add_result_or_NA(
      method_name = "pseudoCR",
      expr = {
        if (!pseudo_ok) stop("pseudo fit failed")
        
        vcov_robust_pseudo <- vcovCR(fit_pseudo, cluster = pooled_pseudo_data$strata, type = "CR0")
        se_pseudo          <- sqrt(diag(vcov_robust_pseudo))
        cl_pseudoCR        <- fit_res_pseudo$coefficients[,1] - qnorm(1 - 0.05/2) * se_pseudo
        cu_pseudoCR        <- fit_res_pseudo$coefficients[,1] + qnorm(1 - 0.05/2) * se_pseudo
        
        
        ### shift ###
        coefs <- sy*fit_res_pseudo$coefficients[,1] + my_vec
        se_pseudo <- sy * se_pseudo
        cl_pseudoCR <- coefs - qnorm(0.975)*se_pseudo
        cu_pseudoCR <- coefs + qnorm(0.975)*se_pseudo
        
        data.frame(
          method = "pseudoCR",
          coef   = coef_name,
          true   = beta[coef_name],
          val    = coefs,
          cil    = cl_pseudoCR,
          ciu    = cu_pseudoCR
        )
      },
      coef_name = coef_name,
      beta      = beta
    )
    
    subres <- rbind(subres, tmp)
  }

  
  ### result ###
  rownames(subres) <- NULL
  subres$model <- model
  subres$fmval <- fm_val
  subres$N <- N

  
  subres
  
  return(as.list(environment()))
  
}


### example ###
# res <- simulation_estimation(strata, beta, tau2, sig2, methods, model, fm_val)

##################################################################################
