#common utility functions

.faoutlierClusterEnv <- new.env(parent=emptyenv())
.faoutlierClusterEnv$ncores <- 1L

myApply <- function(X, MARGIN, FUN, progress = FALSE, ...){
    usepar <- if(MARGIN == 1L){
            ifelse(length(X[,1]) > 2*.faoutlierClusterEnv$ncores, TRUE, FALSE)
        } else {
            ifelse(length(X[1,]) > 2*.faoutlierClusterEnv$ncores, TRUE, FALSE)
        }
    if(!is.null(.faoutlierClusterEnv$CLUSTER) && usepar){
        if(progress){
            return(pbapply::pbapply(cl=.faoutlierClusterEnv$CLUSTER, X=X,
                                     MARGIN=MARGIN, FUN=FUN, ...))
        } else return(parallel::parApply(cl=.faoutlierClusterEnv$CLUSTER, X=X,
                                    MARGIN=MARGIN, FUN=FUN, ...))
    } else {
        if(progress){
            return(pbapply::pbapply(X=X, MARGIN=MARGIN, FUN=FUN, ...))
        } else return(apply(X=X, MARGIN=MARGIN, FUN=FUN, ...))
    }
}

myLapply <- function(X, FUN, progress = FALSE, ...){
    usepar <- ifelse(length(X) > 2*.faoutlierClusterEnv$ncores, TRUE, FALSE)

    if(!is.null(.faoutlierClusterEnv$CLUSTER) && usepar){
        if(progress){
            return(pbapply::pblapply(cl=.faoutlierClusterEnv$CLUSTER, X=X,
                                     FUN=FUN, ...))
        } else return(parallel::parLapply(cl=.faoutlierClusterEnv$CLUSTER, X=X,
                                   fun=FUN, ...))
    } else {
        if(progress){
            return(pbapply::pblapply(X=X, FUN=FUN, ...))
        } else return(lapply(X=X, FUN=FUN, ...))
    }
}

# model chi-square from a lavaan object
lavaan_X2 <- function(mod) lavaan::lavInspect(mod, 'test')[[1L]]$stat

# d' V^-1 d, computed in the correlation metric for stability. When V is singular, as happens
# with equality constraints, the generalized inverse gives the distance for the free parameters
quad_form <- function(d, V){
    keep <- diag(V) > 0
    s <- sqrt(diag(V)[keep])
    z <- d[keep] / s
    R <- V[keep, keep, drop=FALSE] / outer(s, s)
    inv <- if(rcond(R) < 1e-10) MASS::ginv(R) else solve(R)
    drop(t(z) %*% inv %*% z)
}

# case labels for the results
case_names <- function(data){
    ret <- rownames(data)
    if(is.null(ret)) as.character(seq_len(nrow(data))) else ret
}

# Parameter table for refitting a lavaan model to a subset of its data. This avoids parsing the
# syntax again, and starts from the estimates of the original model. Moments of the exogenous
# covariates are cleared so that they are taken from the subset
lavaan_table <- function(mod){
    ret <- lavaan::parTable(mod)
    exo <- ret$exo > 0L
    ret$est[exo] <- ret$start[exo] <- ret$ustart[exo] <- NA
    ret
}

# Refit without the standard errors and baseline model. If the table does not fit the subset
# (e.g., a response category is no longer observed) then the original syntax is used
lavaan_refit <- function(model, partable, data, ...){
    fit <- function(..., se, baseline, start)
        lavaan::sem(partable, data=data, se='none', baseline=FALSE, ...)
    ret <- try(fit(...), silent=TRUE)
    if(is(ret, 'try-error') || !lavaan::lavInspect(ret, 'converged')) ret <- lavaan::sem(model, data=data, ...)
    ret
}

# Rows and type of estimation used for sem models. Full-information estimation requires a model
# with intercepts, so it is only used when requested
sem_setup <- function(data, na.action = stats::na.omit, ...){
    incomplete <- !stats::complete.cases(data)
    fiml <- any(incomplete) && identical(na.action, stats::na.pass)
    if(any(incomplete) && !fiml)
        warning(sum(incomplete), ' incomplete rows are not used to fit the sem model. See the model ',
                'argument for full-information estimation', call.=FALSE)
    list(fiml = fiml, keep = fiml | !incomplete)
}

# sem() names the class of the result after the objective argument, so these must be literal
sem_fit <- function(model, data, fiml, ...){
    if(fiml) sem::sem(model, data=data, objective=objectiveFIML, robust=FALSE, ...)
    else sem::sem(model, data=data, objective=objectiveML, robust=FALSE, ...)
}

# root mean square residual of the unique elements
rmr <- function(S, Sigma){
    res <- (S - Sigma)[lower.tri(S, diag=TRUE)]
    sqrt(mean(res^2))
}

# best fitting starting subset in the forward search
base_set <- function(STATISTICS, Samples){
    best <- which(STATISTICS == min(STATISTICS))
    if(is.infinite(min(STATISTICS)) || (length(best) == ncol(Samples) && length(best) > 1L))
        stop('No unique starting subset located based-on goodness of fit', call.=FALSE)
    Samples[ ,best[1L]]
}
