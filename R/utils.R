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
