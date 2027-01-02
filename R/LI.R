#' Local Influence
#'
#' Compute the local influence of each case using the case-weight perturbation scheme of Cook (1986),
#' applied to factor analysis and structural equation models by Kwan and Fung (1998) and Lee and Wang
#' (1996). The model is only fitted once, so this is much faster than the case deletion
#' statistics (e.g., \code{\link{LD}} and \code{\link{gCD}}), and it can also reveal groups of cases
#' that are jointly influential.
#'
#' The likelihood is perturbed by giving each case a weight, and the influence of a case is the curvature
#' of the likelihood distance as its weight moves away from 1. With \eqn{s_i} the derivatives of the
#' log-likelihood for case \eqn{i}, and \eqn{I} the observed information for the
#' complete sample, this is \eqn{C_i = 2 s_i' I^{-1} s_i}. Half of this
#' value approximates both \code{\link{LD}} and \code{\link{gCD}}, typically from below for
#' the most influential cases. The approximation is closest for confirmatory models. In exploratory models the case
#' deletion statistics only reflect the change in the correlation metric, whereas the curvature
#' includes the variances of the variables.
#'
#' \code{conformal} contains the same information rescaled to the range 0 to 1 (Poon & Poon, 1999),
#' so that it can be compared between models and data sets. Cases above twice the average, the benchmark proposed
#' by Poon and Poon (1999), are marked in the printed results and by the
#' dashed line in the plot. This benchmark is liberal, and is best used to select cases for closer inspection.
#'
#' \code{direction} is the combination of case weights that changes the
#' estimates the most. Cases with large values of the same sign influence the estimates in the
#' same way, and may mask each other when cases are deleted one at a time. The overall sign is arbitrary.
#'
#' @aliases LI
#' @param data matrix or data.frame
#' @param model if a single numeric number declares number of factors to extract in
#'   exploratory factor analysis (requires complete dataset, i.e., no missing).
#'   If \code{class(model)} is a sem (semmod; also requires complete data), or lavaan (character;
#'   requires a single group and the maximum likelihood estimator),
#'   then a confirmatory approach is performed instead. Finally, if the model is defined with
#'   \code{mirt::mirt.model()} then the mirt package is used. Unlike the case deletion statistics, mirt results contain
#'   one value for each row of the data rather than each response pattern
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @return a data.frame of class \code{LI} with the columns \code{curvature}, \code{conformal}, and
#'   \code{direction}. Rows that were not used to fit the model are \code{NA}
#' @seealso
#'   \code{\link{LD}}, \code{\link{gCD}}, \code{\link{modelMD}}
#' @references
#'
#' Chalmers, R. P. & Flora, D. B. (2015). faoutlier: An R Package for Detecting
#'   Influential Cases in Exploratory and Confirmatory Factor Analysis.
#'   \emph{Applied Psychological Measurement, 39}, 573-574. \doi{10.1177/0146621615597894}
#'
#' Cook, R. D. (1986). Assessment of local influence. \emph{Journal of the Royal Statistical
#'   Society, Series B, 48}, 133-169.
#'
#' Kwan, C. W. & Fung, W. K. (1998). Assessing local influence for specific restricted likelihood:
#'   Application to factor analysis. \emph{Psychometrika, 63}, 35-46. \doi{10.1007/BF02295435}
#'
#' Lee, S.-Y. & Wang, S. J. (1996). Sensitivity analysis of structural equation models.
#'   \emph{Psychometrika, 61}, 93-108.
#'
#' Poon, W.-Y. & Poon, Y. S. (1999). Conformal normal curvature and assessment of local influence.
#'   \emph{Journal of the Royal Statistical Society, Series B, 61}, 51-61. \doi{10.1111/1467-9868.00162}
#' @keywords cooks
#' @export LI
#' @examples
#'
#' data(holzinger)
#' data(holzinger.outlier)
#'
#' #Exploratory
#' (LIresult <- LI(holzinger, 3))
#' (LIresult.outlier <- LI(holzinger.outlier, 3))
#' plot(LIresult)
#' plot(LIresult.outlier)
#' plot(LIresult.outlier, type = 'direction')
#'
#' \dontrun{
#'
#' #-------------------------------------------------------------------
#' #Confirmatory with sem
#' model <- sem::specifyModel()
#'	  F1 -> Remndrs,    lam11
#' 	  F1 -> SntComp,    lam21
#' 	  F1 -> WrdMean,    lam31
#' 	  F2 -> MissNum,    lam42
#' 	  F2 -> MxdArit,    lam52
#' 	  F2 -> OddWrds,    lam62
#' 	  F3 -> Boots,      lam73
#'	  F3 -> Gloves,     lam83
#' 	  F3 -> Hatchts,    lam93
#' 	  F1 <-> F1,   NA,     1
#' 	  F2 <-> F2,   NA,     1
#' 	  F3 <-> F3,   NA,     1
#'
#' (LIresult <- LI(holzinger.outlier, model))
#' plot(LIresult)
#'
#' #-------------------------------------------------------------------
#' #Confirmatory with lavaan
#' model <- 'F1 =~  Remndrs + SntComp + WrdMean
#' F2 =~ MissNum + MxdArit + OddWrds
#' F3 =~ Boots + Gloves + Hatchts'
#'
#' (LIresult <- LI(holzinger, model, orthogonal=TRUE))
#' plot(LIresult)
#'
#' # compare to the case deletion statistic
#' LDresult <- LD(holzinger, model, orthogonal=TRUE)
#' plot(LIresult$curvature / 2, LDresult)
#' abline(0, 1)
#'
#' # categorical data with mirt
#' library(mirt)
#' data(LSAT7)
#' dat <- expand.table(LSAT7)
#' model <- mirt.model('F = 1-5')
#' LIresult <- LI(dat, model)
#' plot(LIresult)
#'
#' }
LI <- function(data, model, ...)
{
    ids <- case_names(data)
    if(is.numeric(model)){
        if(any(is.na(data)))
            stop('Numeric model requires complete dataset (no NA\'s)')
        tmp <- ram_influence(efa_ram(data, model, ...))
    } else if(is(model, 'semmod')){
        if(any(is.na(data)))
            stop('sem models require complete dataset (no NA\'s)')
        tmp <- ram_influence(sem_ram(data, model, ...))
    } else if(is.character(model)){
        mod <- lavaan::sem(model, data=data, ...)
        check_lavaan(mod)
        if(lavaan::lavInspect(mod, 'options')$estimator != 'ML')
            stop('only the maximum likelihood estimator is supported')
        scores <- lavaan::lavScores(mod, ignore.constraints=TRUE, remove.duplicated=FALSE)
        # inverse for the average case. Also contains the constraints
        vcov <- lavaan::lavInspect(mod, 'inverted.information.observed') / lavaan::lavInspect(mod, 'nobs')
        tmp <- list(scores=scores, vcov=vcov)
        if(nrow(scores) != length(ids)){ # rows not used in the model
            tmp$scores <- matrix(NA_real_, length(ids), ncol(scores))
            tmp$scores[lavaan::lavInspect(mod, 'case.idx'), ] <- scores
        }
    } else if(is(model, 'mirt.model')){
        # the observed information is the default in mirt()
        fit <- function(..., SE) mirt::mirt(data=data, model=model, SE=TRUE, verbose=FALSE, ...)
        mod <- fit(...)
        tmp <- list(scores=mirt::estfun.AllModelClass(mod), vcov=mirt::vcov(mod))
    } else {
        stop('model class not supported')
    }
    scores <- unclass(tmp$scores)
    used <- stats::complete.cases(scores)
    eig <- eigen((tmp$vcov + t(tmp$vcov)) / 2, symmetric=TRUE)
    if(anyNA(eig$values) || min(eig$values) < -1e-6 * max(eig$values))
        stop('The information matrix is not positive definite at the estimates')
    # F = 2 S V S' = XX', which has the same nonzero eigenvalues as X'X
    X <- sqrt(2) * scores[used, , drop=FALSE] %*% eig$vectors %*% diag(sqrt(pmax(eig$values, 0)), length(eig$values))
    sv <- svd(X, nv=0L)
    curvature <- rowSums(X^2)
    direction <- sv$u[, 1L]
    direction <- direction * sign(direction[which.max(abs(direction))])
    ret <- data.frame(curvature = rep(NA_real_, length(used)), conformal = NA_real_, direction = NA_real_)
    ret[used, ] <- cbind(curvature, curvature / sqrt(sum(sv$d^4)), direction)
    rownames(ret) <- make.unique(as.character(ids))
    class(ret) <- c('LI', 'data.frame')
    ret
}

# RAM representation of a fitted model. ram contains the matrix (1 = A, 2 = P), row, column, and
# parameter number of each free element. z are centered such that crossprod(z)/N is the
# covariance matrix used to fit the model, which ensures that the scores sum to zero
efa_ram <- function(data, nfact, ...){
    z <- scale(as.matrix(data))
    N <- nrow(z); p <- ncol(z)
    mod <- factanal(z, nfact, rotation='none', ...)
    z <- z * sqrt(N / (N - 1))
    A <- P <- matrix(0, p + nfact, p + nfact)
    fac <- p + seq_len(nfact)
    A[1L:p, fac] <- unclass(mod$loadings)
    diag(P) <- c(mod$uniquenesses, rep(1, nfact))
    ram <- rbind(cbind(1, rep(1L:p, nfact), rep(fac, each=p)), cbind(2, 1L:p, 1L:p))
    list(z=z, A=A, P=P, ram=cbind(ram, seq_len(nrow(ram))))
}

sem_ram <- function(data, model, ...){
    mod <- sem_fit(model, data, fiml=FALSE, ...)
    if(isTRUE(mod$raw)) stop('sem models with intercepts are not supported')
    N <- nrow(data)
    obs <- rownames(mod$C)
    z <- scale(as.matrix(data[, obs]), scale=FALSE) * sqrt(N / (N - 1))
    ram <- mod$ram
    ram <- ram[ram[,4L] > 0, 1L:4L, drop=FALSE]
    # the observed variables must be first
    ord <- c(match(obs, colnames(mod$A)), which(!(colnames(mod$A) %in% obs)))
    ram[,2L] <- match(ram[,2L], ord)
    ram[,3L] <- match(ram[,3L], ord)
    list(z=z, A=unname(mod$A[ord, ord]), P=unname(mod$P[ord, ord]), ram=unname(ram))
}

ram_sigma <- function(x){
    obs <- seq_len(ncol(x$z))
    E <- solve(diag(nrow(x$A)) - x$A)
    V <- E %*% x$P %*% t(E)
    list(E=E, V=V, Sigma=V[obs, obs, drop=FALSE])
}

# derivatives of the normal log-likelihood for each case
ram_scores <- function(x){
    obs <- seq_len(ncol(x$z))
    tmp <- ram_sigma(x)
    Si <- solve(tmp$Sigma)
    w <- x$z %*% Si
    ret <- matrix(0, nrow(x$z), max(x$ram[,4L]))
    for(i in seq_len(nrow(x$ram))){
        r <- x$ram[i, 2L]; k <- x$ram[i, 3L]; par <- x$ram[i, 4L]
        # dSigma = a b' + b a'
        a <- tmp$E[obs, r]
        b <- if(x$ram[i, 1L] == 1) tmp$V[k, obs]
            else if(r == k) tmp$E[obs, k] / 2 else tmp$E[obs, k]
        ret[, par] <- ret[, par] + drop(w %*% a) * drop(w %*% b) - sum(a * (Si %*% b))
    }
    ret
}

ram_influence <- function(x){
    npar <- max(x$ram[,4L])
    gradient <- function(delta){
        for(i in seq_len(nrow(x$ram))){
            r <- x$ram[i, 2L]; k <- x$ram[i, 3L]; d <- delta[x$ram[i, 4L]]
            if(x$ram[i, 1L] == 1) x$A[r, k] <- x$A[r, k] + d
            else {
                x$P[r, k] <- x$P[r, k] + d
                if(r != k) x$P[k, r] <- x$P[k, r] + d
            }
        }
        colSums(ram_scores(x))
    }
    # parameters are in different metrics, so the steps are relative to the information of each
    scores <- ram_scores(x)
    s <- 1 / sqrt(colSums(scores^2))
    if(any(!is.finite(s))) stop('The model contains parameters that are not identified')
    info <- sapply(seq_len(npar), function(i){
        h <- replace(numeric(npar), i, 1e-3 * s[i])
        -(gradient(h) - gradient(-h)) / (2e-3 * s[i])
    })
    info <- info * outer(s, s)
    info <- (info + t(info)) / 2
    # exploratory models are only identified up to rotation. The likelihood is flat in these
    # directions, so they are removed by the generalized inverse
    vcov <- MASS::ginv(info, tol=1e-5)
    list(scores = scores * rep(s, each=nrow(scores)), vcov = vcov)
}

#' @rdname LI
#' @param x an object of class \code{LI}
#' @param ncases number of extreme cases to display
#' @param digits number of digits to round in the printed result
#' @param ... additional parameters to be passed to the estimation function or plot
#' @export
print.LI <- function(x, ncases = 10, digits = 5, ...)
{
    ret <- as.data.frame(unclass(x), row.names = attr(x, 'row.names'))
    pick <- head(order(ret$curvature, decreasing = TRUE), ncases)
    sig <- ifelse(ret$conformal > 2 * mean(ret$conformal, na.rm=TRUE), '*', '.')
    ret <- cbind(round(ret, digits), sig=sig)[pick, ]
    print(ret)
    invisible(ret)
}

#' @rdname LI
#' @param y a \code{NULL} value ignored by the plotting function
#' @param type the column to plot; either \code{'conformal'}, \code{'curvature'}, or \code{'direction'}
#' @param main the main title of the plot
#' @param ylab the y label of the plot
#' @export
plot.LI <- function(x, y = NULL, type = c('conformal', 'curvature', 'direction'),
                    main = 'Local Influence', ylab = type, ...)
{
    type <- match.arg(type)
    dat <- data.frame(value = x[[type]], ID = seq_along(x[[type]]))
    lattice::xyplot(value ~ ID, dat, main = main, ylab = ylab,
                    panel = function(x, y, ...){
                        panel.xyplot(x, y, type = c('p', 'h'), ...)
                        if(type == 'direction') panel.abline(h = 0)
                        else panel.abline(h = 2 * mean(y, na.rm=TRUE), lty = 2)
                    }, ...)
}
