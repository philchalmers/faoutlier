#' Model-Based Mahalanobis Distances
#'
#' Compute the residual and leverage distances described by Yuan and Hayashi (2010), which separate
#' the two ways a case can be unusual given a model. The residual distance indicates how poorly the
#' case is reproduced by the model (an outlier), while the leverage distance indicates how extreme
#' the case is on the latent variables (a leverage observation). Cases with a large leverage distance
#' but small residual distance are consistent with the model, and are not necessarily a concern.
#'
#' Let \eqn{\Sigma} be the model-implied covariance matrix, \eqn{\Lambda} the total effects of the
#' exogenous variables (latent, and observed if there are any) on the observed variables, and
#' \eqn{z_i} the centered responses of case \eqn{i}. Both distances are based on the Bartlett scores
#' \eqn{f_i = (\Lambda'\Sigma^{-1}\Lambda)^{-1}\Lambda'\Sigma^{-1}z_i}. The squared leverage distance is
#' \eqn{f_i'(\Lambda'\Sigma^{-1}\Lambda)f_i}, with \eqn{q} degrees of freedom for the \eqn{q} exogenous
#' variables, and the squared residual distance is \eqn{z_i'\Sigma^{-1}z_i} minus the squared leverage
#' distance, with \eqn{p - q} degrees of freedom for the \eqn{p} observed variables. The p-values use the
#' respective chi-square distributions, and therefore assume normality and a correct model. All
#' distances returned are squared, as in \code{\link{robustMD}}.
#'
#' Outliers can distort the estimates enough to hide themselves, particularly when there are
#' several. Using \code{robust = TRUE} fits the model to the minimum covariance determinant estimates
#' of the means and covariances instead. This differs from the M-estimator used by Yuan and Hayashi (2010).
#'
#' @aliases modelMD
#' @param data matrix or data.frame, with no missing values
#' @param model if a single numeric number declares number of factors to extract in
#'   exploratory factor analysis. If \code{class(model)} is a sem (semmod), or lavaan (character),
#'   then a confirmatory approach is performed instead. Only single group models for continuous
#'   data are supported
#' @param robust logical; fit the model to robust estimates of the means and covariances? These are obtained from
#'   \code{\link[MASS]{cov.rob}} with \code{method = 'mcd'}, which uses random subsets,
#'   so use \code{\link{set.seed}} for reproducible results
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @return a data.frame of class \code{modelMD} with the squared distances and their p-values
#' @seealso
#'   \code{\link{robustMD}}, \code{\link{obs.resid}}, \code{\link{LI}}, \code{\link{gCD}}
#' @references
#'
#' Chalmers, R. P. & Flora, D. B. (2015). faoutlier: An R Package for Detecting
#'   Influential Cases in Exploratory and Confirmatory Factor Analysis.
#'   \emph{Applied Psychological Measurement, 39}, 573-574. \doi{10.1177/0146621615597894}
#'
#' Yuan, K.-H. & Hayashi, K. (2010). Fitting data to model: Structural equation modeling
#'   diagnosis using two scatter plots. \emph{Psychological Methods, 15}, 335-351.
#' @keywords covariance
#' @export modelMD
#' @examples
#'
#' data(holzinger)
#' data(holzinger.outlier)
#'
#' #Exploratory
#' (MDresult <- modelMD(holzinger, 3))
#' (MDresult.outlier <- modelMD(holzinger.outlier, 3))
#' plot(MDresult.outlier)
#' plot(MDresult.outlier, type = 'qqplot')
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
#' (MDresult <- modelMD(holzinger.outlier, model))
#' plot(MDresult)
#'
#' #-------------------------------------------------------------------
#' #Confirmatory with lavaan
#' model <- 'F1 =~  Remndrs + SntComp + WrdMean
#' F2 =~ MissNum + MxdArit + OddWrds
#' F3 =~ Boots + Gloves + Hatchts'
#'
#' (MDresult <- modelMD(holzinger.outlier, model, orthogonal=TRUE))
#' plot(MDresult)
#'
#' # using robust moments
#' set.seed(1)
#' modelMD(holzinger.outlier, model, robust=TRUE, orthogonal=TRUE)
#'
#' }
modelMD <- function(data, model, robust = FALSE, ...)
{
    if(any(is.na(data)))
        stop('All routines require complete datasets (no NA\'s)')
    ids <- case_names(data)
    N <- nrow(data)
    moments <- function(x){
        if(robust) MASS::cov.rob(x, method='mcd')[c('center', 'cov')]
        else list(center=colMeans(x), cov=cov(x))
    }
    if(is.numeric(model)){
        data <- as.matrix(data)
        mom <- moments(data)
        mod <- factanal(covmat=mom$cov, factors=model, n.obs=N, rotation='none', ...)
        # back to the metric of the data
        s <- sqrt(diag(mom$cov))
        Lambda <- s * unclass(mod$loadings)
        Sigma <- tcrossprod(Lambda) + diag(s^2 * mod$uniquenesses)
        center <- mom$center
    } else if(is(model, 'semmod')){
        vars <- intersect(colnames(data), unique(unlist(strsplit(gsub('[<> ]', '', model[,1L]), '-'))))
        data <- as.matrix(data[, vars, drop=FALSE])
        mom <- moments(data)
        mod <- sem::sem(model, mom$cov, N, ...)
        obs <- rownames(mod$C)
        data <- data[, obs, drop=FALSE]
        center <- mom$center[obs]
        Sigma <- mod$C
        Lambda <- total_effects(mod$A, diag(ncol(mod$A))[match(obs, colnames(mod$A)), , drop=FALSE])
    } else if(is.character(model)){
        dots <- list(...)
        if(!is.null(dots$ordered) || !is.null(dots$group) || !is.null(dots$cluster))
            stop('only single group models for continuous data are supported')
        mod <- lavaan::sem(model, data=data, ...)
        check_lavaan(mod)
        obs <- lavaan::lavNames(mod, 'ov')
        data <- as.matrix(data[, obs, drop=FALSE])
        mom <- moments(data)
        if(robust)
            mod <- lavaan::sem(model, sample.cov=mom$cov, sample.mean=mom$center, sample.nobs=N, ...)
        est <- lavaan::lavTech(mod, 'est')
        Sigma <- lavaan::lavTech(mod, 'cov.ov')[[1L]]
        center <- if(lavaan::lavInspect(mod, 'meanstructure'))
            as.numeric(lavaan::lavTech(mod, 'mean.ov')[[1L]]) else mom$center
        B <- if(is.null(est$beta)) matrix(0, ncol(est$lambda), ncol(est$lambda)) else est$beta
        Lambda <- total_effects(B, est$lambda)
    } else {
        stop('model class not supported')
    }
    p <- ncol(data)
    q <- ncol(Lambda)
    z <- sweep(data, 2L, center)
    Si <- solve(Sigma)
    LS <- crossprod(Lambda, Si)
    info <- LS %*% Lambda
    if(q == 0L || rcond(info) < 1e-12)
        stop('Scores for the exogenous variables are not identified')
    proj <- z %*% t(LS)
    leverage <- rowSums((proj %*% solve(info)) * proj)
    residual <- pmax(rowSums((z %*% Si) * z) - leverage, 0)
    ret <- data.frame(residual = residual,
                      residual_p = if(p > q) pchisq(residual, p - q, lower.tail=FALSE) else NA_real_,
                      leverage = leverage,
                      leverage_p = pchisq(leverage, q, lower.tail=FALSE))
    rownames(ret) <- make.unique(as.character(ids))
    attr(ret, 'df') <- c(residual = p - q, leverage = q)
    class(ret) <- c('modelMD', 'data.frame')
    ret
}

# Effects of the exogenous variables (those not predicted by others) on the observed variables
total_effects <- function(B, Lambda){
    exo <- rowSums(B != 0) == 0
    (Lambda %*% solve(diag(nrow(B)) - B))[, exo, drop=FALSE]
}

# Features that are not supported by the statistics without refitting
check_lavaan <- function(mod){
    if(lavaan::lavInspect(mod, 'ngroups') > 1L || lavaan::lavInspect(mod, 'nlevels') > 1L)
        stop('only single group models for continuous data are supported')
    if(length(lavaan::lavNames(mod, 'ov.ord')))
        stop('only models for continuous data are supported')
    if(isTRUE(lavaan::lavInspect(mod, 'options')$conditional.x))
        stop('conditional.x = TRUE is not supported')
    invisible(TRUE)
}

#' @rdname modelMD
#' @param x an object of class \code{modelMD}
#' @param ncases number of extreme cases to display, ordered by the residual distance
#' @param digits number of digits to round in the printed result
#' @param ... additional parameters to be passed to the estimation function or plot
#' @export
print.modelMD <- function(x, ncases = 10, digits = 5, ...)
{
    ret <- as.data.frame(unclass(x), row.names = attr(x, 'row.names'))
    ret <- round(head(ret[order(ret$residual, decreasing = TRUE), ], ncases), digits)
    print(ret)
    invisible(ret)
}

#' @rdname modelMD
#' @param y a \code{NULL} value ignored by the plotting function
#' @param type \code{'xyplot'} for the residual against the leverage distances, or \code{'qqplot'} for the
#'   residual distances against their chi-square quantiles
#' @param alpha cases with p-values below this are labelled in the \code{'xyplot'}, and the dashed
#'   lines are the respective cutoffs
#' @param main the main title of the plot
#' @export
plot.modelMD <- function(x, y = NULL, type = 'xyplot', alpha = .01, main, ...)
{
    df <- attr(x, 'df')
    dat <- data.frame(residual = x$residual, leverage = x$leverage)
    if(type == 'qqplot'){
        if(missing(main)) main <- 'QQ plot of the residual distances'
        return(lattice::qqmath(~residual, dat, distribution = function(p) qchisq(p, df=df[['residual']]),
                               prepanel = prepanel.qqmathline, main = main,
                               xlab = 'Chi-square quantiles', ylab = 'Residual distance',
                               panel = function(x, ...){
                                   panel.qqmathline(x, ...)
                                   panel.qqmath(x, ...)
                               }, ...))
    }
    if(type != 'xyplot') stop('type must be \'xyplot\' or \'qqplot\'')
    if(missing(main)) main <- 'Residual and Leverage Distances'
    cuts <- qchisq(alpha, df, lower.tail = FALSE)
    labels <- attr(x, 'row.names')
    lim <- function(x, cut) range(0, x, cut) + c(-.04, .08) * max(x, cut)
    lattice::xyplot(residual ~ leverage, dat, main = main,
                    xlab = 'Leverage distance', ylab = 'Residual distance',
                    xlim = lim(dat$leverage, cuts[2L]), ylim = lim(dat$residual, cuts[1L]),
                    panel = function(x, y, ...){
                        panel.abline(h = cuts[1L], v = cuts[2L], lty = 2)
                        panel.xyplot(x, y, ...)
                        pick <- x > cuts[2L] | y > cuts[1L]
                        if(any(pick))
                            panel.text(x[pick], y[pick], labels[pick], pos = 3, cex = .8)
                    }, ...)
}
