#' Likelihood Distance
#'
#' Compute likelihood distances between models when removing the \eqn{i_{th}} case. If mirt is used,
#' then the values will be associated with the unique response patterns instead.
#'
#' The distance for case \eqn{i} is \eqn{2[L(\hat{\theta}) - L(\hat{\theta}_{(i)})]}, where
#' \eqn{\hat{\theta}} and \eqn{\hat{\theta}_{(i)}} are the estimates with and without the case, and
#' both log-likelihoods \eqn{L} are evaluated with the complete sample. Values are therefore
#' non-negative (up to the convergence tolerance), and larger values indicate more influential cases.
#' Estimators without a likelihood (e.g., for ordered variables in lavaan) are not supported.
#'
#' Note that \code{LD} is not limited to confirmatory factor analysis and
#' can apply to nearly any model being studied
#' where detection of influential observations is important.
#'
#' @aliases LD
#' @param data matrix or data.frame
#' @param model if a single numeric number declares number of factors to extract in
#'   exploratory factor analysis (requires complete dataset, i.e., no missing).
#'   If \code{class(model)} is a sem (semmod), or lavaan (character),
#'   then a confirmatory approach is performed instead. Finally, if the model is defined with
#'   \code{mirt::mirt.model()} then distances will be computed for categorical data with the
#'   mirt package. With incomplete data, sem models are fitted to the complete rows unless the model
#'   contains intercepts and the full-information arguments of \code{sem::sem()} are supplied
#'   (\code{na.action = na.pass, raw = TRUE, fixed.x = 'Intercept'})
#' @param progress logical; display the progress of the computations in the console?
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @seealso
#'   \code{\link{gCD}}, \code{\link{GOF}}, \code{\link{obs.resid}},
#'   \code{\link{robustMD}}, \code{\link{setCluster}}
#' @references
#'
#' Chalmers, R. P. & Flora, D. B. (2015). faoutlier: An R Package for Detecting
#'   Influential Cases in Exploratory and Confirmatory Factor Analysis.
#'   \emph{Applied Psychological Measurement, 39}, 573-574. \doi{10.1177/0146621615597894}
#'
#' Flora, D. B., LaBrish, C. & Chalmers, R. P. (2012). Old and new ideas for data
#' screening and assumption testing for exploratory and confirmatory factor analysis.
#'  \emph{Frontiers in Psychology, 3}, 1-21. \doi{10.3389/fpsyg.2012.00055}
#' @keywords cooks
#' @export LD
#' @examples
#'
#' \dontrun{
#'
#' #run all LD functions using multiple cores
#' setCluster()
#'
#' #Exploratory
#' nfact <- 3
#' (LDresult <- LD(holzinger, nfact))
#' (LDresult.outlier <- LD(holzinger.outlier, nfact))
#' plot(LDresult)
#' plot(LDresult.outlier)
#'
#' ## add a progress meter
#' LDresult <- LD(holzinger, nfact, progress = TRUE)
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
#' (LDresult <- LD(holzinger, model))
#' (LDresult.outlier <- LD(holzinger.outlier, model))
#' plot(LDresult)
#' plot(LDresult.outlier)
#'
#' #-------------------------------------------------------------------
#' #Confirmatory with lavaan
#' model <- 'F1 =~  Remndrs + SntComp + WrdMean
#' F2 =~ MissNum + MxdArit + OddWrds
#' F3 =~ Boots + Gloves + Hatchts'
#'
#' (LDresult <- LD(holzinger, model, orthogonal=TRUE))
#' (LDresult.outlier <- LD(holzinger.outlier, model, orthogonal=TRUE))
#' plot(LDresult)
#' plot(LDresult.outlier)
#'
#' # categorical data with mirt
#' library(mirt)
#' data(LSAT7)
#' dat <- expand.table(LSAT7)
#' model <- mirt.model('F = 1-5')
#' LDresult <- LD(dat, model)
#' plot(LDresult)
#'
#' }
LD <- function(data, model, progress = TRUE, ...)
{
    f_numeric <- function(ind, data, model, ...){
        res <- factanal(data[-ind, ], model, ...)
        Sigma <- res$loadings %*% t(res$loadings) + diag(res$uniquenesses)
        sum(dmvnorm(data, sigma=Sigma, log=TRUE))
    }
    # the remaining functions fit the model without the case, and return the log-likelihood
    # of the complete sample at those estimates
    f_sem <- function(ind, data, model, fiml, ...){
        par <- sem_fit(model, data[-ind, ], fiml, ...)$coeff
        evaluate <- function(objective, model.description, ...){
            val <- objective(gradient=FALSE)$objective(par, model.description)
            list(par=par, criterion=as.numeric(val), iterations=NA, convergence=TRUE)
        }
        as.numeric(logLik(sem_fit(model, data, fiml, optimizer=evaluate, ...)))
    }
    f_lavaan <- function(ind, data, model, partable, subtable, ...){
        sub <- lavaan::parTable(lavaan_refit(model, subtable, data=data[-ind, ], ...))
        free <- partable$free > 0L
        partable$est[free] <- partable$start[free] <- sub$est[free]
        refit <- function(..., se, baseline, optim.method)
            lavaan::sem(partable, data=data, se='none', baseline=FALSE, optim.method='none', ...)
        as.numeric(lavaan::logLik(refit(...)))
    }
    f_mirt <- function(ind, data, model, large, sv, ...){
        sublarge <- large
        sublarge$Freq[[1L]][ind] <- sublarge$Freq[[1L]][ind] - 1L
        tmp <- mirt::mirt(data=data, model=model, verbose=FALSE, large=sublarge, pars=sv, ...)
        sv <- mirt::mod2values(tmp)
        refit <- function(..., TOL, SE)
            mirt::mirt(data=data, model=model, verbose=FALSE, large=large, pars=sv, TOL=NaN, ...)
        mirt::extract.mirt(refit(...), 'logLik')
    }

	ids <- case_names(data)
    index <- matrix(1L:nrow(data))
	if(is.numeric(model)){
	    if(any(is.na(data)))
	        stop('Numeric model requires complete dataset (no NA\'s)')
		data <- scale(data) # factanal() solutions are in the correlation metric
		MLmod <- f_numeric(nrow(data) + 1, data=data, model=model, ...)
		LR <- myApply(index, MARGIN=1L, FUN=f_numeric, progress=progress,
		              data=data, model=model, ...)
	} else if(is(model, "semmod")){
	    setup <- sem_setup(data, ...)
	    LR <- rep(NA_real_, nrow(data))
	    data <- data[setup$keep, , drop=FALSE]
	    MLmod <- as.numeric(logLik(sem_fit(model, data, setup$fiml, ...)))
	    LR[setup$keep] <- myApply(matrix(seq_len(nrow(data))), MARGIN=1L, FUN=f_sem, progress=progress,
	                              data=data, model=model, fiml=setup$fiml, ...)
	    LR[!setup$keep] <- MLmod # not used in the model
	} else if(is.character(model)){
        MLmod_full <- lavaan::sem(model, data=data, ...)
        MLmod <- as.numeric(lavaan::logLik(MLmod_full))
        if(is.na(MLmod))
            stop('The log-likelihood is not available for this lavaan estimator')
        LR <- myApply(index, MARGIN=1L, FUN=f_lavaan, progress=progress,
                      data=data, model=model, partable=lavaan::parTable(MLmod_full),
                      subtable=lavaan_table(MLmod_full), ...)
	} else if(is(model, "mirt.model")){
        large <- MLmod_full <- mirt::mirt(data=data, model=model, large = 'return')
        index <- matrix(1L:length(large$Freq[[1L]]))
        MLmod_full <- mirt::mirt(data=data, model=model, verbose = FALSE, large=large, ...)
        sv <- mirt::mod2values(MLmod_full)
        MLmod <- mirt::extract.mirt(MLmod_full, 'logLik')
        index <- matrix(1L:length(large$Freq[[1L]]))
        LR <- myApply(index, MARGIN=1L, FUN=f_mirt, progress=progress,
                      data=data, model=model, large=large, sv=sv, ...)
	} else {
        stop('model class not supported')
    }
	deltaX2 <- 2*(MLmod - LR)
	names(deltaX2) <- if(is(model, "mirt.model")) seq_along(deltaX2) else ids
	class(deltaX2) <- 'LD'
	deltaX2
}

#' @rdname LD
#' @param x an object of class \code{LD}
#' @param ncases number of extreme cases to display
#' @param digits number of digits to round in the printed result
#' @param ... additional parameters to be passed
#' @export
print.LD <- function(x, ncases = 10, digits = 5, ...)
{
    sorted <- x[order(abs(x), decreasing = TRUE)]
	if(ncases %% 2 != 0) ncases <- ncases + 1
	ncases <- min(ncases, length(sorted))
	if(ncases < length(sorted))
	    sorted <- c(head(sorted, ncases/2), tail(sorted, ncases/2))
	ret <- matrix(sorted)
	rownames(ret) <- names(sorted)
	colnames(ret) <- 'LD'
	ret <- round(ret, digits)
	print(ret)
	invisible(ret)
}

#' @rdname LD
#' @param y a \code{NULL} value ignored by the plotting function
#' @param type type of plot to use, default displays points and lines
#' @param main the main title of the plot
#' @param ylab the y label of the plot
#' @param absolute logical; use absolute values instead of deviations?
#' @export
plot.LD <- function(x, y = NULL, main = 'Likelihood Distance',
	type = c('p','h'), ylab = 'LD', absolute = FALSE, ...)
{
	LD <- if(absolute) abs(as.numeric(x)) else as.numeric(x)
	ID <- 1:length(x)
	dat <- data.frame(LD,ID)
	ret <- lattice::xyplot(LD~ID, dat, type = type, main = main, ylab = ylab,
	                       panel = function(...){
                               panel.xyplot(ID, LD, type='h')
                               panel.xyplot(ID, LD, type='p')
                               panel.abline(0)
                               }, ...)
	return(ret)
}

