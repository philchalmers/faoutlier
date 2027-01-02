#' Individual Influence on Model Selection
#'
#' Compute the contribution of each case to the comparison of two models using the
#' casewise likelihood statistics of Sterba and Pek (2012). Cases can have little influence on
#' the estimates or fit of either model, yet still determine which of the two is selected.
#'
#' For case \eqn{i}, \eqn{indCHI_i} is twice the difference between its log-likelihoods under the less
#' restricted and more restricted model. Positive values indicate that the case is better explained by the less restricted
#' model, and negative values that it is better explained by the more restricted model.
#' The values sum to the likelihood-ratio statistic. (For exploratory and sem models, the covariance matrix is based
#' on \eqn{N-1}, so the sum is \eqn{N/(N-1)} times the chi-square difference, before any
#' small sample correction.) \eqn{indBIC_i} is the same statistic adjusted for
#' the change in the BIC penalty when removing a case, which is constant.
#'
#' The \code{flag} columns indicate cases whose removal is predicted to reverse the decision on its own:
#' \code{flag_chi} for the likelihood-ratio test, and \code{flag_BIC} for the preferred model according to
#' the BIC. These are approximations that ignore the change in the estimates, so flagged cases should be confirmed by
#' refitting both models without the case. The test is only meaningful for nested models that satisfy the usual
#' regularity conditions. This is not checked, and in particular the chi-square
#' distribution does not hold when comparing numbers of factors.
#'
#' @aliases indCHI
#' @param data matrix or data.frame
#' @param model1,model2 the two models to compare, in either order, which must be for the same variables. See \code{model}
#'   in \code{\link{LD}} for the supported types. Both must be of the same type, and with
#'   sem and exploratory models the data must be complete
#' @param alpha significance level of the likelihood-ratio test
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @return a data.frame of class \code{indCHI} with one row for each case
#' @seealso
#'   \code{\link{LD}}, \code{\link{GOF}}, \code{\link{LI}}
#' @references
#'
#' Chalmers, R. P. & Flora, D. B. (2015). faoutlier: An R Package for Detecting
#'   Influential Cases in Exploratory and Confirmatory Factor Analysis.
#'   \emph{Applied Psychological Measurement, 39}, 573-574. \doi{10.1177/0146621615597894}
#'
#' Sterba, S. K. & Pek, J. (2012). Individual influence on model selection.
#'   \emph{Psychological Methods, 17}, 582-599. \doi{10.1037/a0029253}
#' @keywords cooks
#' @export indCHI
#' @examples
#'
#' data(holzinger)
#'
#' # which cases support a third factor?
#' (result <- indCHI(holzinger, 2, 3))
#' plot(result)
#'
#' \dontrun{
#'
#' # are the factors correlated?
#' model1 <- 'F1 =~  Remndrs + SntComp + WrdMean
#' F2 =~ MissNum + MxdArit + OddWrds
#' F3 =~ Boots + Gloves + Hatchts
#' F1 ~~ 0*F2 + 0*F3
#' F2 ~~ 0*F3'
#' model2 <- 'F1 =~  Remndrs + SntComp + WrdMean
#' F2 =~ MissNum + MxdArit + OddWrds
#' F3 =~ Boots + Gloves + Hatchts'
#'
#' (result <- indCHI(holzinger, model1, model2))
#' plot(result)
#'
#' # categorical data with mirt
#' library(mirt)
#' data(LSAT7)
#' dat <- expand.table(LSAT7)
#' model1 <- mirt.model('F = 1-5
#'                       CONSTRAIN = (1-5, a1)')
#' model2 <- mirt.model('F = 1-5')
#' (result <- indCHI(dat, model1, model2))
#'
#' }
indCHI <- function(data, model1, model2, alpha = .05, ...)
{
    type <- function(model){
        if(is.numeric(model)) 'numeric'
        else if(is(model, 'semmod')) 'semmod'
        else if(is(model, 'mirt.model')) 'mirt.model'
        else if(is.character(model)) 'character'
        else stop('model class not supported')
    }
    if(type(model1) != type(model2))
        stop('model1 and model2 must be the same type of model')
    if(type(model1) %in% c('numeric', 'semmod') && any(is.na(data)))
        stop('This type of model requires complete dataset (no NA\'s)')
    casewise <- function(model, ...){
        switch(type(model),
            numeric = {
                x <- efa_ram(data, model, ...)
                p <- ncol(x$z)
                list(loglik = dmvnorm(x$z, sigma=ram_sigma(x)$Sigma, log=TRUE),
                     npar = p*model + p - model*(model - 1)/2, vars = colnames(x$z))
            },
            semmod = {
                x <- sem_ram(data, model, ...)
                list(loglik = dmvnorm(x$z, sigma=ram_sigma(x)$Sigma, log=TRUE),
                     npar = max(x$ram[,4L]), vars = colnames(x$z))
            },
            character = {
                mod <- lavaan::sem(model, data=data, ...)
                check_lavaan(mod)
                if(is.na(as.numeric(lavaan::logLik(mod))))
                    stop('The log-likelihood is not available for this lavaan estimator')
                loglik <- rep(NA_real_, nrow(data))
                loglik[lavaan::lavInspect(mod, 'case.idx')] <- lavaan::lavInspect(mod, 'loglik.casewise')
                list(loglik = loglik, npar = attr(lavaan::logLik(mod), 'df'), vars = lavaan::lavNames(mod, 'ov'))
            },
            mirt.model = {
                mod <- mirt::mirt(data=data, model=model, verbose=FALSE, ...)
                list(loglik = mirt_casewise(mod), npar = mirt::extract.mirt(mod, 'nest'),
                     vars = colnames(data))
            })
    }
    fits <- list(casewise(model1, ...), casewise(model2, ...))
    if(!setequal(fits[[1L]]$vars, fits[[2L]]$vars))
        stop('model1 and model2 must contain the same observed variables')
    fits <- fits[order(sapply(fits, function(x) x$npar))] # more restricted first
    df <- fits[[2L]]$npar - fits[[1L]]$npar
    if(df == 0L)
        warning('The models have the same number of parameters, so model1 is used as the restricted model',
                call.=FALSE)
    chi <- 2 * (fits[[2L]]$loglik - fits[[1L]]$loglik)
    N <- sum(!is.na(chi))
    X2 <- sum(chi, na.rm=TRUE)
    BIC <- X2 - df * log(N) # BIC(restricted) - BIC(less restricted)
    indBIC <- chi - df * log(N / (N - 1))
    # would removing the case change the sign of the decision?
    reverses <- function(total, value)
        if(total > 0) total - value <= 0 else total - value > 0
    flag <- function(total, values)
        vapply(values, function(x) if(is.na(x)) NA else reverses(total, x), logical(1L))
    ret <- data.frame(indCHI = chi, indBIC = indBIC,
                      flag_chi = if(df > 0L) flag(X2 - qchisq(alpha, df, lower.tail=FALSE), chi) else NA,
                      flag_BIC = flag(BIC, indBIC))
    rownames(ret) <- make.unique(as.character(case_names(data)))
    attr(ret, 'test') <- c(X2 = X2, df = df, p = if(df > 0L) pchisq(X2, df, lower.tail=FALSE) else NA,
                           BIC_diff = BIC)
    class(ret) <- c('indCHI', 'data.frame')
    ret
}

# log-likelihood for each row of the data in a mirt model
mirt_casewise <- function(mod){
    tabdata <- mirt::extract.mirt(mod, 'tabdata')
    data <- mirt::extract.mirt(mod, 'data')
    key <- function(x) apply(x, 1L, paste, collapse='_')
    # category codes may be recoded, but the order of the categories is not
    recode <- function(x) apply(x, 2L, function(y) match(y, sort(unique(y))))
    log(mod@Internals$Pl)[match(key(recode(data)), key(recode(tabdata)))]
}

#' @rdname indCHI
#' @param x an object of class \code{indCHI}
#' @param ncases number of extreme cases to display
#' @param digits number of digits to round in the printed result
#' @param ... additional parameters to be passed to the estimation function (for both models) or plot
#' @export
print.indCHI <- function(x, ncases = 10, digits = 5, ...)
{
    test <- attr(x, 'test')
    cat('Likelihood-ratio X2(', test[['df']], ') = ', round(test[['X2']], 3), ', p = ',
        format.pval(test[['p']], digits=3, eps=.001), '\nBIC difference = ', round(test[['BIC_diff']], 3),
        ' (positive values favor the less restricted model)\n\n', sep='')
    ret <- as.data.frame(unclass(x), row.names = attr(x, 'row.names'))
    ret[1L:2L] <- round(ret[1L:2L], digits)
    ret <- head(ret[order(abs(ret$indCHI), decreasing = TRUE), ], ncases)
    print(ret)
    invisible(ret)
}

#' @rdname indCHI
#' @param y a \code{NULL} value ignored by the plotting function
#' @param main the main title of the plot
#' @param ylab the y label of the plot
#' @export
plot.indCHI <- function(x, y = NULL, main = 'Individual Influence on Model Selection',
                        ylab = 'indCHI', ...)
{
    dat <- data.frame(indCHI = x$indCHI, ID = seq_along(x$indCHI))
    lattice::xyplot(indCHI ~ ID, dat, main = main, ylab = ylab,
                    panel = function(x, y, ...){
                        panel.xyplot(x, y, type = c('p', 'h'), ...)
                        panel.abline(h = 0)
                    }, ...)
}
