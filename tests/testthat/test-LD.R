context('LD')

test_that('LD run', {

    #Exploratory
    nfact <- 3
    LDresult <- LD(holzinger, nfact, progress = FALSE)
    LDresult.outlier <- LD(holzinger.outlier, nfact, progress = FALSE)
    expect_equal(as.numeric(LDresult[1:3]), c(0.3347459, 0.1466984, 0.4134264),
                 tolerance=1e-5)
    expect_is(LDresult, 'LD')
    expect_is(LDresult.outlier, 'LD')
    expect_is(plot(LDresult), 'trellis')
    expect_is(plot(LDresult.outlier), 'trellis')

    #-------------------------------------------------------------------
    suppressMessages(model <- sem::specifyModel(file='sem-model/sem-model.txt', quiet=TRUE))
    LDresult <- suppressWarnings(LD(holzinger, model, progress = FALSE))
    LDresult.outlier <- suppressWarnings(LD(holzinger.outlier, model, progress = FALSE))
    expect_equal(as.numeric(LDresult[1:3]), c(0.1464051, 0.0498920, 0.4152183),
                 tolerance=1e-5)
    expect_is(LDresult, 'LD')
    expect_is(LDresult.outlier, 'LD')
    expect_is(plot(LDresult), 'trellis')
    expect_is(plot(LDresult.outlier), 'trellis')

    #-------------------------------------------------------------------
    #Confirmatory with lavaan
    model <- 'F1 =~  Remndrs + SntComp + WrdMean
    F2 =~ MissNum + MxdArit + OddWrds
    F3 =~ Boots + Gloves + Hatchts'

    LDresult <- LD(holzinger, model, orthogonal=TRUE, progress = FALSE)
    expect_equal(as.numeric(LDresult[1:3]), c(0.1480623, 0.0500101, 0.4203131),
                 tolerance=1e-5)
    LDresult.outlier <- LD(holzinger.outlier, model, orthogonal=TRUE, progress = FALSE)
    expect_is(LDresult, 'LD')
    expect_is(LDresult.outlier, 'LD')
    expect_is(plot(LDresult), 'trellis')
    expect_is(plot(LDresult.outlier), 'trellis')
})

test_that('LD categorical', {
    data(LSAT7, package = 'mirt')
    dat <- mirt::expand.table(LSAT7)
    model <- mirt::mirt.model('F = 1-5')
    LDresult <- LD(dat, model, progress = FALSE, TOL = 1e-8)
    expect_equal(as.numeric(LDresult[1:3]), c(0.04153, 0.02541, 0.05144),
                 tolerance=1e-3)
    expect_true(all(LDresult > 0))
    expect_is(LDresult, 'LD')
    expect_is(plot(LDresult), 'trellis')
})

test_that('LD exploratory does not depend on the scale of the variables', {
    raw <- as.data.frame(holzinger) * 3 + 50
    expect_equal(LD(raw, 3, progress = FALSE), LD(holzinger, 3, progress = FALSE), tolerance = 1e-4)
})

test_that('LD evaluates the complete sample at the leave-one-out estimates', {
    dat <- as.data.frame(holzinger)
    model <- 'F1 =~  Remndrs + SntComp + WrdMean
    F2 =~ MissNum + MxdArit + OddWrds
    F3 =~ Boots + Gloves + Hatchts'
    LDresult <- LD(dat, model, progress = FALSE)
    X <- as.matrix(dat)
    ll <- function(mod) sum(mvtnorm::dmvnorm(X, colMeans(X),
                                             lavaan::lavTech(mod, 'implied')[[1]]$cov, log = TRUE))
    full <- ll(lavaan::sem(model, dat))
    for(i in 1:3)
        expect_equal(LDresult[[i]], 2 * (full - ll(lavaan::sem(model, dat[-i, ]))), tolerance = 1e-5)
    expect_true(all(LDresult > 0))

    # observed covariate, conditional likelihood of the indicators
    model <- 'F1 =~ Remndrs + SntComp + WrdMean
    F1 ~ MissNum'
    LDresult <- LD(dat, model, progress = FALSE)
    ll <- function(mod){
        S <- lavaan::lavTech(mod, 'implied')[[1]]$cov
        b <- S[1:3, 4] / S[4, 4]
        res <- scale(X[, 1:3], scale = FALSE) - outer(X[, 'MissNum'] - mean(X[, 'MissNum']), b)
        sum(mvtnorm::dmvnorm(res, sigma = S[1:3, 1:3] - outer(b, b) * S[4, 4], log = TRUE))
    }
    expect_equal(LDresult[[1]], 2 * (ll(lavaan::sem(model, dat)) - ll(lavaan::sem(model, dat[-1, ]))),
                 tolerance = 1e-4)
})

test_that('LD requires a likelihood', {
    dat <- as.data.frame(lapply(as.data.frame(holzinger), function(x) as.integer(x > 0)))
    expect_error(suppressWarnings(LD(dat, 'F1 =~ Remndrs + SntComp + WrdMean + MissNum',
                                     ordered = names(dat), progress = FALSE)), 'log-likelihood')
})
