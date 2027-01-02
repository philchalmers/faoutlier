context('indCHI')

model <- 'F1 =~  Remndrs + SntComp + WrdMean
F2 =~ MissNum + MxdArit + OddWrds
F3 =~ Boots + Gloves + Hatchts'

test_that('indCHI run', {
    res <- indCHI(holzinger, 3, 2)
    # without the Bartlett correction used by factanal()
    f <- function(nfact) factanal(holzinger, nfact)$criteria[['objective']]
    expect_equal(sum(res$indCHI), 101 * (f(2) - f(3)), tolerance = 1e-4)
    expect_equal(attr(res, 'test')[['df']], 7)
    expect_is(plot(res), 'trellis')
    capture.output(out <- print(res, ncases = 4))
    expect_equal(nrow(out), 4L)

    suppressMessages(semmodel <- sem::specifyModel(file='sem-model/sem-model.txt', quiet=TRUE))
    restricted <- semmodel
    restricted[2:3, 2] <- 'lam11'
    res <- indCHI(holzinger, restricted, semmodel)
    X2 <- sapply(list(restricted, semmodel), function(x) sem::sem(x, data=holzinger)$criterion) * 101
    expect_equal(sum(res$indCHI), X2[1] - X2[2], tolerance = 1e-4)
    expect_equal(attr(res, 'test')[['df']], 2)
})

test_that('indCHI lavaan', {
    restricted <- paste(model, '\nF1 ~~ 0*F2')
    res <- indCHI(holzinger, model, restricted)
    mods <- lapply(list(restricted, model), lavaan::sem, data=holzinger)
    test <- lavaan::lavTestLRT(mods[[1]], mods[[2]])
    expect_equal(sum(res$indCHI), test[['Chisq diff']][2], tolerance = 1e-4)
    expect_equal(attr(res, 'test')[['p']], test[['Pr(>Chisq)']][2], tolerance = 1e-4)
    expect_equal(attr(res, 'test')[['BIC_diff']], BIC(mods[[1]]) - BIC(mods[[2]]), tolerance = 1e-4)
    expect_equal(indCHI(holzinger, restricted, model), res) # order does not matter

    # predicted change after removing the case
    i <- which.max(res$indCHI)
    sub <- lapply(list(restricted, model), lavaan::sem, data=holzinger[-i, ])
    LR <- function(x) 2 * as.numeric(lavaan::logLik(x[[2]]) - lavaan::logLik(x[[1]]))
    expect_equal(LR(mods) - LR(sub), res$indCHI[i], tolerance = .1)
    expect_equal(BIC(mods[[1]]) - BIC(mods[[2]]) - (BIC(sub[[1]]) - BIC(sub[[2]])), res$indBIC[i], tolerance = .1)

    # significance level between the statistics with and without the case
    alpha <- pchisq(sum(res$indCHI) - res$indCHI[i] * .99, 1, lower.tail=FALSE)
    expect_equal(which(indCHI(holzinger, model, restricted, alpha=alpha)$flag_chi), i)

    expect_error(indCHI(holzinger, model, 'F1 =~ Remndrs + SntComp + WrdMean'), 'same observed')
    expect_error(indCHI(holzinger, model, 3), 'same type')
})

test_that('indCHI mirt', {
    data(LSAT7, package='mirt')
    dat <- mirt::expand.table(LSAT7)[seq(1, 1000, by=3), ]
    dat[1, 1] <- NA
    mod1 <- mirt::mirt.model('F = 1-5
                              CONSTRAIN = (1-5, a1)')
    mod2 <- mirt::mirt.model('F = 1-5')
    res <- indCHI(dat, mod1, mod2)
    logLik <- sapply(list(mod1, mod2), function(x)
        mirt::extract.mirt(mirt::mirt(dat, x, verbose=FALSE), 'logLik'))
    expect_equal(sum(res$indCHI), 2 * diff(logLik), tolerance = 1e-5)
    expect_equal(attr(res, 'test')[['df']], 4)
})
