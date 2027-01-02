context('modelMD')

model <- 'F1 =~  Remndrs + SntComp + WrdMean
F2 =~ MissNum + MxdArit + OddWrds
F3 =~ Boots + Gloves + Hatchts'

test_that('modelMD run', {
    # distances must sum to the Mahalanobis distance from the model-implied moments
    res <- modelMD(holzinger, 3)
    fa <- factanal(holzinger, 3)
    R <- tcrossprod(fa$loadings) + diag(fa$uniquenesses)
    expect_equal(res$residual + res$leverage,
                 as.numeric(mahalanobis(scale(holzinger), rep(0, 9), R)), tolerance = 1e-6)
    expect_equal(attr(res, 'df'), c(residual = 6, leverage = 3))

    suppressMessages(semmodel <- sem::specifyModel(file='sem-model/sem-model.txt', quiet=TRUE))
    res.sem <- modelMD(holzinger.outlier, semmodel)
    res.lavaan <- modelMD(holzinger.outlier, model, orthogonal=TRUE)
    # sem uses the N - 1 covariance matrix
    expect_equal(res.sem$residual * 101/100, res.lavaan$residual, tolerance = 1e-4)
    expect_equal(res.sem$leverage * 101/100, res.lavaan$leverage, tolerance = 1e-4)
    expect_equal(which.max(res.lavaan$residual), 1L)

    expect_is(plot(res), 'trellis')
    expect_is(plot(res, type = 'qqplot'), 'trellis')
    capture.output(out <- print(res, ncases = 4))
    expect_equal(nrow(out), 4L)
})

test_that('modelMD agrees with lavaan', {
    res <- modelMD(holzinger, model)
    mod <- lavaan::sem(model, holzinger)
    lv <- lavaan::lavPredict(mod, method='Bartlett')
    expect_equal(res$leverage, as.numeric(mahalanobis(lv, FALSE, cov(lv)*100/101)), tolerance = .05)
    # structural models use the exogenous variables only
    res <- modelMD(holzinger, paste(model, '\nF3 ~ F1 + F2'))
    expect_equal(attr(res, 'df'), c(residual = 7, leverage = 2))
    # including observed predictors
    path <- 'F1 =~  Remndrs + SntComp + WrdMean
    F1 ~ MissNum + MxdArit'
    res <- modelMD(holzinger, path)
    expect_equal(attr(res, 'df'), c(residual = 3, leverage = 2))
    X <- holzinger[, c('MissNum', 'MxdArit')]
    expect_true(all(res$leverage > mahalanobis(X, colMeans(X), cov(X)*100/101) - 1e-6))
})

test_that('modelMD robust estimation reveals masked cases', {
    dat <- holzinger
    dat[1:12, 1] <- dat[1:12, 1] + 4
    dat[1:12, 4] <- dat[1:12, 4] - 4
    set.seed(1)
    res <- modelMD(dat, model, robust = TRUE)
    expect_true(all(order(res$residual, decreasing=TRUE)[1:12] %in% 1:12))
})

test_that('modelMD errors', {
    dat <- holzinger
    dat[1, 1] <- NA
    expect_error(modelMD(dat, 3), 'complete')
    dat <- as.data.frame(holzinger > 0) * 1
    expect_error(modelMD(dat, model, ordered = names(dat)), 'continuous')
})
