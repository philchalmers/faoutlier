context('obs.resid')

test_that('obs.resid run', {

    #Exploratory
    nfact <- 3
    ORresult <- obs.resid(holzinger, nfact)
    ORresult.outlier <- obs.resid(holzinger.outlier, nfact)
    expect_equal(ORresult$std_res[1:3], c(0.1793098, -0.7205698, -1.8080319),
                 tolerance = 1e-5)
    expect_is(ORresult, 'obs.resid')
    expect_is(ORresult.outlier, 'obs.resid')
    expect_is(plot(ORresult), 'trellis')
    expect_is(plot(ORresult.outlier), 'trellis')

    #-------------------------------------------------------------------
    suppressMessages(model <- sem::specifyModel(file='sem-model/sem-model.txt', quiet=TRUE))
    ORresult <- suppressWarnings(obs.resid(holzinger, model))
    ORresult.outlier <- suppressWarnings(obs.resid(holzinger.outlier, model))
    expect_equal(ORresult$std_res[1:3], c(0.2548177, -0.5300287, -1.8518586),
                 tolerance = 1e-5)
    expect_is(ORresult, 'obs.resid')
    expect_is(ORresult.outlier, 'obs.resid')
    expect_is(plot(ORresult), 'trellis')
    expect_is(plot(ORresult.outlier), 'trellis')

    #-------------------------------------------------------------------
    model <- 'F1 =~  Remndrs + SntComp + WrdMean
    F2 =~ MissNum + MxdArit + OddWrds
    F3 =~ Boots + Gloves + Hatchts'

    obs.resid2 <- obs.resid(holzinger, model, orthogonal=TRUE)
    obs.resid2.outlier <- obs.resid(holzinger.outlier, model, orthogonal=TRUE)
    expect_equal(ORresult$std_res[1:3], c(0.2548177, -0.5300287, -1.8518586),
                 tolerance = 1e-5)
    expect_is(obs.resid2, "obs.resid")
    expect_is(obs.resid2.outlier, "obs.resid")
    expect_is(plot(obs.resid2), 'trellis')
    expect_is(plot(obs.resid2.outlier), 'trellis')
})

test_that('obs.resid exploratory does not depend on the scale of the variables', {
    raw <- as.data.frame(holzinger) * 3 + 50
    expect_equal(unname(as.matrix(obs.resid(raw, 3)$std_res)),
                 unname(as.matrix(obs.resid(holzinger, 3)$std_res)), tolerance = 1e-4)
})

test_that('obs.resid with observed predictors', {
    dat <- as.data.frame(holzinger)
    model <- 'F1 =~ Remndrs + SntComp + WrdMean
    F1 ~ MissNum'
    res <- obs.resid(dat, model)
    expect_equal(colnames(res$std_res), c('Remndrs', 'SntComp', 'WrdMean'))
    # regression factor scores imply e = Theta Sigma^-1 (y - mean)
    mod <- lavaan::sem(model, dat)
    Sigma <- unclass(lavaan::fitted(mod)$cov)
    Theta <- unclass(lavaan::lavInspect(mod, 'est')$theta)
    e <- scale(as.matrix(dat[, rownames(Sigma)]), scale = FALSE) %*% solve(Sigma) %*% Theta
    expect_equal(unname(scale(res$res, scale = FALSE)[, 1:3]), unname(e[, 1:3]), tolerance = 1e-5,
                 check.attributes = FALSE)
})

test_that('obs.resid print', {
    res <- obs.resid(holzinger, 3)
    expect_gt(length(capture.output(out <- print(res))), 1)
    expect_equal(out[[1]], sum(res$std_res[1, ]^2))
})
