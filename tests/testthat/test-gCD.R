context('gCD')

test_that('gCD run', {

    #Exploratory
    nfact <- 3
    gCDresult <- gCD(holzinger, nfact, progress = FALSE, vcov_drop = TRUE)
    gCDresult.outlier <- gCD(holzinger.outlier, nfact, progress = FALSE)
    expect_is(gCDresult, 'gCD')
    expect_is(plot(gCDresult), 'trellis')
    expect_is(gCDresult.outlier, 'gCD')
    expect_is(plot(gCDresult.outlier), 'trellis')
    expect_equal(as.numeric(gCDresult$gCD[1:3]), c(0.0020993686, 0.0008613305, 0.0013162123) * 100/2, tolerance=1e-5)
    gCDresult <- gCD(holzinger, nfact, progress = FALSE)
    expect_equal(as.numeric(gCDresult$gCD[1:3]), c(0.0022232819, 0.0008943396, 0.0012875196) * 101/2, tolerance=1e-5)

    #-------------------------------------------------------------------
    suppressMessages(model <- sem::specifyModel(file='sem-model/sem-model.txt', quiet=TRUE))
    gCDresult <- suppressWarnings(gCD(holzinger, model, progress = FALSE, vcov_drop = TRUE))
    gCDresult.outlier <- suppressWarnings(gCD(holzinger.outlier, model, progress = FALSE, , vcov_drop = TRUE))
    expect_is(gCDresult, 'gCD')
    expect_is(plot(gCDresult), 'trellis')
    expect_is(gCDresult.outlier, 'gCD')
    expect_is(plot(gCDresult.outlier), 'trellis')
    expect_equal(as.numeric(gCDresult$gCD[1:3]), c(0.14419229, 0.04918079, 0.42079870), tolerance=1e-5)

    #-------------------------------------------------------------------
    #Confirmatory with lavaan
    model <- 'F1 =~  Remndrs + SntComp + WrdMean
    F2 =~ MissNum + MxdArit + OddWrds
    F3 =~ Boots + Gloves + Hatchts'

    gCDresult <- gCD(holzinger, model, orthogonal=TRUE, progress = FALSE, vcov_drop = TRUE)
    gCDresult.outlier <- gCD(holzinger.outlier, model, orthogonal=TRUE, progress = FALSE, vcov_drop = TRUE)
    expect_equal(as.numeric(gCDresult.outlier$gCD[1:3]), c(36.67371343, 0.05034515, 0.34999495),
                 tolerance = 1e-5)
    expect_is(gCDresult, 'gCD')
    expect_is(plot(gCDresult), 'trellis')
    expect_is(gCDresult.outlier, 'gCD')
    expect_is(plot(gCDresult.outlier), 'trellis')
})

test_that('gCD categorical', {
    set.seed(1234)
    cut <- rnorm(ncol(holzinger.outlier), 0 , .25)
    dat <- holzinger.outlier
    for(i in 1:length(cut))
        dat[,i] <- ifelse(holzinger.outlier[,i] < cut[i], 0, 1)

    dat <- as.data.frame(dat)
    model <- 'F1 =~  Remndrs + SntComp + WrdMean
    F2 =~ MissNum + MxdArit + OddWrds
    F3 =~ Boots + Gloves + Hatchts'

    gCDresult <- suppressWarnings(gCD(dat, model, orthogonal=TRUE, progress = FALSE,
                                      vcov_drop = TRUE, ordered=colnames(dat)))
    expect_is(gCDresult, 'gCD')
    expect_equal(as.numeric(head(gCDresult$gCD)), c(0.45389878, 0.11746119, 0.15885323, 0.07169155, 0.30643962, 0.15728745),
                 tolerance = 1e-2)

    #model <- mirt::mirt.model('F1 = 1-3
    #                         F2 = 4-6
    #                         F3 = 7-9')
    #gCDresult2 <- suppressWarnings(gCD(dat, model))

})


test_that('gCD equality constraints', {
    rest <- '
    F2 =~ MissNum + MxdArit + OddWrds
    F3 =~ Boots + Gloves + Hatchts'
    labels <- paste('F1 =~ Remndrs + a*SntComp + a*WrdMean', rest)
    res <- gCD(holzinger, labels, progress = FALSE)
    expect_true(all(is.finite(res$gCD)) && all(res$gCD > 0))

    # a duplicated parameter must not change the distance
    V <- crossprod(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 1), 3))
    d <- c(.3, -.2, .5)
    K <- rbind(diag(3), c(0, 1, 0))
    quad_form <- faoutlier:::quad_form
    expect_equal(quad_form(d, V), drop(t(d) %*% solve(V) %*% d))
    expect_equal(quad_form(drop(K %*% d), K %*% V %*% t(K)), quad_form(d, V))
})

test_that('gCD print', {
    res <- gCD(holzinger, 3, progress = FALSE)
    rownames(res$dfbetas) <- names(res$gCD)
    capture.output(out <- print(res, ncases = 5, DFBETAS = TRUE))
    expect_equal(out$dfbetas, res$dfbetas[rownames(out$gCD), ])
})

test_that('gCD runs in parallel with a progress bar', {
    serial <- gCD(holzinger, 3, progress = FALSE)
    setCluster(2)
    on.exit(setCluster(remove = TRUE))
    capture.output(par <- gCD(holzinger, 3, progress = TRUE))
    expect_equal(par$gCD, serial$gCD)
})

test_that('gCD exploratory standard errors agree with simulation', {
    set.seed(1)
    L <- cbind(rep(c(.8, 0), each = 4), rep(c(0, .7), each = 4))
    S <- tcrossprod(L)
    diag(S) <- 1
    N <- 300
    psi <- replicate(300, faoutlier:::mlfact(cor(mvtnorm::rmvnorm(N, sigma = S)), 2)$par)
    dat <- as.data.frame(mvtnorm::rmvnorm(N, sigma = S))
    res <- gCD(dat, 2, progress = FALSE)
    # DFBETAS = (theta - theta_i) / SE
    full <- faoutlier:::mlfact(cor(dat), 2)$par
    SE <- (full - faoutlier:::mlfact(cor(dat[-1, ]), 2)$par) / res$dfbetas[1, ]
    expect_equal(mean(SE / apply(psi, 1, sd)), 1, tolerance = .2)
})

test_that('gCD labels cases', {
    expect_equal(names(gCD(unname(as.matrix(holzinger)), 3, progress = FALSE)$gCD),
                 as.character(seq_len(nrow(holzinger))))
})
