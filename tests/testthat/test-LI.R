context('LI')

model <- 'F1 =~  Remndrs + SntComp + WrdMean
F2 =~ MissNum + MxdArit + OddWrds
F3 =~ Boots + Gloves + Hatchts'

test_that('LI run', {
    suppressMessages(semmodel <- sem::specifyModel(file='sem-model/sem-model.txt', quiet=TRUE))
    res.sem <- LI(holzinger, semmodel)
    res <- LI(holzinger, model, orthogonal=TRUE)
    # scores and information are computed independently for these packages
    expect_equal(res.sem$curvature, res$curvature, tolerance = 1e-4)
    expect_equal(res.sem$conformal, res$conformal, tolerance = 1e-4)
    expect_equal(abs(res.sem$direction), abs(res$direction), tolerance = 1e-3)
    expect_true(all(res$conformal >= 0 & res$conformal <= 1))
    expect_equal(sum(res$direction^2), 1)

    # approximates the case deletion statistics
    LDres <- LD(holzinger, model, orthogonal=TRUE, progress=FALSE)
    expect_gt(cor(res$curvature, LDres, method='spearman'), .99)
    gCDres <- gCD(holzinger, model, orthogonal=TRUE, progress=FALSE)
    expect_gt(cor(res$curvature, gCDres$gCD, method='spearman'), .99)

    expect_is(plot(res), 'trellis')
    expect_is(plot(res, type = 'direction'), 'trellis')
    capture.output(out <- print(res, ncases = 4))
    expect_equal(nrow(out), 4L)
})

test_that('LI exploratory', {
    res <- LI(holzinger.outlier, 3)
    expect_equal(which.max(res$curvature), 1L)
    # invariant to the scale of the variables
    dat <- as.data.frame(t(t(holzinger.outlier) * 1:9 + 9:1))
    expect_equal(LI(dat, 3)$curvature, res$curvature, tolerance = 1e-4)

    # compare to the change in the likelihood for a small change in the weight of a case
    N <- nrow(holzinger)
    z <- scale(holzinger) * sqrt(N / (N - 1))
    displace <- function(w){
        S <- crossprod(z * sqrt(w)) / sum(w)
        fa <- factanal(covmat=S, factors=3, rotation='none', control=list(opt=list(factr=10)))
        s <- sqrt(diag(S))
        Sigma <- outer(s, s) * (tcrossprod(fa$loadings) + diag(fa$uniquenesses))
        -2 * sum(mvtnorm::dmvnorm(z, sigma=Sigma, log=TRUE))
    }
    weight <- function(x) replace(rep(1, N), 74, x)
    curvature <- (displace(weight(.95)) + displace(weight(1.05)) - 2*displace(weight(1))) / .05^2
    expect_equal(LI(holzinger, 3)$curvature[74], curvature, tolerance = .01)
})

test_that('LI constraints and missing data', {
    path <- 'F1 =~  Remndrs + a*SntComp + a*WrdMean
    F1 ~ MissNum + MxdArit'
    LDres <- LD(holzinger, path, progress=FALSE)
    expect_gt(cor(LI(holzinger, path)$curvature, LDres, method='spearman'), .99)

    dat <- holzinger
    dat[5, 1:3] <- NA
    expect_error(LI(dat, 3), 'complete')
    res <- LI(dat, model)
    expect_equal(which(is.na(res$curvature)), 5L)
    expect_equal(res$curvature[-5], LI(dat[-5, ], model)$curvature, tolerance = 1e-4)
    expect_false(anyNA(LI(dat, model, missing='ml')))
    expect_error(LI(holzinger, model, estimator='ULS'), 'maximum likelihood')
})

test_that('LI mirt', {
    data(LSAT7, package='mirt')
    dat <- mirt::expand.table(LSAT7)
    mod <- mirt::mirt.model('F = 1-5')
    res <- LI(dat, mod)
    expect_equal(nrow(res), nrow(dat))
    LDres <- LD(dat, mod, progress=FALSE)
    pattern <- function(x) apply(x, 1, paste, collapse='')
    tab <- mirt::extract.mirt(mirt::mirt(dat, mod, verbose=FALSE), 'tabdata')
    expect_gt(cor(res$curvature[match(pattern(tab), pattern(dat))], LDres), .99)
})
