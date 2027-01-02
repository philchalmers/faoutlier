context('GOF')

test_that('GOF run', {

    #Exploratory
    nfact <- 3
    GOFresult <- GOF(holzinger, nfact, progress = FALSE)
    GOFresult.outlier <- GOF(holzinger.outlier, nfact, progress = FALSE)
    expect_equal(as.numeric(GOFresult[1:3]), c(-0.7431551, -0.3786938, -1.2646524),
                 tolerance=1e-5)
    expect_is(GOFresult, 'GOF')
    expect_is(GOFresult.outlier, 'GOF')
    expect_is(plot(GOFresult), 'trellis')
    expect_is(plot(GOFresult.outlier), 'trellis')

    #-------------------------------------------------------------------
    suppressMessages(model <- sem::specifyModel(file='sem-model/sem-model.txt', quiet=TRUE))
    GOFresult <- suppressWarnings(GOF(holzinger, model, progress = FALSE))
    GOFresult.outlier <- suppressWarnings(GOF(holzinger.outlier, model, progress = FALSE))
    expect_equal(as.numeric(GOFresult[1:3]), c(-4.945440, -1.943843, -3.330193),
                 tolerance=1e-5)
    expect_is(GOFresult, 'GOF')
    expect_is(GOFresult.outlier, 'GOF')
    expect_is(plot(GOFresult), 'trellis')
    expect_is(plot(GOFresult.outlier), 'trellis')

    #-------------------------------------------------------------------
    #Confirmatory with lavaan
    model <- 'F1 =~  Remndrs + SntComp + WrdMean
    F2 =~ MissNum + MxdArit + OddWrds
    F3 =~ Boots + Gloves + Hatchts'

    GOFresult <- GOF(holzinger, model, orthogonal=TRUE, progress = FALSE)
    expect_equal(as.numeric(GOFresult[1:3]), c(-4.984276, -1.952360, -3.352713),
                 tolerance=1e-5)
    GOFresult <- GOF(holzinger.outlier, model, orthogonal=TRUE, progress = FALSE)
    expect_is(GOFresult, 'GOF')
    expect_is(GOFresult.outlier, 'GOF')
    expect_is(plot(GOFresult), 'trellis')
    expect_is(plot(GOFresult.outlier), 'trellis')
})

test_that('GOF categorical', {
    cut <- seq(-.25, .25, length.out=ncol(holzinger.outlier))
    dat <- holzinger.outlier
    for(i in 1:length(cut))
        dat[,i] <- ifelse(holzinger.outlier[,i] < cut[i], 0, 1)

    dat <- as.data.frame(dat)
    model <- 'F1 =~  Remndrs + SntComp + WrdMean
    F2 =~ MissNum + MxdArit + OddWrds
    F3 =~ Boots + Gloves + Hatchts'

    GOFresult <- suppressWarnings(GOF(dat, model, progress=FALSE, orthogonal=TRUE, ordered=colnames(dat)))
    expect_is(GOFresult, 'GOF')
    expect_equal(head(as.numeric(GOFresult)),
                 c(0.6629545, -17.2955864,  -8.0069887, -17.2955864,  -7.9910165, -13.3094968),
                 tolerance = 1e-3)
})

test_that('GOF mirt', {
    data(LSAT7, package = 'mirt')
    dat <- mirt::expand.table(LSAT7)
    model <- mirt::mirt.model('F = 1-5')
    GOFresult <- GOF(dat, model, progress=FALSE, TOL=1e-8)
    expect_is(GOFresult, 'GOF')
    expect_is(plot(GOFresult), 'trellis')

    # equivalent to fitting the model without the case. Pattern 3 has only one case
    fullG2 <- GOF(dat, model, M2=FALSE, progress=FALSE, TOL=1e-8)
    expect_true(all(is.finite(fullG2)))
    X2 <- function(mod){
        ret <- mirt::M2(mod, calcNull=FALSE)
        ret[[if('X2' %in% names(ret)) 'X2' else 'M2']]
    }
    G2 <- function(mod) mirt::extract.mirt(mod, 'G2')
    full <- mirt::mirt(dat, model, verbose=FALSE, TOL=1e-8)
    patterns <- mirt::mirt(dat, model, large='return')$tabdata2
    for(i in 1:3){
        row <- which(colSums(t(dat) != patterns[i, ]) == 0)[1]
        sub <- mirt::mirt(dat[-row, ], model, verbose=FALSE, TOL=1e-8)
        expect_equal(GOFresult[[i]], X2(sub) - X2(full), tolerance=1e-3)
        expect_equal(fullG2[[i]], G2(sub) - G2(full), tolerance=1e-3)
    }
})

test_that('GOF print', {
    GOFresult <- GOF(holzinger, 3, progress = FALSE)
    capture.output(out <- print(GOFresult))
    expect_equal(nrow(out), 10)
    expect_equal(rownames(out)[1], names(which.max(abs(unclass(GOFresult)))))
    capture.output(out <- print(GOFresult, ncases = 500))
    expect_equal(nrow(out), nrow(holzinger))
})

test_that('GOF agrees with refitting the original lavaan syntax', {
    dat <- as.data.frame(holzinger)
    X2 <- function(mod) lavaan::lavInspect(mod, 'test')[[1]]$stat
    check <- function(model, ...){
        res <- GOF(dat, model, progress = FALSE, ...)
        full <- X2(lavaan::sem(model, dat, ...))
        for(i in 1:3)
            expect_equal(res[[i]], X2(lavaan::sem(model, dat[-i, ], ...)) - full, tolerance = 1e-5)
    }
    check('F1 =~ Remndrs + SntComp + WrdMean
           F1 ~ MissNum + Boots')
    check('F1 =~ Remndrs + a*SntComp + a*WrdMean + MissNum', std.lv = TRUE, missing = 'ml')
})

test_that('sem models with incomplete data', {
    dat <- as.data.frame(holzinger)[1:30, 1:4]
    dat[1, 1] <- dat[7, 4] <- NA
    model <- sem::specifyModel(text = 'F1 -> Remndrs, l1
        F1 -> SntComp, l2
        F1 -> WrdMean, l3
        F1 -> MissNum, l4
        F1 <-> F1, NA, 1
        Intercept -> Remndrs, i1
        Intercept -> SntComp, i2
        Intercept -> WrdMean, i3
        Intercept -> MissNum, i4', quiet = TRUE)
    lmodel <- 'F1 =~ Remndrs + SntComp + WrdMean + MissNum'
    for(fun in list(GOF, LD)){
        suppressMessages(res <- suppressWarnings(
            fun(dat, model, progress = FALSE, na.action = na.pass, raw = TRUE, fixed.x = 'Intercept')))
        expect_equal(as.numeric(res), as.numeric(fun(dat, lmodel, progress = FALSE, missing = 'ml')),
                     tolerance = 1e-2)
    }

    # without intercepts only the complete rows are used
    model <- suppressMessages(sem::specifyModel(text = 'F1 -> Remndrs, l1
        F1 -> SntComp, l2
        F1 -> WrdMean, l3
        F1 -> MissNum, l4
        F1 <-> F1, NA, 1', quiet = TRUE))
    for(fun in list(GOF, LD)){
        expect_warning(res <- fun(dat, model, progress = FALSE), 'incomplete rows')
        expect_equal(as.numeric(res[c(1, 7)]), c(0, 0))
        expect_equal(res[-c(1, 7)], unclass(fun(na.omit(dat), model, progress = FALSE)), tolerance = 1e-5)
    }
})
