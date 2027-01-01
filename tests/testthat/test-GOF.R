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
        expect_equal(GOFresult[i], X2(sub) - X2(full), tolerance=1e-3)
        expect_equal(fullG2[i], G2(sub) - G2(full), tolerance=1e-3)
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
