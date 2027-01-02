context('forward.search')

test_that('forward.search run', {
    set.seed(1234)

    #Exploratory
    nfact <- 3
    FS <- forward.search(holzinger, nfact, print.messages = FALSE, )
    expect_is(FS, 'forward.search')
    expect_is(plot(FS), 'trellis')
    expect_equal(FS$GOF[c(1, length(FS$GOF))], c(6.079796, 26.293829), tolerance = 1e-5)

    #-------------------------------------------------------------------
    suppressMessages(model <- sem::specifyModel(file='sem-model/sem-model.txt', quiet=TRUE))
    FS.outlier <- suppressWarnings(forward.search(holzinger.outlier, model, print.messages = FALSE))
    expect_is(FS.outlier, 'forward.search')
    expect_is(plot(FS.outlier), 'trellis')
    expect_equal(FS.outlier$GOF[c(1, length(FS.outlier$GOF))],
                 c(25.69686, 161.01480), tolerance = 1e-5)

    #---- lavaan
    model <- 'F1 =~  Remndrs + SntComp + WrdMean
    F2 =~ MissNum + MxdArit + OddWrds
    F3 =~ Boots + Gloves + Hatchts'
    FS.outlier <- forward.search(holzinger.outlier, model, print.messages = FALSE, n.subsets = 200,
                                 p.base = .7)
    expect_is(FS.outlier, 'forward.search')
    expect_is(plot(FS.outlier), 'trellis')
    expect_equal(FS.outlier$GOF[c(1, length(FS.outlier$GOF))],
                 c(29.22207, 111.39844), tolerance = 1e-5)

})

test_that('forward.search statistics', {
    set.seed(1)
    dat <- as.data.frame(holzinger)[1:30, ]
    model <- 'F1 =~  Remndrs + SntComp + WrdMean
    F2 =~ MissNum + MxdArit + OddWrds'
    res <- forward.search(dat, model, n.subsets = 5, p.base = .95, print.messages = FALSE)
    mod <- lavaan::sem(model, dat)
    expect_equal(tail(res$RMR, 1), as.numeric(lavaan::fitMeasures(mod, 'rmr')), tolerance = 1e-5)
    expect_equal(tail(res$GOF, 1), as.numeric(lavaan::fitMeasures(mod, 'chisq')), tolerance = 1e-5)
    expect_equal(plot(res, ylab = 'X')$ylab, 'X')
    expect_error(forward.search(dat[,1:4], 3, n.subsets = 5, print.messages = FALSE), 'No unique')
    expect_error(forward.search(dat, model, criteria = 'typo'))
})
