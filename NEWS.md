# Changes in version 0.7.8

- `LD()` now uses the same definition for every type of model: twice the difference between the
  complete-sample log-likelihoods at the estimates with and without the case. Previously only exploratory
  models did so; lavaan and mirt models used the log-likelihood of the reduced data, and sem models the
  change in the model chi-square. Values for these models are now non-negative and are not comparable to
  earlier versions. lavaan estimators without a likelihood now give an error

- `GOF()` with mirt models and `M2 = TRUE` (the default) now removes the case from the data used by
  `mirt::M2()`. Previously only the parameter estimates changed, so the distances were incorrect

- `GOF()` with mirt models and `M2 = FALSE` no longer returns `Inf` for response patterns observed once

- support the renamed `X2` column in `mirt::M2()` (mirt 1.50)

- `LD()` and `obs.resid()` for exploratory models now standardize the variables, as the factor solution
  is in the correlation metric. Previously results were only sensible for standardized data

- `gCD()` and `forward.search()` now support lavaan models with equality constraints

- `gCD()` no longer fails when a cluster is defined and `progress = TRUE`

- `print()` for `gCD()` results now matches the DFBETAS to the correct cases, and `print()` for `GOF()`
  and `LD()` results returns `ncases` rows instead of `ncases + 2`

- `forward.search()` passes `...` to `obs.resid()` when `criteria` contains `'res'`

- lavaan results are extracted with `lavInspect()` and `lavTech()` rather than from internal slots

# Changes in version 0.7

- `forward.search()` now throws an error when no unique base set can be found (occurs when the defined 
  model is exactly identified, and therefore perfectly fits the data)

- added a `progress` argument to `gCD()`, `LD()`, and `GOF()` to print the progress of the iterations

# Changes in version 0.5

  - several orgainizational overahauls

  - split LD() into LD() and GOF() for better clarity

  - avoid masking lavaan::sem with sem::sem

# Changes in version 0.4

  - better use of the parallel package for faster computing in most functions (most notably
  in the forward.search implementation)

  - numerical tests added for better package stability

  - more flexible passing of lavaan-type models and other functions used within the package