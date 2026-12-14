# DeconvoBuddies 1.6.1

* This release version now has the same code as the development version
1.7.3, with the changes listed below for versions 1.7.1 to 1.7.3. It also
includes earlier changes from GitHub that were not in Bioconductor when the
RELEASE_3_24 branch was created: `plot_marker_express_ALL()` now warns about
cell types missing from `stats` and skips them, instead of stopping with an
error.

# DeconvoBuddies 1.7.3

BUG FIXES

* `findMarkers_1vAll()` no longer uses `scran::findMarkers()`, which `scran`
deprecated in Bioconductor 3.24 in favor of `scrapper::scoreMarkers.se()`.
Calling it led to one deprecation warning for `scran::pairwiseTTests()` per
cell type, which `R CMD check` reported as a WARNING in the examples. The
`scrapper` functions report other statistics (such as Cohen's d and AUC) without
p-values, so `findMarkers_1vAll()` now computes the same t-tests itself, using
`scuttle::fitLinearModel()` when `mod` is provided. The results are the same as
before (up to numerical precision) and `scran` is no longer a dependency.
Setting `raw_logFC = TRUE` no longer doubles the run time.

# DeconvoBuddies 1.7.2

SIGNIFICANT USER-VISIBLE CHANGES

* `DeconvoBuddies` now uses `cli` and `rlang` for its error, warning, and other
messages, following the tidyverse style, as done in `biocthis` for
<https://github.com/lcolladotor/biocthis/issues/47>. The warning of
`get_mean_ratio()` about cell types with fewer than 10 cells now lists them.

# DeconvoBuddies 1.7.1

MINOR IMPROVEMENTS

* Updated the GitHub Actions workflow with `biocthis::use_bioc_github_action()`
from `biocthis` version 1.25.24, keeping the lines specific to `DeconvoBuddies`.
* Added the R-universe GitHub Actions workflow with
`biocthis::use_bioc_runiverse_action()`. It runs the same build, check, and
`BiocCheck` steps that R-universe runs for Bioconductor packages. The `README`
now has two R-universe badges: one for the Bioconductor R-universe checks at
<https://bioc.r-universe.dev/DeconvoBuddies> and one for the results of this workflow.
* The `URL` field of `DESCRIPTION` and `_pkgdown.yml` now include the URL of
the documentation website, as `pkgdown::check_pkgdown()` requires.

# DeconvoBuddies 1.3.4

NEW FEATURE

Increased flexibility with `plot_marker_express_ALL`

# DeconvoBuddies 1.3.3

NEW FEATURE

* `plot_gene_express()` now has option to add label points with parameter `label_points`.

# DeconvoBuddies 1.3.2

NEW FEATURES

* `findMarkers_1vAll()` now only returns standardized log fold-change values, which cuts default run time roughly in half. A new parameter `raw_logFC` has been added; when `TRUE`, it yields the old behavior of returning both versions of the log fold-change.
* `findMarkers_1vAll()` can now be parallelized with near-linear speedup via a new `BPPARAM` parameter.

# DeconvoBuddies 1.3.1

NEW FEATURES

* `get_mean_ratio()` has a new `BPPARAM` parameter allowing parallelization. Run time without parallelization was also marginally improved.

# DeconvoBuddies 1.1.5

BUG FIXES

Correct (est_prop/est_prop_test) data usage after changes in v1.1.4

# DeconvoBuddies 1.1.4

BUG FIXES

Package `BisqueRNA` is no longer a suggested dependency (no longer available on 
CRAN). 

Vignette "Deconvolution Benchmark in Human DLPFC" now loads pre-computed 
`est_prop` data instead of running Bisque deconvolution.

# DeconvoBuddies 1.1.3

NEW FEATURES

* `plot_gene_express()` now has the option to use "free_y" axis.

# DeconvoBuddies 1.1.2

NEW FEATURES

* `plot_gene_express()` now has the option to change `plot_type` to 'violin' or
'boxplot'

# DeconvoBuddies 1.1.1

BUG FIXES

* `get_mean_ratio()` was initially coercing sparse matrices into in memory
matrices. We resolved this by using `MatrixGenerics::rowMeans()` and
`MatrixGenerics::rowMedians()`. This issue was reported by @cyntsc.

# DeconvoBuddies 0.99.0

NEW FEATURES

* Initial version of `DeconvoBuddies` that introduces the _Mean Ratio_
method for identifying cluster marker genes as implemented in
`get_mean_ratio()`. This method is described in more detail at
<https://doi.org/10.1101/2024.02.09.579665>. This package also provides a
wrapper to `scran::findMarkers()` for identifying marker genes expressed in
one cluster compared to all remaining ones. See `findMarkeres_1vAll()` for more
details. Additionally, `DeconvoBuddies` provides plotting functions for
visualizing gene expression as violin plots across different clusters. These
plots are much smaller in size compared to other ones you can make with 
`scater::plotExpression()`. See `plot_gene_express()`, `plot_marker_express()`,
and related functions.
