## One vs. all t-tests for each gene, as computed by
## scran::findMarkers(test.type = "t", pval.type = "all", full.stats = TRUE)
## for 2 groups. scran deprecated findMarkers() and pairwiseTTests() in
## Bioconductor 3.24 in favor of scrapper, whose scoreMarkers() reports other
## statistics (such as Cohen's d and AUC) without p-values. These are the same
## computations, so the results of findMarkers_1vAll() don't change.
##
## * Without `design`: Welch t-test of the target group vs. all other cells,
##   using the mean and variance of each group.
## * With `design`: a linear model with both groups and the `design`
##   covariates. The t-test of the target vs. the other cells uses the residual
##   variance.
##
## Returns a S4Vectors::DataFrame with the genes sorted by p-value and the
## columns `std.logFC` (or `logFC` if `std_lfc = FALSE`), `log.p.value`,
## `log.FDR`, and `logFC` if `std_lfc = TRUE` and `raw_logFC = TRUE`.
#' @importFrom scuttle fitLinearModel
#' @importFrom stats model.matrix pt
#' @noRd
.one_vs_all_t_test <- function(x, target, design = NULL,
    direction = c("up", "any", "down"), raw_logFC = FALSE) {
    direction <- match.arg(direction)
    ## Small variances are increased to avoid infinite t statistics, as
    ## scran does
    min_var <- 1e-8

    if (is.null(design)) {
        ## Mean and variance of each group: a linear model with only an
        ## intercept
        group_stats <- lapply(c(target = TRUE, other = FALSE), function(g) {
            n <- sum(target == g)
            fit <- scuttle::fitLinearModel(x[, target == g, drop = FALSE],
                design = matrix(1, nrow = n, ncol = 1)
            )
            list(n = n, mean = fit$coefficients[, 1], var = fit$variance)
        })
        n1 <- group_stats$target$n
        n0 <- group_stats$other$n
        if (n1 < 2L || n0 < 2L) {
            cli::cli_abort(c(
                "Each group needs at least 2 cells for the t-test.",
                "i" = "The target group has {n1} cell{?s} and the other group has {n0}."
            ))
        }
        lfc <- group_stats$target$mean - group_stats$other$mean
        ## Welch t-test
        err1 <- pmax(group_stats$target$var, min_var) / n1
        err0 <- pmax(group_stats$other$var, min_var) / n0
        err <- err1 + err0
        df <- err^2 / (err1^2 / (n1 - 1) + err0^2 / (n0 - 1))
        ## The standardized log fold change uses the pooled variance
        sd_lfc <- sqrt(((n1 - 1) * group_stats$target$var +
            (n0 - 1) * group_stats$other$var) / (n1 + n0 - 2))
    } else {
        if (nrow(design) != ncol(x)) {
            cli::cli_abort("{.code nrow(design)} must be equal to {.code ncol(x)}.")
        }
        ## Column 1 for the other cells and column 2 for the target cells
        full_design <- cbind(
            other = as.numeric(!target), target = as.numeric(target),
            design
        )
        fit <- scuttle::fitLinearModel(x, design = full_design)
        if (fit$residual.df <= 0L) {
            cli::cli_abort("There are no residual degrees of freedom to estimate the variance.")
        }
        sigma2 <- pmax(fit$variance, min_var)
        lfc <- fit$coefficients[, 2] - fit$coefficients[, 1]
        ## Variance of the target - other contrast, without sigma2
        contrast <- c(-1, 1, rep(0, ncol(design)))
        unscaled_var <- drop(crossprod(
            contrast,
            solve(crossprod(full_design), contrast)
        ))
        err <- unscaled_var * sigma2
        df <- fit$residual.df
        sd_lfc <- sqrt(sigma2)
    }

    t_stat <- lfc / sqrt(err)
    log_p <- switch(direction,
        up = stats::pt(t_stat, df = df, lower.tail = FALSE, log.p = TRUE),
        down = stats::pt(t_stat, df = df, lower.tail = TRUE, log.p = TRUE),
        any = pmin(0, log(2) + pmin(
            stats::pt(t_stat, df = df, lower.tail = TRUE, log.p = TRUE),
            stats::pt(t_stat, df = df, lower.tail = FALSE, log.p = TRUE)
        ))
    )

    std_lfc <- lfc / sd_lfc
    std_lfc[lfc == 0] <- 0

    result <- S4Vectors::DataFrame(
        std.logFC = std_lfc,
        log.p.value = log_p,
        log.FDR = .log_bh(log_p),
        row.names = rownames(x)
    )
    if (raw_logFC) result$logFC <- lfc
    result[order(log_p), , drop = FALSE]
}

## Benjamini-Hochberg adjustment of log p-values, returning log FDRs
#' @noRd
.log_bh <- function(log_p) {
    o <- order(log_p)
    adjusted <- log_p[o] + log(length(o) / seq_along(o))
    adjusted <- rev(cummin(rev(adjusted)))
    adjusted[o] <- adjusted
    adjusted
}
