#' A function to model foldchange variance along several studies

#' This function calculate the REM-summary fold-change
#' @param gene named vector with foldchanges and variances <vector<
#' @param foldchangecol the column name of the foldchange variable <string>
#' @param vcol name of the fold change variance variable <string>
#' @param test test for the summary effect, passed to \code{metafor::rma()}:
#'        \code{"z"} (default, standard normal) or \code{"knha"}
#'        (Hartung-Knapp-Sidik-Jonkman adjustment, t distribution with k - 1
#'        degrees of freedom). See \code{\link{rem_mv}} <string>
#' @keywords REM summary
#' @return \code{data.frame} with REM results for a gene, including the
#'         between-study variance (\code{het_tau2}) and the percentage of
#'         total variability due to heterogeneity (\code{het_I2}, 0-100)
#' @export
#' @examples
#' g <- data.frame('Symbol'="XGENE", 'Log2FC_1'=1.2, 'Log2FC'=0.8,
#'                 'vi_1'=0.01, 'vi_2'=0.1)
#' remodel(g, 'Log2FC', 'vi')
#' remodel(g, 'Log2FC', 'vi', test = "knha")
remodel <- function(gene, foldchangecol, vcol, test = c("z", "knha")) {

    test <- match.arg(test)

    fc <- as.numeric(dplyr::select(gene, matches(foldchangecol)))
    fc <- fc[which(!is.na(fc))]
    v <- as.numeric(dplyr::select(gene, matches(vcol)))
    v <- v[which(!is.na(v))]

    # compute random effect model for the fold-changes and its variace
    random <- tryCatch({ metafor::rma(fc, v, method="REML", test=test) },
                     error = function(e){ return(e) })

    # Increase iterations in case Fisher scoring algorithm doesn't converge
    if(any(is(random) == 'simpleError')) {
        random <- tryCatch({metafor::rma(fc, v, method="REML", test=test,
                                      control = list(maxiter = 2000,
						     stepadj = 0.5))},
                       error = function(e){ print(e); return(e) })
    }

    # If metafor is still returning error, give up and register line for gene
    if(any(is(random) == 'simpleError')) {
        df_res <- data.frame(signcon = length(which(fc>0))-length(which(fc<0)),
			 ntimes = length(fc != 0),
                         randomSummary = NA,
                         randomSE = NA,
                         randomCi.lb = NA,
                         randomCi.ub = NA,
                         randomP = NA,
                         het_QE = NA,
                         het_QEp = NA,
                         het_QM = NA,
                         het_QMp = NA,
                         het_tau2 = NA,
                         het_I2 = NA,
                         error = TRUE)
    } else {
        df_res <- data.frame(signcon = length(which(fc>0))-length(which(fc<0)),
			 ntimes = length(fc != 0),
			 randomSummary = as.numeric(random$beta),
                         randomSE = random$se,
                         randomCi.lb = random$ci.lb,
                         randomCi.ub = random$ci.ub,
                         randomP = random$pval,
                         het_QE = random$QE,
                         het_QEp = random$QEp,
                         het_QM = random$QM,
                         het_QMp = random$QMp,
                         het_tau2 = random$tau2,
                         het_I2 = random$I2,
                         error = FALSE)
    }
    return(df_res)
}
