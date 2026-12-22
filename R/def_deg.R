#' A DEG definition function
#'
#' This function creates a new variable indicating DEGs as -1, 0, 1 based on the
#' user-defined foldchange and p-value criteria
#' @param diffexp data.frame/data.table with differential expression results
#' @param pcriteria column name of the pvalue variable <strings>
#' @param foldchangecol column name of the foldchange variable <string>
#' @param pv pvalue threshold <double>
#' @param fc foldchange threshold <double>
#' @keywords DEG definition
#' @return \code{data.table/data.frame} with a new deg variable
#' @export
#' @examples
#' data(diffexplist)
#' diffexp <- def_deg(diffexplist[[1]], "pvalue", "Log2FC", 0.05, 0)
#' table(diffexp[['deg']])
def_deg <- function(diffexp, pcriteria, foldchangecol, pv, fc) {

    if(pcriteria == "pv") {
	
        stop("Oops! Sorry, could you please rename your pcriteria
	     variable?")

    } else if(foldchangecol == "fc") {
	
	 stop("Oops! Sorry, could you please rename your foldchangecol
	      variables")

    } else {

        dplyr::mutate(diffexp, 
	    deg = ifelse(as.numeric(!!as.name(pcriteria)) < pv 
			 & as.numeric(!!as.name(foldchangecol)) < (-1*fc), -1,
	          ifelse(as.numeric(!!as.name(pcriteria)) < pv 
			 & as.numeric(!!as.name(foldchangecol)) > fc, 1, 0)))
    }
}

#' Deprecated: use \code{def_deg()}
#'
#' \code{deg_def()} was renamed to \code{\link{def_deg}} in MetaVolcanoR
#' 1.0.3, matching the name used in the package description. It still works
#' but gives a deprecation warning and will be removed in a future version.
#' @inheritParams def_deg
#' @return \code{data.table/data.frame} with a new deg variable
#' @keywords internal
#' @export
deg_def <- function(diffexp, pcriteria, foldchangecol, pv, fc) {
    .Deprecated("def_deg", package = "MetaVolcanoR")
    def_deg(diffexp, pcriteria, foldchangecol, pv, fc)
}
