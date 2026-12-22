#' A function setting data format for DEG barplot visualization
#'
#' This function summarize the variable deg from the def_deg() function to
#' visualize as barplots the number of DEGs per input study
#' @param diffexp list of data.frame/data.table (s) output of the def_deg()
#'        function <list>
#' @keywords set DEG barplot data format
#' @return \code{data.frame} DEG by input, with a \code{Regulation} factor
#'         whose levels are \code{"Up"}, \code{"Unperturbed"} and
#'         \code{"Down"}
#' @export
#' @examples
#' data(diffexplist)
#' diffexp <- lapply(diffexplist, function(...) def_deg(..., "pvalue",
#'            "Log2FC", 0.05, 0))
#' bardat <- set_degbar_data(diffexp)
#' head(bardat, 3)
set_degbar_data <- function(diffexp) {
  deg_sum <- lapply(names(diffexp), function(dename) {
    sdiffexp <- diffexp[[dename]]
    # use the 'deg' column created by def_deg() (exact name, so that other
    # columns containing "deg" in their names are never picked up)
    degcol <- sdiffexp[["deg"]]
    deg_sum <- rep("Unperturbed", nrow(sdiffexp))
    deg_sum[which(degcol == -1)] <- "Down"
    deg_sum[which(degcol ==  1)] <- "Up"
    data.frame('dataset' = rep(dename, nrow(sdiffexp)),
               'Regulation' = deg_sum)
  })
  res <- Reduce(rbind, deg_sum)
  res[["Regulation"]] <- factor(res[["Regulation"]],
                                levels = c("Up", "Unperturbed", "Down"))
  res
}
