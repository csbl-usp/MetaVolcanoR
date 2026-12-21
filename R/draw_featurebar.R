#' A function for feature barplot visualization
#'
#' This function visualize as barplots the number of features across the input
#' studies
#' @param degbar_data output of the \code{set_degbar_data()} function
#'        <data.fram/data.table>
#' @param colors vector of three colors in the order c(down, neutral, up), the
#'        same order used by \code{votecount_mv()} and \code{combining_mv()}.
#'        A named vector with names \code{down}, \code{neutral} and \code{up}
#'        is also accepted, in any order
#' @keywords draw feature barplot
#' @return \code{ggplot2} object
#' @export
#' @examples
#' data(diffexplist)
#' diffexp <- lapply(diffexplist, function(...) deg_def(..., "pvalue",
#'            "Log2FC", 0.05, 0))
#' bardat <- set_degbar_data(diffexp)
#' gg <- draw_featurebar(bardat)
#' plot(gg)
draw_featurebar <- function(degbar_data,
                            colors = c("#083e46", "grey90", "#811820")) {

    if(length(colors) != 3) {
        stop("Oops! 'colors' must have three colors: c(down, neutral, up)")
    }
    if(!is.null(names(colors)) &&
       all(c("down", "neutral", "up") %in% names(colors))) {
        colors <- colors[c("down", "neutral", "up")]
    }
    # map each colour to its category by name, so the legend can never be
    # paired with the wrong colour
    fill_values <- c("Down"        = unname(colors[1]),
                     "Unperturbed" = unname(colors[2]),
                     "Up"          = unname(colors[3]))

    degbar_data[["Regulation"]] <- factor(degbar_data[["Regulation"]],
                                          levels = c("Up", "Unperturbed",
                                                     "Down"))

    ggplot(degbar_data, aes(dataset)) +
        geom_bar(aes(fill = Regulation)) +
        theme_classic() +
        theme(panel.border= element_blank()) +
        theme(axis.text.x = element_text(angle=90, vjust = 0.5)) +
        theme(axis.line.x = element_line(color="black", linewidth = 0.6,
					 lineend = "square"),
              axis.line.y = element_line(color="black", linewidth = 0.6,
					 lineend = "square")) +
        guides(colour = guide_colorbar()) +
        labs(x = "Datasets",
             y = "Number of features") +
        scale_fill_manual(values = fill_values, drop = FALSE) +
        scale_x_discrete(labels=substr(unique(degbar_data[['dataset']]), 0, 30))
}
