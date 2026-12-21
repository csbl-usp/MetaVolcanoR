context("ggplot2 objects as outputs of MetaVolcanoR")

data(diffexplist)

test_that("MetaVolcano outputs are MetaVolcano valid objects", {
    
    mv <- votecount_mv(diffexplist)
    expect_is(mv, "MetaVolcano")
    expect_is(mv@MetaVolcano, "gg")

    mv <- combining_mv(diffexplist)
    expect_is(mv, "MetaVolcano")
    expect_is(mv@MetaVolcano, "gg")

    mv <- rem_mv(diffexplist)
    expect_is(mv, "MetaVolcano")
    expect_is(mv@MetaVolcano, "gg")

})

test_that("remodel() passes the test argument to metafor", {

    g <- data.frame(Symbol = "X", Log2FC_1 = 1.2, Log2FC_2 = 0.8,
                    Log2FC_3 = 1.0, vi_1 = 0.01, vi_2 = 0.1, vi_3 = 0.05)
    z <- remodel(g, "Log2FC", "vi")
    k <- remodel(g, "Log2FC", "vi", test = "knha")
    expect_equal(z$randomSummary, k$randomSummary)
    expect_gt(k$randomP, z$randomP)
    expect_error(remodel(g, "Log2FC", "vi", test = "t"))

})

test_that("feature barplot maps colours to the right categories", {

    dx <- lapply(diffexplist, function(...) deg_def(..., "pvalue",
                                                    "Log2FC", 0.05, 0))
    bd <- set_degbar_data(dx)
    expect_equal(levels(bd$Regulation), c("Up", "Unperturbed", "Down"))
    gg <- draw_featurebar(bd, colors = c("blue", "grey", "red"))
    d <- ggplot2::ggplot_build(gg)$data[[1]]
    first <- d[d$x == 1, ]
    expect_equal(first$count[first$fill == "red"],
                 sum(dx[[1]]$deg == 1))
    expect_equal(first$count[first$fill == "blue"],
                 sum(dx[[1]]$deg == -1))

})
