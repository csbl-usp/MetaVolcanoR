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

    dx <- lapply(diffexplist, function(...) def_deg(..., "pvalue",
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

test_that("def_deg() classifies features and deg_def() is a deprecated alias", {

    d <- def_deg(diffexplist[[1]], "pvalue", "Log2FC", 0.05, 0)
    expect_true(all(d$deg %in% c(-1, 0, 1)))
    expect_equal(sum(d$deg == 1),
                 sum(d$pvalue < 0.05 & d$Log2FC > 0))
    expect_warning(d_old <- deg_def(diffexplist[[1]], "pvalue", "Log2FC",
                                    0.05, 0), "def_deg")
    expect_identical(d_old, d)

})

test_that("rem_mv() and combining_mv() report FDR-adjusted p-values", {

    rem <- suppressWarnings(rem_mv(diffexplist, outputfolder = tempdir()))
    mr <- rem@metaresult
    ok <- !mr$error
    expect_equal(mr$randomP.adjust[ok], p.adjust(mr$randomP[ok], "BH"))
    expect_true(all(c("randomSE", "signcon") %in% colnames(mr)))

    comb <- suppressWarnings(combining_mv(diffexplist,
                                          outputfolder = tempdir()))
    cr <- comb@metaresult
    expect_equal(cr$metap.adjust, p.adjust(cr$metap, "BH"))
    expect_error(rem_mv(diffexplist, fdr_method = "xyz"), "fdr_method")

})

test_that("enrichment_mv() runs on a REM result with user gene sets", {

    skip_if_not_installed("fgsea")
    rem <- suppressWarnings(rem_mv(diffexplist, outputfolder = tempdir()))
    mr <- rem@metaresult[!is.na(rem@metaresult$randomSummary), ]
    mr <- mr[order(-mr$randomSummary), ]
    set.seed(1)
    pw <- list(setA = sample(mr$Symbol, 50), setB = sample(mr$Symbol, 80),
               topUp = head(mr$Symbol, 40))
    en <- suppressWarnings(suppressMessages(enrichment_mv(rem, pathways = pw)))
    expect_true("result" %in% names(en))
    res <- as.data.frame(en$result)
    expect_true(all(c("pathway", "NES", "padj") %in% colnames(res)))
    expect_gt(res$NES[res$pathway == "topUp"], 0)

})

test_that("enrichment_mv() calls msigdbr with the non-deprecated arguments", {

    skip_if_not_installed("fgsea")
    skip_if_not_installed("msigdbr")
    rem <- suppressWarnings(rem_mv(diffexplist, outputfolder = tempdir()))
    genes <- rem@metaresult$Symbol[!is.na(rem@metaresult$randomSummary)]
    fake_sets <- data.frame(gs_name = rep(c("SET_A", "SET_B"), each = 30),
                            gene_symbol = genes[1:60])
    seen <- NULL

    # msigdbr >= 10: collection / subcollection
    new_api <- function(db_species = "HS", species = "human",
                        collection = NULL, subcollection = NULL,
                        category = NULL, subcategory = NULL) {
        seen <<- list(collection = collection, subcollection = subcollection,
                      category = category, subcategory = subcategory)
        fake_sets
    }
    testthat::local_mocked_bindings(msigdbr = new_api, .package = "msigdbr")
    suppressWarnings(suppressMessages(
        enrichment_mv(rem, category = "C5", subcategory = "GO:BP")))
    expect_equal(seen$collection, "C5")
    expect_equal(seen$subcollection, "GO:BP")
    expect_null(seen$category)
    expect_null(seen$subcategory)

    # older msigdbr: category / subcategory
    old_api <- function(species = "Homo sapiens", category = NULL,
                        subcategory = NULL) {
        seen <<- list(category = category, subcategory = subcategory)
        fake_sets
    }
    testthat::local_mocked_bindings(msigdbr = old_api, .package = "msigdbr")
    suppressWarnings(suppressMessages(enrichment_mv(rem, category = "H")))
    expect_equal(seen$category, "H")
    expect_null(seen$subcategory)

    # an empty query gives an informative error
    empty_api <- function(db_species = "HS", species = "human",
                          collection = NULL, subcollection = NULL) {
        fake_sets[0, ]
    }
    testthat::local_mocked_bindings(msigdbr = empty_api, .package = "msigdbr")
    expect_error(suppressMessages(
        enrichment_mv(rem, category = "C2", subcategory = "CP:KEGG")),
        "msigdbr_collections")

})

test_that("remodel() reports tau2 and I2 from metafor", {

    g <- data.frame(Symbol = "X", Log2FC_1 = 1.2, Log2FC_2 = 0.1,
                    Log2FC_3 = 2.0, vi_1 = 0.01, vi_2 = 0.02, vi_3 = 0.05)
    r <- remodel(g, "Log2FC", "vi")
    ref <- metafor::rma(c(1.2, 0.1, 2.0), c(0.01, 0.02, 0.05), method = "REML")
    expect_equal(r$het_tau2, ref$tau2)
    expect_equal(r$het_I2, ref$I2)
    expect_true(r$het_I2 >= 0 && r$het_I2 <= 100)

    rem <- suppressWarnings(rem_mv(diffexplist, outputfolder = tempdir()))
    expect_true(all(c("het_tau2", "het_I2", "ntimes") %in% colnames(rem@metaresult)))
    expect_true(all(rem@metaresult$ntimes %in% seq_along(diffexplist)))

})
