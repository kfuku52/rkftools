test_that("MAD clamps negative input edges before unrooting combines them", {
    tree <- ape::read.tree(text="((A:1,B:3):-10,C:2);")
    nonnegative <- tree
    nonnegative$edge.length[nonnegative$edge.length < 0] <- 0
    expected <- MAD(nonnegative, "custom")
    expect_warning(actual <- MAD(tree, "custom"), "negative branch lengths")
    expect_equal(actual, expected)
    expect_warning(parallel <- MAD_parallel(tree, "custom", ncpu=2L),
        "negative branch lengths")
    expect_equal(parallel, expected)
    expect_equal(ape::cophenetic.phylo(actual[[3]]),
        ape::cophenetic.phylo(nonnegative))
    expect_equal(tree$edge.length, c(-10, 1, 3, 2))
    tree$edge.length[c(1, 4)] <- .Machine$double.xmax
    expect_error(MAD(tree), "Unrooting produced non-finite branch lengths", fixed=TRUE)
})

test_that("zero-distance duplicates survive every MAD output consistently", {
    for (newick in c("((A:0,B:0):1,C:2,D:3);", "((A:0,B:0):1,(C:0,D:0):2,E:3);")) {
        tree <- ape::read.tree(text=newick)
        for (mode in c("full", "custom")) {
            result <- suppressWarnings(MAD(tree, mode))
            expect_setequal(result[[3]]$tip.label, tree$tip.label)
            expect_length(result[[5]], nrow(result[[3]]$edge))
            expect_equal(result[[5]][result[[4]]],
                rep(min(result[[5]], na.rm=TRUE), length(result[[4]])))
            for (i in seq_along(result[[6]])) {
                restored <- result[[6]][[i]]
                expect_setequal(restored$tip.label, tree$tip.label)
                parsed <- ape::read.tree(text=result[[1]][[i]])
                expect_setequal(parsed$tip.label, tree$tip.label)
                expect_equal(ape::cophenetic.phylo(parsed)[tree$tip.label,tree$tip.label],
                    ape::cophenetic.phylo(restored)[tree$tip.label,tree$tip.label], tolerance=1e-8)
            }
            if (mode == "custom") {
                expect_length(result[[7]], nrow(result[[3]]$edge))
                for (i in seq_along(result[[4]])) {
                    rooted <- get_rooted_newick(result[[3]], result[[4]][[i]], result[[7]])
                    expect_equal(rooted[[2]], result[[6]][[i]])
                }
            }
        }
        expect_equal(suppressWarnings(MAD_parallel(tree, "custom", ncpu=2L)),
            suppressWarnings(MAD(tree, "custom")))
    }
})

test_that("MAD scores and proportions survive changes of branch-length units", {
    tree <- ape::read.tree(text="(A:1,B:1,C:5);")
    reference <- MAD(tree, "custom")
    tree$tip.label[1] <- "NA"
    for (scale in c(1e-200, 1, 1e200)) {
        input <- tree
        input$edge.length <- tree$edge.length * scale
        out <- MAD(input, "custom")
        expect_identical(out[[4]], reference[[4]])
        expect_equal(out[[5]], reference[[5]])
        expect_equal(out[[7]], reference[[7]])
        rooted <- out[[6]][[1]]
        expect_setequal(rooted$tip.label, tree$tip.label)
        expect_equal(ape::node.depth.edgelength(rooted)[1:3] / scale, c(3,3,3))
        expect_equal(out[[2]]$clock_cv, 0)
    }
    expect_error(get_rooted_newick(tree, 1, c(-0.5, 0, 1)), "rho")
    expect_error(MAD("(A:1,B:3);"), "at least three tips")
})

test_that("every MAD branch score agrees with the root-to-tip distance imbalance", {
    tree <- ape::read.tree(text="((A:1,(B:3,C:4,D:5):2):3,E:2,(F:2,G:1):1);")
    # Internal node numbers need not increase along a path away from the root.
    ids <- seq_len(max(tree$edge))
    internal <- ids[ids > get_root_num(tree)]
    ids[internal] <- rev(internal)
    tree$edge[] <- ids[tree$edge]
    result <- MAD(tree, "custom")
    tree <- result[[3]]
    tips <- seq_along(tree$tip.label)
    distances <- ape::dist.nodes(tree)
    pair_lengths <- as.dist(distances[tips,tips])
    expected <- vapply(seq_len(nrow(tree$edge)), function(edge) {
        offset <- tree$edge.length[edge] * result[[7]][edge]
        depth <- pmin(distances[tips,tree$edge[edge,1]] + offset,
            distances[tips,tree$edge[edge,2]] + (tree$edge.length[edge] - offset))
        sqrt(mean((stats::dist(depth) / pair_lengths)^2))
    }, numeric(1))
    expect_equal(result[[5]], expected)
})
