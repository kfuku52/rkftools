test_that("mapping a fully collapsed tree ignores its synthetic root", {
    tree <- ape::read.tree(text="((A:1,B:1):1,C:2);")
    traits <- data.frame(value=c(1, 2, 3), row.names=tree$tip.label)
    expect_warning(collapsed <- collapse_clades(tree, traits, get_root_num(tree)),
        'Collapsed node 4 uses representative tip "A"')
    expect_equal(collapsed$tree$edge.length, 1)
    result <- map_node_num(tree, collapsed$tree, collapsed$collapse_leaf_names)
    expect_identical(result$tree_original, seq_len(5L))
    expect_identical(result$tree_collapsed, rep(1L, 5L))
})

test_that("unary nodes map in ancestor order without conflating tips", {
    tree <- ape::read.tree(text="(((A:1):1,B:2):1,C:3);")
    result <- map_node_num(tree, tree)
    expect_identical(result$tree_original, result$tree_collapsed)
    reordered <- ape::reorder.phylo(tree, "postorder")
    expect_identical(map_node_num(tree, reordered), result)
    clade <- get_parent_num(tree, match("A", tree$tip.label))
    # A named collapse map also distinguishes an internal unary node from A.
    collapsed <- tree
    collapsed$tip.label[[1]] <- as.character(clade)
    collapsed <- ape::collapse.singles(collapsed)
    result <- map_node_num(tree, collapsed, setNames(list("A"), as.character(clade)))
    expect_equal(result$tree_collapsed[result$tree_original %in% c(1L, clade)], c(1L, 1L))
})

test_that("regime restoration uses original names for every replacement", {
    original <- ape::read.tree(text="((A:1,B:1)7:1,(C:1,D:1)Z:1)R;")
    collapsed <- collapse_clades(original,
        data.frame(value=rep(1,4), row.names=original$tip.label), c(6L,7L))
    mapping <- map_node_num(original, collapsed$tree, collapsed$collapse_leaf_names)
    tab <- data.frame(node_name=c("6", "7", NA), param="shift_value", value=c(10,20,30))
    result <- regime_table_collapse2original(tab, original, collapsed$tree, mapping)
    expect_identical(result$node_name, c("7", "Z", NA_character_))
    expect_identical(result$value, tab$value)
    # Swapping two labels must also be simultaneous.
    swapped <- original
    swapped$node.label <- c("7", "R", "Z")
    tab <- data.frame(node_name=c("R", "7"), value=c(1,2))
    mapping <- data.frame(tree_original=1:7, tree_collapsed=1:7)
    expect_identical(regime_table_collapse2original(tab, original, swapped, mapping)$node_name,
        c("7", "R"))
})

test_that("restoring factor labels preserves original names and empty schemas", {
    original <- ape::read.tree(text="((A:1,B:1)AB:1,C:2)R;")
    collapsed <- ape::read.tree(text="(5:2,C:2)R;")
    mapping <- map_node_num(original, collapsed, list("5"=c("A","B")))
    rows <- data.frame(node_name=factor(c("5", "C")), param="Y", trait=c(1,2))
    leaves <- leaf_table_collapse2original(rows, original, collapsed, mapping)
    expect_identical(as.character(leaves$node_name), c("A", "B", "C"))
    expect_equal(leaves$trait, c(1,1,2))
    regimes <- regime_table_collapse2original(rows, original, collapsed, mapping)
    expect_identical(as.character(regimes$node_name), c("AB", "C"))
    collapsed$node.label <- "5"
    expect_identical(leaf_table_collapse2original(rows, original, collapsed, mapping), leaves)
    expect_error(regime_table_collapse2original(rows, original, collapsed, mapping),
        'Ambiguous collapsed-tree node label "5" matches node numbers 1, 3.', fixed=TRUE)
    unambiguous <- data.frame(node_name=c("C", NA, "unknown", "C"))
    expect_identical(regime_table_collapse2original(unambiguous, original, collapsed, mapping),
        unambiguous)
    empty <- leaf_table_collapse2original(rows[FALSE,], original, collapsed, mapping)
    expect_identical(names(empty), names(rows))
    expect_equal(nrow(empty), 0L)
})

test_that("regime placeholders restore from matrices and combine as numeric data frames", {
    original <- ape::read.tree(text="((A:1,B:1)AB:1,C:2)R;")
    collapsed <- ape::read.tree(text="(5:2,C:2)R;")
    mapping <- map_node_num(original, collapsed, list("5"=c("A", "B")))
    traits <- matrix(1:4, 2, dimnames=list(collapsed$tip.label, c("trait one", "x/y")))
    legacy <- get_placeholder_regime(collapsed, traits)
    expected <- matrix(NA_character_, 4, 5,
        dimnames=list(NULL, c("regime", "node_name", "param", colnames(traits))))
    expected[,"param"] <- c("alpha", "sigma2", "intercept", "log_likelihood")
    expect_identical(legacy, expected)
    restore <- function(x) regime_table_collapse2original(x, original, collapsed, mapping)
    expect_identical(restore(legacy), legacy)
    legacy[1:2,"node_name"] <- c("5", "unknown")
    expected[1:2,"node_name"] <- c("AB", "unknown")
    expect_identical(restore(legacy), expected)
    expect_identical(restore(legacy[FALSE,,drop=FALSE]), legacy[FALSE,,drop=FALSE])

    typed <- get_placeholder_regime(collapsed, traits, as_data_frame=TRUE)
    expect_identical(names(typed), colnames(legacy))
    expect_identical(restore(typed), typed)
    expect_identical(as.matrix(typed), get_placeholder_regime(collapsed, traits))
    expect_true(all(vapply(typed[colnames(traits)], is.double, logical(1))))
    expect_error(get_placeholder_regime(collapsed, traits, as_data_frame=NA), "as_data_frame")
})

test_that("collapsing a unary clade removes only the selected chain", {
    original <- ape::read.tree(text="((((A:1)U:2)W:3,B:6)V:1,(C:2,D:3)X:4)R;")
    traits <- data.frame(v=rep(1,4), row.names=original$tip.label)
    u <- get_node_num_by_name(original, "U")
    x <- get_node_num_by_name(original, "X")
    expect_no_warning(single <- collapse_clades(original, traits, u))
    expect_warning(both <- collapse_clades(original, traits, c(u,x)),
        paste0('Collapsed node ', x, ' uses representative tip "C"'))
    for (out in list(single, both)) {
        expect_true("W" %in% out$tree$node.label)
        expect_false("U" %in% out$tree$node.label)
        mapping <- map_node_num(original, out$tree, out$collapse_leaf_names)
        target <- match(as.character(u), out$tree$tip.label)
        expect_equal(mapping$tree_collapsed[c(1,u)], c(target,target))
        expect_equal(out$tree$edge.length[out$tree$edge[,2] == target], 3)
        expect_identical(rownames(out$trait), out$tree$tip.label)
    }
    original$edge.length[original$edge[,2] == u] <- NA_real_
    out <- collapse_clades(original, traits, u)
    expect_true(is.na(out$tree$edge.length[out$tree$edge[,2] == match(as.character(u), out$tree$tip.label)]))
    original$edge.length <- NULL
    expect_null(collapse_clades(original, traits, u)$tree$edge.length)
})

test_that("representative warnings reflect the returned branch length", {
    traits <- data.frame(v=rep(1, 4), row.names=c("A", "B", "C", "D"))
    for (first in c("A:1,B:2", "B:2,A:1")) {
        tree <- ape::read.tree(text=paste0("((", first, ")X:3,(C:1,D:4)Y:1)R;"))
        x <- get_node_num_by_name(tree, "X")
        expect_warning(out <- collapse_clades(tree, traits, x),
            paste0('representative tip "', tree$tip.label[1L], '"'))
        tip <- match(as.character(x), out$tree$tip.label)
        expect_equal(out$tree$edge.length[out$tree$edge[,2] == tip],
            if (tree$tip.label[1L] == "A") 4 else 5)
    }
    tree <- ape::read.tree(text="(((A:0.1)U:0.2,B:0.3)X:0,(C:1,D:4)Y:1)R;")
    x <- get_node_num_by_name(tree, "X")
    expect_no_warning(collapse_clades(tree, traits, x))
    tree$edge.length[tree$edge[,2] == 1L] <- NA_real_
    expect_warning(out <- collapse_clades(tree, traits, x), 'representative tip "A"')
    expect_true(is.na(out$tree$edge.length[out$tree$edge[,2] == match(as.character(x), out$tree$tip.label)]))
    tree$edge.length[tree$edge[,2] == x] <- NA_real_
    expect_no_warning(collapse_clades(tree, traits, x))
    tree$edge.length <- NULL
    expect_no_warning(collapse_clades(tree, traits, x))
    # Full collapse retains a terminal edge even when root-to-tip distances differ.
    tree <- ape::read.tree(text="(((A:1)U:2,B:1)X:0,(C:1,D:1)Y:1)R;")
    expect_no_warning(out <- collapse_clades(tree, traits, get_root_num(tree)))
    expect_equal(out$tree$edge.length, 1)
})

test_that("collapsing the root of a one-tip unary chain keeps its terminal edge", {
    tree <- structure(list(edge=matrix(c(2L, 3L, 3L, 1L), ncol=2, byrow=TRUE),
        tip.label="A", node.label=c("R", "U"), edge.length=c(2, 1), Nnode=2L),
        class="phylo")
    out <- collapse_clades(tree, data.frame(v=1, row.names="A"), get_root_num(tree))
    expect_identical(out$tree$edge, matrix(c(2L,1L), 1L))
    expect_equal(out$tree$edge.length, 1)
    expect_identical(map_node_num(tree, out$tree, out$collapse_leaf_names)$tree_collapsed,
        rep(1L, 3L))
})
