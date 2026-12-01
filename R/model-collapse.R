
#' Restore original-tree counts in a model summary
#'
#' @param tree_table A comparative-model summary table.
#' @param tree_original The original `phylo` tree.
#' @param species_parser Species-label convention. Species-only labels are
#'   accepted; labels without a genus/species pair are counted verbatim.
#' @param sep Literal separator in leaf labels.
#' @return `tree_table` with original leaf and species counts.
#' @export
tree_table_collapse2original = function(tree_table, tree_original, species_parser='legacy', sep='_') {
    num_leaf = length(tree_original$tip.label)
    num_species = .model_species_count(tree_original, species_parser, sep)
    out_tree_table = tree_table
    out_tree_table[,'num_leaf'] = num_leaf
    out_tree_table[,'num_species'] = num_species
    return(out_tree_table)
}


#' Select the candidate node with the most descendant tips
#'
#' Depth is the descendant-tip count from [ape::node.depth()], with a count
#' of one for each tip. Branch lengths do not enter the calculation.
#' Ties are resolved by the order of `node_nums`. Missing and out-of-range
#' candidates are ignored.
#'
#' @param tree A `phylo` tree.
#' @param node_nums Candidate integer node numbers.
#' @return The first candidate with the largest count, or `NA_integer_` if
#'   there are no valid candidates.
#' @examples
#' tree <- ape::read.tree(text = "((A,B)AB,(C,D)CD)R;")
#' candidates <- get_node_num_by_name(tree, c("CD", "AB", "A"))
#' get_node_name_by_num(tree, get_deepest_node_num(tree, candidates)) # "CD"
#' @export
get_deepest_node_num = function(tree, node_nums) {
    if (!length(node_nums)) {
        return(NA_integer_)
    }
    node_nums = .normalize_integerish(
        node_nums, 'node_nums', allow_na=TRUE, allow_empty=TRUE
    )
    node_nums = stats::na.omit(node_nums)
    if (!length(node_nums)) {
        return(NA_integer_)
    }
    depth_values = ape::node.depth(tree)
    node_nums = node_nums[(node_nums >= 1) & (node_nums <= length(depth_values))]
    if (!length(node_nums)) {
        return(NA_integer_)
    }
    target_depth_values = depth_values[node_nums]
    deepest_node_num = node_nums[which.max(target_depth_values)]
    return(deepest_node_num)
}


#' Restore original node names in a regime table
#'
#' A referenced name matching multiple collapsed-tree nodes raises an error
#' listing their node numbers. Missing and unknown names pass through.
#'
#' @param regime_table A collapsed-tree regime data frame or a matrix with
#'   a `node_name` column, including the output of [get_placeholder_regime()].
#' @param tree_original Original `phylo` tree.
#' @param tree_collapsed Collapsed `phylo` tree.
#' @param node_num_mapping Mapping returned by [map_node_num()].
#' @return A regime table using original-tree node names, in the input format.
#' @export
regime_table_collapse2original = function(regime_table, tree_original, tree_collapsed, node_num_mapping) {
    out_regime_table = regime_table
    labels = if (is.matrix(regime_table)) regime_table[,'node_name'] else regime_table[['node_name']]
    if (is.factor(labels)) {
        levels(out_regime_table$node_name) = union(levels(out_regime_table$node_name),
            c(tree_original$tip.label, tree_original$node.label))
    }
    original_names = as.character(labels)
    node_names_collapsed = unique(stats::na.omit(original_names))
    for (node_name_collapsed in node_names_collapsed) {
        node_num_collapsed = get_node_num_by_name(tree_collapsed, node_name_collapsed)
        if (!length(node_num_collapsed)) next
        if (length(node_num_collapsed) > 1L) {
            stop('Ambiguous collapsed-tree node label "', node_name_collapsed,
                '" matches node numbers ', paste(node_num_collapsed, collapse=', '), '.', call.=FALSE)
        }
        node_num_originals = node_num_mapping$tree_original[node_num_mapping$tree_collapsed == node_num_collapsed]
        node_num_original = get_deepest_node_num(tree_original, node_num_originals)
        if (is.na(node_num_original)) next
        node_name_original = get_node_name_by_num(tree_original, node_num_original)
        if (length(node_name_original) != 1L) next
        out_regime_table[which(original_names == node_name_collapsed),'node_name'] = as.character(node_name_original)
    }
    rownames(out_regime_table) = NULL
    return(out_regime_table)
}


#' Expand a collapsed-tree leaf table
#'
#' @param leaf_table A collapsed-tree leaf table.
#' @param tree_original Original `phylo` tree.
#' @param tree_collapsed Collapsed `phylo` tree.
#' @param node_num_mapping Mapping returned by [map_node_num()].
#' @return A leaf table expanded to original tips.
#' @export
leaf_table_collapse2original = function(leaf_table, tree_original, tree_collapsed, node_num_mapping) {
    if (is.factor(leaf_table$node_name)) {
        levels(leaf_table$node_name) = union(levels(leaf_table$node_name), tree_original$tip.label)
    }
    tip_map = node_num_mapping[node_num_mapping$tree_original <= length(tree_original$tip.label),,drop=FALSE]
    original_tips = split(tree_original$tip.label[tip_map$tree_original], tip_map$tree_collapsed)
    labels = as.character(leaf_table$node_name)
    params = as.character(leaf_table$param)
    leaf_labels = unique(labels[labels %in% tree_collapsed$tip.label])
    tip_numbers = match(leaf_labels, tree_collapsed$tip.label)
    rows = list()
    for (param in unique(params[!is.na(params)])) {
        for (i in seq_along(leaf_labels)) {
            label = leaf_labels[[i]]
            tips = original_tips[[as.character(tip_numbers[[i]])]]
            matches = which(params == param & labels == label)
            if (!length(tips) || !length(matches)) next
            group = leaf_table[rep(matches, times=length(tips)),,drop=FALSE]
            group$node_name[] = rep(tips, each=length(matches))
            rows[[length(rows) + 1L]] = group
        }
    }
    df = if (length(rows)) do.call(rbind, rows) else leaf_table[FALSE,,drop=FALSE]
    rownames(df) = NULL
    df
}
