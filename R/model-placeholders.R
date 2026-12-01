
#' Build a placeholder leaf table
#'
#' @param tree A `phylo` tree.
#' @param original_trait_table Original traits named by tree tips. Supplied
#'   trait names must be unique, non-blank, and distinct from `regime`,
#'   `node_name`, and `param`.
#' @return A long-format placeholder leaf table in tree-tip order for each parameter.
#' @export
get_placeholder_leaf = function(tree, original_trait_table) {
    if (missing(tree) || !inherits(tree, 'phylo')) {
        stop('tree must be an object of class "phylo" in get_placeholder_leaf().')
    }
    if (is.null(rownames(original_trait_table))) {
        stop('original_trait_table must have row names in get_placeholder_leaf().')
    }
    missing_tips = setdiff(tree[['tip.label']], rownames(original_trait_table))
    if (length(missing_tips)) {
        stop('original_trait_table is missing tree tip row(s): ', paste(missing_tips, collapse=', '))
    }
    if (anyDuplicated(rownames(original_trait_table))) stop('original_trait_table must have unique row names.')
    trait_names = colnames(original_trait_table)
    if (is.null(trait_names)) trait_names = paste0('trait', seq_len(ncol(original_trait_table)))
    .validate_model_trait_names(trait_names, 'original_trait_table')
    colnames(original_trait_table) = trait_names
    original_trait_table = original_trait_table[tree$tip.label,,drop=FALSE]
    params = c('Y', 'optima', 'mu', 'residuals')
    rows = lapply(params, function(param) {
        tmp = data.frame(
            regime=rep(0,nrow(original_trait_table)),
            node_name=rownames(original_trait_table),
            param=param
        )
        tmp = cbind(tmp, original_trait_table)
        rownames(tmp) = NULL
        tmp
    })
    out = do.call(rbind, rows)
    rownames(out) = NULL
    return(out)
}


#' Build a placeholder regime table
#'
#' @param tree A `phylo` tree.
#' @param original_trait_table Original numeric trait table. Trait names must
#'   be unique, non-blank, and distinct from `regime`, `node_name`, and `param`.
#' @param as_data_frame Return a data frame with numeric trait columns for
#'   combining with [get_regime_table()] using `rbind()`.
#' @return A four-row character matrix by default. With `as_data_frame=TRUE`,
#'   a data frame with the same rows, column names and missing cells.
#' @export
get_placeholder_regime = function(tree, original_trait_table, as_data_frame=FALSE) {
    if (missing(tree) || !inherits(tree, 'phylo')) {
        stop('tree must be an object of class "phylo" in get_placeholder_regime().')
    }
    .validate_numeric_trait_table(original_trait_table, 'original_trait_table')
    as_data_frame = .normalize_single_logical_arg(as_data_frame, 'as_data_frame')
    params = c('alpha', 'sigma2', 'intercept', 'log_likelihood')
    trait_cols = colnames(original_trait_table)
    if (is.null(trait_cols)) {
        trait_cols = paste0("trait", seq_len(ncol(original_trait_table)))
    }
    .validate_model_trait_names(trait_cols, 'original_trait_table')
    traits = matrix(NA_real_, length(params), length(trait_cols),
        dimnames=list(NULL, trait_cols))
    out = data.frame(regime=NA_integer_, node_name=NA_character_, param=params,
        traits, check.names=FALSE, stringsAsFactors=FALSE)
    if (as_data_frame) out else as.matrix(out)
}


#' Build a placeholder tree-level model summary
#'
#' @param tree A `phylo` tree.
#' @param original_trait_table Original numeric trait table.
#' @inheritParams get_tree_table
#' @return A one-row placeholder model summary.
#' @export
get_placeholder_tree = function(tree, original_trait_table, species_parser='legacy', sep='_') {
    if (missing(tree) || !inherits(tree, 'phylo')) {
        stop('tree must be an object of class "phylo" in get_placeholder_tree().')
    }
    if (missing(original_trait_table)) {
        stop('original_trait_table is required in get_placeholder_tree().')
    }
    .validate_numeric_trait_table(original_trait_table, 'original_trait_table')
    data.frame(
        num_shift=0L,
        num_regime=1L,
        num_conv_regime=0L,
        num_uniq_regime=1L,
        num_species=.model_species_count(tree, species_parser, sep),
        num_leaf=length(tree[['tip.label']]),
        model_score=NA_real_,
        stringsAsFactors=FALSE
    )
}
