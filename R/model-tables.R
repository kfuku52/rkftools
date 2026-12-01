# Shared species counting for fitted and restored model summaries.
.model_species_count = function(tree, species_parser, sep) {
    species_parser = .normalize_species_parser_arg(
        value=species_parser,
        arg_name='species_parser'
    )
    sep = .normalize_single_string_arg(
        value=sep,
        arg_name='sep',
        allow_empty=FALSE
    )
    .validate_phylo_input(tree, 'model tree', unique_tips=TRUE)
    species = .parse_species_labels(
        tree[['tip.label']], species_parser=species_parser,
        sep=sep, output_sep=sep, require_gene=FALSE, fallback_label=TRUE
    )[['species_labels']]
    length(unique(species))
}

# Metadata columns must remain addressable independently of trait values.
.validate_model_trait_names = function(traits, context) {
    if (!length(traits) || anyNA(traits) || any(trimws(traits) == '') ||
            anyDuplicated(traits) || any(traits %in% c('regime', 'node_name', 'param'))) {
        stop(context, ' trait names must be unique, non-empty, and not metadata columns ',
            '(regime, node_name, param).')
    }
    invisible(TRUE)
}


#' Summarize a comparative-model fit
#'
#' @param pcm_out An l1ou or PhylogeneticEM result object.
#' @param mode Either `"l1ou"` or `"PhylogeneticEM"`.
#' @param species_parser Species-label convention. Species-only labels are
#'   accepted; labels without a genus/species pair are counted verbatim.
#' @param sep Literal separator in leaf labels.
#' @return A one-row model summary data frame.
#' @export
get_tree_table = function(pcm_out, mode, species_parser='legacy', sep='_') {
    mode = .normalize_choice_arg(
        value=mode,
        arg_name='mode',
        choices=c('l1ou', 'PhylogeneticEM')
    )
    model_tree = if (mode == 'l1ou') pcm_out[['tree']] else pcm_out[['phylo']]
    num_species = .model_species_count(model_tree, species_parser, sep)
    if (mode=='l1ou') {
        leaves = pcm_out$tree$tip.label
        if (is.null(names(pcm_out$shift.configuration))) {
            shift_conf = c("0", as.character(seq_along(pcm_out$shift.configuration)))
        } else {
            shift_conf = c("0", names(pcm_out$shift.configuration))
        }
        num_regime = length(unique(shift_conf))
        num_conv_regime = length(unique(shift_conf[duplicated(shift_conf)]))
        return(data.frame(
            num_shift = pcm_out$nShifts,
            num_regime = num_regime,
            num_conv_regime = num_conv_regime,
            num_uniq_regime = num_regime - num_conv_regime,
            num_species = num_species,
            num_leaf = length(leaves),
            model_score = pcm_out$score,
            stringsAsFactors = FALSE
        ))
    }
    pp = .phylogeneticem_params_process(pcm_out)
    data.frame(num_shift=ncol(pp[['shifts']][['values']]),
        log_likelihood=attr(pp, 'log_likelihood'), num_species=num_species,
        num_leaf=length(model_tree[['tip.label']]))
}


#' Build a regime-level comparative-model table
#'
#' @details Trait names must be unique and non-blank and must not equal the
#'   metadata columns `regime`, `node_name`, or `param`. Unnamed l1ou trait
#'   columns are assigned `trait1`, `trait2`, and so on in input order.
#'
#' @param pcm_out An l1ou or PhylogeneticEM result object.
#' @param mode Either `"l1ou"` or `"PhylogeneticEM"`.
#' @return A long-format regime and parameter data frame.
#' @export
get_regime_table = function(pcm_out, mode) {
    mode = .normalize_choice_arg(mode, 'mode', choices=c('l1ou', 'PhylogeneticEM'))
    switch(mode, l1ou=.l1ou_regime_table(pcm_out),
        PhylogeneticEM=.phylogeneticem_regime_table(pcm_out))
}


#' Assign comparative-model regimes to leaves
#'
#' @param pcm_out An l1ou or PhylogeneticEM result object.
#' @param mode Either `"l1ou"` or `"PhylogeneticEM"`.
#' @return A data frame mapping leaf labels to regimes.
#' @export
get_leaf_regimes = function(pcm_out, mode) {
    mode = .normalize_choice_arg(
        value=mode,
        arg_name='mode',
        choices=c('l1ou', 'PhylogeneticEM')
    )
    if (mode=='l1ou') {
        tree = pcm_out[['tree']]
        y_labels = rownames(pcm_out[['Y']])
        if (is.null(y_labels)) {
            stop('pcm_out$Y must have row names matching tree tip labels in get_leaf_regimes(mode=\"l1ou\").')
        }
        missing_labels = setdiff(tree[['tip.label']], y_labels)
        extra_labels = setdiff(y_labels, tree[['tip.label']])
        if (length(missing_labels) || length(extra_labels)) {
            stop(
                'Row names of pcm_out$Y must match tree tip labels. Missing: ',
                ifelse(length(missing_labels), paste(missing_labels, collapse=', '), 'none'),
                '. Extra: ',
                ifelse(length(extra_labels), paste(extra_labels, collapse=', '), 'none'),
                '.'
            )
        }
        if (anyDuplicated(y_labels)) stop('Duplicate row name(s) in pcm_out$Y.')
        shift_conf = pcm_out[['shift.configuration']]
    } else {
        tree = pcm_out[['phylo']]
        pp = .phylogeneticem_params_process(pcm_out)
        shift_conf = pp[['shifts']][['edges']]
    }
    index = .validate_phylo_input(tree, 'model tree', unique_tips=TRUE)
    leaf_regimes = data.frame(regime=0, label=tree[['tip.label']])
    if (length(shift_conf)) {
        edges = .normalize_integerish(shift_conf, 'shift.configuration')
        if (any(edges < 1L | edges > nrow(tree[['edge']]))) {
            stop('shift.configuration contains invalid edge index/indices.')
        }
        shift_names = names(shift_conf)
        if (is.null(shift_names)) shift_names = as.character(seq_along(edges))
        # Store the last shift on each edge, then inherit it down the tree.
        shifts = integer(index[['max_node']])
        shifts[tree[['edge']][edges,2]] = seq_along(edges)
        for (node in index[['preorder']][-1L]) {
            if (!shifts[[node]]) shifts[[node]] = shifts[[index[['parent']][[node]]]]
        }
        if (any(!is.na(shift_names) & shift_names != '')) {
            shift_names[is.na(shift_names) | shift_names == ''] = '1'
        } else {
            shift_names = rep(1, length(edges))
        }
        regimes = c(0, shift_names)
        leaf_regimes$regime = regimes[1L + shifts[seq_along(tree[['tip.label']])]]
    }
    return(leaf_regimes)
}


#' Build a leaf-level comparative-model table
#'
#' @inherit get_regime_table details
#'
#' @param pcm_out An l1ou or PhylogeneticEM result object.
#' @param mode Either `"l1ou"` or `"PhylogeneticEM"`.
#' @return A long-format leaf, regime, and parameter data frame.
#' @export
get_leaf_table = function(pcm_out, mode) {
    mode = .normalize_choice_arg(mode, 'mode', choices=c('l1ou', 'PhylogeneticEM'))
    switch(mode, l1ou=.l1ou_leaf_table(pcm_out),
        PhylogeneticEM=.phylogeneticem_leaf_table(pcm_out))
}


#' Build a bootstrap-support table
#'
#' @param pcm_out An l1ou result object.
#' @param bootstrap_result An object containing `detection.rate`.
#' @param mode Processing mode; currently only `"l1ou"`.
#' @return A node-name and bootstrap-support data frame.
#' @export
get_bootstrap_table = function(pcm_out, bootstrap_result, mode='l1ou') {
    .normalize_choice_arg(mode, 'mode', 'l1ou')
    tree = fill_node_labels(pcm_out$tree)
    node_names = c(tree$tip.label, tree$node.label)
    nleaf = length(tree$tip.label)
    detection_rate_raw = bootstrap_result$detection.rate
    if (is.factor(detection_rate_raw)) {
        detection_rate_raw = as.character(detection_rate_raw)
    }
    detection_rate = suppressWarnings(as.numeric(detection_rate_raw))
    invalid_numeric_idx = which(is.na(detection_rate) & !is.na(detection_rate_raw))
    if (length(invalid_numeric_idx)) {
        stop(
            'bootstrap_result$detection.rate must be numeric or coercible to numeric. ',
            'Invalid value(s): ',
            paste(unique(as.character(detection_rate_raw[invalid_numeric_idx])), collapse=', ')
        )
    }
    expected_rate_length = length(node_names) - 1L
    if (length(detection_rate) != expected_rate_length) {
        stop(
            'Length mismatch in bootstrap_result$detection.rate: expected ',
            expected_rate_length, ', got ', length(detection_rate), '.'
        )
    }
    data.frame(node_name=node_names, bootstrap_support=append(detection_rate, NA_real_, after=nleaf),
        stringsAsFactors=FALSE)
}
