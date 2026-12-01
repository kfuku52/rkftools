
# See the file-level naming convention above for *_num, *_id, and *_name.
.table2phylo_is_parent_sentinel = function(values) {
    is_sentinel = is.na(values)
    values_chr = trimws(as.character(values))
    is_sentinel = is_sentinel | (values_chr == '')
    suppressWarnings(values_num <- as.numeric(values_chr))
    is_sentinel = is_sentinel | ((!is.na(values_num)) & (values_num == -999))
    return(is_sentinel)
}


.table2phylo_normalize_dist_column = function(values) {
    if (is.factor(values)) {
        values = as.character(values)
    }
    if (is.character(values)) {
        values = trimws(values)
        values[values == ''] = NA_character_
    }
    numeric_values = suppressWarnings(as.numeric(values))
    invalid = is.na(numeric_values) & !is.na(values)
    if (any(invalid)) {
        stop(
            'dist_col contains non-numeric value(s) in table2phylo(): ',
            paste(unique(as.character(values[invalid])), collapse=', ')
        )
    }
    if (any(!is.finite(numeric_values[!is.na(numeric_values)]))) {
        stop('dist_col must contain only finite numeric branch lengths in table2phylo().')
    }
    numeric_values
}


# Validate row references before handing the tree to ape.
.table2phylo_validate_graph = function(branch_ids, parent_rows, sister_ids, root_row) {
    rows = seq_along(branch_ids)
    nonroot = rows[-root_row]
    if (anyNA(parent_rows[nonroot])) {
        stop('Unknown parent branch_id reference(s) in table2phylo().')
    }
    if (any(parent_rows[nonroot] == nonroot)) {
        stop('Self-referential parent branch_id(s) in table2phylo().')
    }
    children = split(nonroot, factor(parent_rows[nonroot], levels=rows))
    queue = integer(length(rows))
    queue[[1L]] = root_row
    size = 1L
    for (i in rows) {
        if (i > size) stop('Disconnected or cyclic branch_id rows in table2phylo().')
        child_rows = children[[queue[[i]]]]
        queue[size + seq_along(child_rows)] = child_rows
        size = size + length(child_rows)
    }
    if (!.table2phylo_is_parent_sentinel(sister_ids[[root_row]])) {
        stop('The root row must have a sentinel sister in table2phylo().')
    }
    degrees = lengths(children)
    binary = children[degrees == 2L]
    first = unname(vapply(binary, `[[`, integer(1), 1L))
    second = unname(vapply(binary, `[[`, integer(1), 2L))
    if (!identical(sister_ids[c(first, second)], branch_ids[c(second, first)])) {
        stop('Non-reciprocal sister references under a binary parent in table2phylo().')
    }
    other = nonroot[degrees[parent_rows[nonroot]] != 2L]
    if (any(!.table2phylo_is_parent_sentinel(sister_ids[other]))) {
        stop('Unary and multifurcating children must use sentinel sister values in table2phylo().')
    }
    invisible(NULL)
}


#' Convert a branch table to a phylogenetic tree
#'
#' The table must describe one connected rooted tree. `branch_id`, `parent`,
#' and `sister` are identifiers; `-999`, blank, or missing values denote root
#' and missing-sister sentinels. `parent` is the canonical topology field.
#' Binary children use reciprocal `sister` identifiers, while unary and
#' multifurcating children use sister sentinels.
#'
#' @param df A non-empty data frame with `branch_id`, `parent`, `sister`,
#'   and the selected label and distance columns. IDs may be numeric or
#'   character and must be unique and non-blank. All labels must be non-blank;
#'   tip labels must be unique.
#' @param name_col Name of the node-label column.
#' @param dist_col Name of the branch-length column. Non-root lengths must be
#'   finite and non-missing; a missing root distance becomes zero.
#' @return A rooted `phylo` tree. Root-row distance is stored as `root.edge`,
#'   except for a one-row table, which creates a single-tip tree with that
#'   distance on its terminal edge. Input IDs and extra columns are not retained.
#' @examples
#' tab <- data.frame(
#'     branch_id=c(2, 0, 1), parent=c(-999, 2, 2), sister=c(-999, 1, 0),
#'     label=c("Root", "A", "B"), dist=c(0, 0.5, 0.75)
#' )
#' table2phylo(tab, "label", "dist")
#' @export
table2phylo = function(df, name_col, dist_col) {
    name_col = .normalize_single_string_arg(name_col, 'name_col', allow_empty=FALSE)
    dist_col = .normalize_single_string_arg(dist_col, 'dist_col', allow_empty=FALSE)
    if (!is.data.frame(df) || nrow(df) == 0L) {
        stop('df must be a non-empty data.frame in table2phylo().')
    }
    .validate_branch_columns(name_col, dist_col)
    required_cols = c('branch_id', 'parent', 'sister', name_col, dist_col)
    missing_cols = setdiff(required_cols, names(df))
    if (length(missing_cols)) {
        stop('Missing required columns in table2phylo(): ', paste(missing_cols, collapse=', '))
    }
    if (anyDuplicated(names(df)[names(df) %in% required_cols])) {
        stop('Required column names must be unique in table2phylo().')
    }
    branch_ids = as.character(df[['branch_id']])
    if (anyNA(branch_ids) || any(trimws(branch_ids) == '')) {
        stop('branch_id contains missing/blank value(s) in table2phylo().')
    }
    if (anyDuplicated(branch_ids)) stop('Duplicate branch_id values detected in table2phylo().')
    distances = .table2phylo_normalize_dist_column(df[[dist_col]])
    parent_ids = as.character(df[['parent']])
    root = which(.table2phylo_is_parent_sentinel(parent_ids))
    if (!length(root)) stop('Unable to infer root in table2phylo(): exactly one sentinel-parent row is required.')
    if (length(root) > 1L) stop('Ambiguous root candidates in table2phylo(): multiple sentinel-parent rows.')
    parent_rows = match(parent_ids, branch_ids)
    .table2phylo_validate_graph(branch_ids, parent_rows, as.character(df[['sister']]), root)
    labels = as.character(df[[name_col]])
    if (anyNA(labels) || any(trimws(labels) == '')) {
        stop('name_col contains missing/blank value(s) in table2phylo().')
    }
    if (is.na(distances[[root]])) distances[[root]] = 0
    if (anyNA(distances)) stop('Non-root branches must have finite branch lengths in table2phylo().')
    if (nrow(df) == 1L) return(get_single_branch_tree(labels[[root]], distances[[root]]))

    rows = seq_along(branch_ids)
    nonroot = rows[-root]
    internal = unique(c(root, parent_rows[nonroot]))
    tips = setdiff(rows, internal)
    if (anyDuplicated(labels[tips])) stop('table2phylo() requires unique tip labels.')
    node_num = integer(length(rows))
    node_num[c(tips, internal)] = rows
    phy = list(
        edge=cbind(node_num[parent_rows[nonroot]], node_num[nonroot]),
        tip.label=labels[tips],
        edge.length=distances[nonroot],
        Nnode=length(internal),
        node.label=labels[internal],
        root.edge=distances[[root]]
    )
    class(phy) = 'phylo'
    phy = ape::reorder.phylo(phy, order='cladewise')
    if (length(phy[['tip.label']]) > 1L) {
        phy = ape::ladderize(phy, right=TRUE)
    }
    return(phy)
}


.phylo2table_make_branch_id_map = function(phy, index) {
    # A clade's highest-ranked tip is its highest set bit. Clades sharing
    # that tip are nested, so their sizes order them exactly like bit strings.
    # Equal sizes on a unary chain retain the historical node-number tie break.
    highest = integer(index[['max_node']])
    highest[order(phy[['tip.label']])] = seq_along(phy[['tip.label']])
    size = integer(length(highest))
    size[seq_along(phy[['tip.label']])] = 1L
    for (node in index[['postorder']]) {
        children = index[['children']][[node]]
        if (length(children)) {
            highest[[node]] = max(highest[children])
            size[[node]] = sum(size[children])
        }
    }
    nodes = seq_along(highest)
    branch_ids = integer(length(nodes))
    branch_ids[order(highest, size, nodes)] = nodes - 1L
    branch_ids
}


#' Convert a phylogenetic tree to a branch table
#'
#' Supports rooted trees with unary, binary, or multifurcating internal nodes
#' and assigns stable branch identifiers from clade signatures. Because the
#' legacy `sister` column is singular, children with multiple siblings receive
#' the sentinel `-999`; their shared `parent` fully represents the topology.
#'
#' @param phy A rooted `phylo` tree with finite branch lengths and unique tips.
#' @param name_col Output node-label column name.
#' @param dist_col Output branch-length column name.
#' @return A branch data frame with `branch_id`, `parent`, `sister`, labels,
#'   and distances, with the root first followed by rows in `phy$edge` order.
#'   IDs are regenerated from clades, not recovered from an earlier input table.
#'   Missing internal labels are filled by [fill_node_labels()].
#' @examples
#' tree <- ape::read.tree(text="((A:1,B:1):1,C:1);")
#' phylo2table(tree)
#' @export
phylo2table = function(phy, name_col='label', dist_col='dist') {
    index = .validate_phylo_input(phy, context='phy', rooted=TRUE,
        finite_lengths=TRUE, unique_tips=TRUE)
    name_col = .normalize_single_string_arg(name_col, 'name_col', allow_empty=FALSE)
    dist_col = .normalize_single_string_arg(dist_col, 'dist_col', allow_empty=FALSE)
    .validate_branch_columns(name_col, dist_col)
    root_edge = phy[['root.edge']]
    if (is.null(root_edge)) {
        root_edge = 0
    } else {
        root_edge = .normalize_finite_numeric_scalar(root_edge, 'phy$root.edge')
    }
    phy = fill_node_labels(phy)
    node_names = c(phy[['tip.label']], phy[['node.label']])
    branch_ids = .phylo2table_make_branch_id_map(phy, index)
    sisters = rep(-999L, index[['max_node']])
    for (children in index[['children']]) {
        if (length(children) == 2L) sisters[children] = branch_ids[rev(children)]
    }
    ordered_nodes = c(index[['root']], as.integer(phy[['edge']][,2]))
    out = data.frame(
        branch_id=branch_ids[ordered_nodes],
        parent=c(-999L, branch_ids[phy[['edge']][,1]]),
        sister=sisters[ordered_nodes],
        label=node_names[ordered_nodes],
        dist=c(root_edge, phy[['edge.length']]),
        stringsAsFactors=FALSE
    )
    names(out) = c('branch_id', 'parent', 'sister', name_col, dist_col)
    rownames(out) = NULL
    out
}


.validate_branch_columns = function(name_col, dist_col) {
    reserved = c('branch_id', 'parent', 'sister')
    if (name_col %in% reserved) {
        stop('name_col must not be one of: ', paste(reserved, collapse=', '))
    }
    if (dist_col %in% c(reserved, name_col)) {
        stop('dist_col must not duplicate branch_id, parent, sister, or name_col.')
    }
}
