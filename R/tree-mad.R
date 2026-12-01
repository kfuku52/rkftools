
#' Root a tree at a scored MAD edge
#'
#' @param t A `phylo` tree.
#' @param madr A single edge index.
#' @param rho Root position proportions, one per edge.
#' @return A list containing Newick text, the rooted tree, and clock CV.
#' @export
get_rooted_newick = function(t, madr, rho) {
    madr_numeric = suppressWarnings(as.numeric(madr))
    if (length(madr_numeric) != 1 || is.na(madr_numeric) || !is.finite(madr_numeric) ||
            madr_numeric != trunc(madr_numeric) || madr_numeric < 1 ||
            madr_numeric > nrow(t$edge)) {
        stop('madr must be a single edge index in [1, ', nrow(t$edge), '] in get_rooted_newick().')
    }
    madr = as.integer(madr_numeric)
    if (length(rho) != nrow(t$edge)) {
        stop('rho must have length ', nrow(t$edge), ' in get_rooted_newick().')
    }
    if (!is.numeric(rho) || is.na(rho[madr]) || !is.finite(rho[madr])) {
        stop('rho[madr] must be finite in get_rooted_newick().')
    }
    if (rho[madr] < 0 || rho[madr] > 1) stop('rho[madr] must be in [0, 1].')
    # phytools uses "NA" and internal labels as temporary tip names.
    original_labels = t$tip.label
    reserved = c('NA', t$node.label)
    if (any(original_labels %in% reserved)) {
        t$tip.label = utils::tail(make.unique(c(reserved, original_labels)), length(original_labels))
    }
    rt = phytools::reroot(t, t$edge[madr,2], position=rho[madr] * t$edge.length[madr])
    rt$tip.label = original_labels[match(rt$tip.label, t$tip.label)]
    rooted_newick = ape::write.tree(rt)
    depths = ape::node.depth.edgelength(rt)[seq_along(rt$tip.label)]
    relative_depths = depths / max(depths)
    ccv = 100 * stats::sd(relative_depths) / mean(relative_depths)
    return(list(rooted_newick, rt, ccv))
}


.format_mad_result = function(t, rho, bad, output_mode=NULL) {
    if (!any(is.finite(bad))) {
        stop('MAD could not score any branch; check that the tree has positive pairwise distances.')
    }
    sorted = sort(bad)
    tf = bad == sorted[1]
    tf[is.na(tf)] = FALSE
    nroots = sum(tf)
    if (nroots > 1) {
        warning("More than one possible root position. Multiple newick strings printed")
    }
    madr = which(tf)
    rai = if (length(sorted) >= 2L && is.finite(sorted[2]) && sorted[2] != 0) {
        sorted[1] / sorted[2]
    } else {
        NA_real_
    }
    badr = bad[tf]

    rt = vector("list", nroots)
    ccv = numeric(nroots)
    rooted_newick = character(nroots)
    for (i in seq_along(madr)) {
        out = get_rooted_newick(t, madr[i], rho)
        rooted_newick[i] = out[[1]]
        rt[[i]] = out[[2]]
        ccv[i] = out[[3]]
    }
    rooted_newick = sub(')Root;', ');', rooted_newick)

    if (is.null(output_mode) || output_mode == 'newick') {
        return(rooted_newick)
    }
    root_stats = data.frame(ambiguity_index=rai, clock_cv=ccv, ancestor_deviation=badr, n_roots=nroots)
    out = list(rooted_newick, root_stats)
    if (output_mode == 'stats') return(out)
    out = c(out, list(t, madr, bad, rt))
    if (output_mode == 'custom') out = c(out, list(rho))
    out
}


# Each column identifies the common ancestor of the column node and each
# representative tip. Store parent-before-child ranks so the deeper of two
# ancestors on one path always has the larger rank.
.mad_ancestor_ranks = function(index, representatives) {
    tip_rows = match(seq_len(index$num_tip), representatives, nomatch=0L)
    below = .node_tip_cache(index, tip_rows)
    ranks = matrix(1L, nrow=length(representatives), ncol=index$max_node)
    for (rank in seq_along(index$preorder)[-1L]) {
        node = index$preorder[[rank]]
        ranks[,node] = ranks[,index$parent[[node]]]
        ranks[below[[node]],node] = rank
    }
    ranks
}


.prepare_mad_tree = function(unrooted_newick) {
    t = if (inherits(unrooted_newick, "phylo")) unrooted_newick else ape::read.tree(text=unrooted_newick)
    if (is.null(t) || !inherits(t, 'phylo')) {
        stop('unrooted_newick must be a valid Newick string or an object of class "phylo".')
    }
    if (anyDuplicated(t$tip.label)) {
        stop('Input tree tip labels must be unique for MAD.')
    }
    .validate_phylo_input(t, context='Input tree')
    if (is.null(t$edge.length)) {
        stop("Input tree has no branch lengths. MAD requires branch lengths.")
    }
    if (length(t$edge.length) != nrow(t$edge) || any(is.na(t$edge.length))) {
        stop("Input tree contains missing branch lengths. MAD requires complete branch lengths.")
    }
    if (!is.numeric(t$edge.length) || any(!is.finite(t$edge.length))) {
        stop('Input tree contains non-finite branch lengths. MAD requires finite branch lengths.')
    }
    has_negative = (t$edge.length < 0)
    if (any(has_negative)) {
        warning("Input tree contains negative branch lengths. They will be converted to zeros!")
        t$edge.length[has_negative] = 0
    }
    # Unrooting sums the two root edges, so normalize each input edge first.
    if (length(t$tip.label) < 3L) stop('MAD requires at least three tips to represent the unrooted tree.')
    if (ape::is.rooted(t)) {
        t = ape::unroot(t)
        if (any(!is.finite(t$edge.length))) {
            stop('Unrooting produced non-finite branch lengths. MAD requires finite branch lengths.')
        }
    }
    if (all(t$edge.length == 0)) {
        stop('Input tree has no positive branch lengths. MAD cannot root an all-zero tree.')
    }
    return(t)
}


.compute_mad_scores = function(t, ncpu) {
    nbranch = nrow(t$edge)
    dis = ape::dist.nodes(t)
    dimnames(dis) = NULL
    tip_ids = seq_along(t$tip.label)
    # Zero-distance tips contribute one representative to the MAD objective,
    # as in the historical collapsed calculation. Keep the ORIGINAL topology
    # and edge numbering in every public result instead of using placeholders.
    covered = logical(length(tip_ids))
    representatives = logical(length(tip_ids))
    for (tip in rev(tip_ids)) {
        if (!covered[[tip]]) {
            representatives[[tip]] = TRUE
            covered[dis[tip,tip_ids] == 0] = TRUE
        }
    }
    otuids = which(representatives)
    notu = length(otuids)
    if (notu < 2L) {
        stop('MAD requires at least two tips with positive pairwise distances.')
    }
    dis = dis[otuids,,drop=FALSE]
    sdis = dis[,otuids,drop=FALSE]
    index = .build_phy_index(t)
    ranks = .mad_ancestor_ranks(index, otuids)
    within_side = function(rows, endpoint) {
        n = length(rows)
        if (n < 2L) return(numeric())
        endpoint_rank = ranks[rows,endpoint]
        # Group pairs by first tip to preserve their order in the mean and
        # limit temporary ancestor lookups to one row at a time.
        unlist(lapply(seq_len(n - 1L), function(k) {
            rest = seq.int(k + 1L, n)
            a = rows[[k]]
            b = rows[rest]
            # The junction of the paths between both tips and their endpoint
            # is the deepest of their three pairwise common ancestors.
            rank = pmax.int(ranks[a,otuids[b]], endpoint_rank[k], endpoint_rank[rest])
            2 * (dis[a,index$preorder[rank]] / sdis[a,b]) - 1
        }), use.names=FALSE)
    }
    calc_branch_stats = function(br) {
        dij = t$edge.length[br]
        i = t$edge[br,1]
        j = t$edge[br,2]
        sp = dis[,i] < dis[,j]
        if (dij == 0 || !any(sp) || all(sp)) return(c(rho=NA_real_, bad=NA_real_))

        dbc = sdis[sp,!sp,drop=FALSE]
        dbi = dis[sp,i]
        # The common distance scale cancels in normalized inverse-square weights.
        weights = (min(dbc) / dbc)^2
        rho = sum((dbc / 2 - dbi) * (weights / sum(weights))) / dij
        rho = min(max(0, rho), 1)
        across = 2 * ((dbi + dij * rho) / dbc) - 1

        deviations = c(across, within_side(which(sp), i), within_side(which(!sp), j))
        c(rho=rho, bad=sqrt(mean(deviations^2)))
    }
    branch_ids = seq_len(nbranch)
    if (ncpu == 1L) {
        result_list = lapply(branch_ids, calc_branch_stats)
    } else if (.Platform$OS.type != "windows") {
        result_list = parallel::mclapply(branch_ids, calc_branch_stats, mc.cores=ncpu)
    } else {
        cluster = parallel::makeCluster(ncpu)
        on.exit(parallel::stopCluster(cluster))
        result_list = parallel::parLapply(cluster, branch_ids, calc_branch_stats)
    }
    results = do.call(rbind, result_list)
    list(rho=results[,1], bad=results[,2])
}


.run_mad = function(unrooted_newick, output_mode, ncpu) {
    if (!is.null(output_mode)) {
        output_mode = .normalize_single_string_arg(output_mode, 'output_mode', allow_empty=FALSE)
        output_mode = match.arg(output_mode, c('newick', 'stats', 'full', 'custom'))
    }
    tree = .prepare_mad_tree(unrooted_newick)
    cores = .resolve_parallel_cores(ncpu, nrow(tree$edge))
    scores = .compute_mad_scores(tree, cores)
    .format_mad_result(tree, scores$rho, scores$bad, output_mode)
}


#' Root a tree using minimal ancestor deviation
#'
#' Multifurcations are scored directly and are not resolved into random binary
#' trees. Zero-distance tips share one representative in the scoring objective;
#' all original tips remain in returned trees. In `full` and `custom` results,
#' root indices and deviations refer to the returned unrooted tree's edge rows.
#' Only `custom` also returns root proportions for those edges. Clock CV uses
#' all tips of each returned rooted tree.
#'
#' @param unrooted_newick A Newick string or `phylo` tree with at least three tips.
#' @param output_mode One of `"newick"`, `"stats"`, `"full"`, or `"custom"`.
#'   If omitted or `NULL`, uses `"newick"`.
#' @return With `"newick"`, a character vector of rooted Newick strings, one per
#'   equally optimal root. Other modes return an unnamed list in this order:
#'
#'   1. A character vector of rooted Newick strings.
#'   2. A data frame with `ambiguity_index`, `clock_cv`, `ancestor_deviation`, and
#'      `n_roots`, with one row per optimal root.
#'   3. The unrooted `phylo` tree used to index the results.
#'   4. Edge-row indices of the optimal roots in element 3.
#'   5. Ancestor deviations for every edge row in element 3.
#'   6. A list of rooted `phylo` trees, one per optimal root, even for one root.
#'   7. Root proportions (`rho`) for every edge row in element 3.
#'
#'   `"stats"` returns elements 1-2, `"full"` returns elements 1-6, and `"custom"`
#'   returns all seven elements. Root proportions are absent from `"full"`.
#' @seealso [MAD_parallel()]
#' @examples
#' set.seed(51)
#' tree = ape::rtree(10)
#' class(MAD(tree))             # character
#' length(MAD(tree, "full"))    # 6
#' length(MAD(tree, "custom"))  # 7
#' @export
MAD <- function(unrooted_newick,output_mode){
    # this function was modified from the original MAD function from:
    # https://www.mikrobio.uni-kiel.de/de/ag-dagan/ressourcen
    if(nargs()==0){ #print help message
        return(cat(
            "Minimal Ancestor Deviation (MAD) rooting", "",
            "Usage: res <- MAD(unrooted_newick, output_mode)", "",
            "unrooted_newick: A Newick string or a tree of class 'phylo'.", "",
            "output_mode (omitted or NULL uses 'newick'):",
            "  'newick': Character vector of rooted Newick strings, one per optimal root.",
            "  'stats': Two-element list: Newick strings and a root-statistics data frame.",
            "  'full': Six-element list: stats results, the unrooted tree, root edge indices,",
            "          per-edge deviations, and a list of rooted phylo trees.",
            "  'custom': Seven-element list: full results plus per-edge root proportions (rho).", "",
            "Root edge indices, deviations, and custom-only rho use the unrooted tree's edge rows.",
            "See ?MAD for the full return-value contract.", "",
            "Upstream MAD implementation: version 1.1, 03-May-2017.", "",
            sep="\n"
        ))
    }
    .run_mad(unrooted_newick, if (missing(output_mode)) NULL else output_mode, 1L)
}


#' Root a tree using parallel minimal ancestor deviation
#'
#' @inherit MAD description return
#' @inheritParams MAD
#' @param ncpu Requested worker count, capped by `options("rkftools.max_cores")`
#'   even when supplied explicitly. If omitted, available cores are selected
#'   automatically and small trees run serially.
#' @seealso [MAD()]
#' @export
MAD_parallel = function(unrooted_newick, output_mode, ncpu=NULL) {
    .run_mad(unrooted_newick, if (missing(output_mode)) NULL else output_mode, ncpu)
}
