# Usage

## Convert between Newick, ape::phylo, and a branch table

`table2phylo()` and `phylo2table()` convert between a branch table and an
`ape::phylo` object. Newick strings or files can be converted to and from
`ape::phylo` with `ape::read.tree()` and `ape::write.tree()`. Input `branch_id`
values may be numeric or character identifiers; `parent` and `sister` refer to
those identifiers, not ape node numbers or edge-row indices. In this example,
`node_name` stores the tip or internal-node label.
`phylo2table()` returns the same schema with numerical labels generated from
clade signatures, matching genegalleon's `numerical_label` convention.
`table2phylo()` validates that the table describes one connected rooted tree.
Binary children use reciprocal sister references; unary and multifurcating
children use sister sentinels. Exact zero-length branches are preserved.

The input must be a non-empty data frame with `branch_id`, `parent`, `sister`,
and the columns explicitly selected by the required `name_col` and `dist_col`
arguments. IDs must be unique and non-blank; all node labels must be non-blank
and tip labels unique. Exactly one row must have a sentinel parent (`-999`,
blank, or `NA`); that root row must also have a sentinel sister. Non-root
lengths must be finite and non-missing. A missing root distance becomes zero;
otherwise it is stored as `root.edge`. A one-row table instead creates a
single-tip tree with the supplied distance on its terminal edge.

`phylo2table()` defaults to `name_col="label"` and `dist_col="dist"`. It returns
these five columns, with the root first and then one row per input edge in
edge-row order. Missing internal labels are filled by `fill_node_labels()`.
Input IDs and arbitrary extra columns are not retained through conversion:
output IDs are regenerated from clades. Branch-length units are inherited
from the input; no unit conversion is performed.

```r
library(rkftools)

branch_table = data.frame(
    branch_id=c(6, 2, 0, 1, 5, 3, 4),
    parent=c(-999, 6, 2, 2, 6, 5, 5),
    sister=c(-999, 5, 1, 0, 2, 4, 3),
    node_name=c("Root", "Clade_AB", "A", "B", "Clade_CD", "C", "D"),
    dist=c(0, 0.42, 0.16, 0.18, 0.50, 0.22, 0.25),
    stringsAsFactors=FALSE
)

tree = table2phylo(branch_table, name_col="node_name", dist_col="dist")
newick = ape::write.tree(tree)
tree_from_newick = ape::read.tree(text=newick)
roundtrip_table = phylo2table(tree_from_newick, name_col="node_name", dist_col="dist")
```

These calls return objects in memory and create no output files or cache.
To save Newick explicitly, use `ape::write.tree(tree, file="tree.nwk")`; the
relative path is resolved against `getwd()` and an existing file is overwritten.
Use an explicit output path for each result you want to retain.

![Newick, ape::phylo, and branch table conversion example](../man/figures/table2phylo_roundtrip.png)

## Score candidate root positions by species overlap

```r
library(rkftools)

# Edge indices in the figure refer to this unrooted object.
gene_tree = ape::unroot(species_overlap_example_tree)
root_scores = get_root_position_dependent_species_overlap_scores(gene_tree)
which(root_scores == min(root_scores)) # 7
```

Each score corresponds to the same row of `gene_tree$edge`. The example and
figure both use the unrooted tree's 13 edges; the minimum-score candidate is
edge 7. Scoring the original rooted tree instead gives 14 edges and minimum
indices 1 and 8. Unrooting changes the edge indices. Pass the same tree to
`plot_root_position_species_overlap(gene_tree)` to draw the topology and the
corresponding scores on the active graphics device.
[The README example saves the plot as a PNG](../README.md#comparing-candidate-roots-by-species-overlap).

![root-position species-overlap score example](../man/figures/root_position_species_overlap.png)

# Parallel tuning
`MAD_parallel()` automatically uses available CPU cores when `ncpu` is omitted,
caps automatic parallelism at eight cores, and avoids parallel overhead for
small trees. Root-position species-overlap scoring now uses one bidirectional
tree traversal, so its legacy `nslots` argument is accepted for compatibility
but no worker pool is needed. For a binary target root,
`get_phy2_root_in_phy1()` counts descendant tips and target-side membership in
one traversal of the search tree. Multifurcating target roots instead compare
component tip sets at candidate nodes. Both paths retain `nslots` only for
compatibility and do not create workers.

`ncpu` is capped by the number of edges and `options("rkftools.max_cores")`,
even when explicitly supplied. A nonempty `_R_CHECK_LIMIT_CORES_` other than
`0`, `false`, or `no` adds a two-core cap. With `ncpu=NULL`, trees with fewer
than 256 edges run serially; larger trees use up to eight physical cores,
leaving one detected core free when possible. No package configuration file
is read for these settings.

To cap cores globally:
```r
options(rkftools.max_cores = 8)
```

# Input validation and optional integrations

Tree and trait helpers reject disconnected trees, duplicated tip labels,
malformed species identifiers, duplicated trait rows, and non-finite values
where these would make a result unreliable. Repeated internal-node labels such
as bootstrap values remain supported. `get_parsed_args()` does not print by
default; when printing is requested, credential-like values are redacted.

Functions backed by optional packages produce an installation error naming the
required package. Install `PhylogeneticEM` or `Rphylopars` when using their
corresponding modes or imputation helper, for example with
`install.packages("PhylogeneticEM")` or `install.packages("Rphylopars")`. Reading
an existing l1ou fit does not require l1ou itself; fitting a new model is an
upstream operation, not an rkftools function.

## Argument parsing and NOTUNG input

`get_parsed_args(args, print=FALSE)` is a helper for caller-written scripts,
not a package CLI. It accepts `--name=value` and bare `--flag` (logical `TRUE`),
not separate `--name value` tokens. Numeric literals become numbers, while
leading-zero integers such as `0012` remain strings. `--flag=false` remains
the string `"false"`, not logical `FALSE`. Duplicate names are errors. The
helper does not read environment variables or configuration files, supply
application defaults, or implement `--help`; callers own those policies.

`read_notung_parsable(file, mode="D")` reads existing NOTUNG output; it does
not run NOTUNG or require its executable. Only duplication records are
supported: each `#D` line must contain exactly three whitespace-separated
fields, for example `#D g1 s1 s2`. Other record types are ignored. It returns
character columns `event`, `gn_node`, `lower_sp_node`, `upper_sp_node`; no
matching records produces a zero-row table with those same columns.

## Comparative-model output tables

`get_tree_table()`, `get_regime_table()`, `get_leaf_regimes()`, and
`get_leaf_table()` require an explicit `mode="l1ou"` or
`mode="PhylogeneticEM"`. They consume fitted objects and return data frames;
they do not fit models or save output files.

Regime and leaf tables have metadata columns `regime`, `node_name`, and
`param`, followed by trait columns. Rows are long by parameter and wide by
trait. Trait names must be unique and non-blank and must not be `regime`,
`node_name`, or `param`; ambiguous names are rejected rather than silently
renamed. Unnamed l1ou columns become `trait1`, `trait2`, and so on in both
regime and leaf tables. For l1ou, leaf parameters are `Y`, `optima`, `mu`, and
`residuals`; for PhylogeneticEM they are `imputed` and `expectations`. `get_leaf_regimes()`
instead returns `regime` and `label`. The ancestral regime is `0`.

The l1ou tree summary contains `num_shift`, `num_regime`, `num_conv_regime`,
`num_uniq_regime`, `num_species`, `num_leaf`, and `model_score`; `model_score`
is copied from the fit's `score` field, so interpret it using that fit's scoring
criterion. The PhylogeneticEM summary contains `num_shift`, `log_likelihood`,
`num_species`, and `num_leaf`. These scores are not interchangeable.
`get_bootstrap_table()` supports only l1ou (its default mode) and returns
`node_name` and `bootstrap_support`; it inserts `NA` for the root and copies
`detection.rate` without rescaling.

# Transformation contracts

`pad_short_edges()` transfers length through every ancestor while keeping all
root-to-tip distances unchanged when possible. If padding requires moving the
root, every finite root-to-tip distance increases by the same minimum amount.
`external_only=TRUE` applies the threshold to tips; internal branches still
transfer length and remain non-negative. Missing lengths remain missing and do
not constrain transfers across those edges.

`map_node_num()` distinguishes tips from unary internal nodes and matches unary
chains in ancestor order. `collapse_clades()` records original node numbers as
collapse-map keys; preserve those keys when passing its result to
`map_node_num()`. A non-root collapse preserves the path length to the first
descendant tip in the input tip order and retains unary nodes outside the
selected clade. A complete collapse uses an artificial root above the
representative tip and retains its terminal edge length. All original nodes
then map to that one tip. In both cases, a warning names the clade and its
representative when another tip would give a different length, including a
known length in place of a missing one.

`regime_table_collapse2original()` reports the label and candidate node
numbers if a name in the regime table matches several nodes in the collapsed
tree. Missing and unknown names pass through. Among original nodes mapped
to a single collapsed node, it selects the one with the most descendant
tips, using mapping order to break ties.

`get_placeholder_regime()` returns a character matrix by default.
`regime_table_collapse2original()` accepts this matrix directly and
preserves its format. To append placeholder rows to a fitted regime table
with matching traits, use
`rbind(fitted_regimes, get_placeholder_regime(tree, traits, as_data_frame=TRUE))`.
The trait columns stay numeric.

MAD takes a Newick string (not a filename) or a `phylo` object. It requires
at least three tips, complete finite branch lengths and at least one positive branch. Negative
lengths are converted to zero with a warning; an all-zero tree is rejected.
Negative input lengths are normalized before rooted inputs are unrooted for
scoring, so combining root branches cannot cancel a neighboring positive edge.

MAD treats zero-distance tip groups as one representative in its scoring
objective, while preserving all tips in every returned tree. `MAD()` and
`MAD_parallel()` have the same output modes:

| Mode | Return value |
| --- | --- |
| Omitted, `NULL`, or `"newick"` | Character vector of rooted Newick strings, one per optimal root |
| `"stats"` | Two-element list: Newick strings and a statistics data frame with one row per optimal root |
| `"full"` | Six-element list: the two `stats` elements, the unrooted tree, optimal root edge indices, per-edge deviations, and a list of rooted `phylo` trees |
| `"custom"` | Seven-element list: the six `full` elements plus per-edge root proportions (`rho`) |

The sixth element of `full` and `custom` is always a list, even with one optimal
root. Root indices and per-edge deviations correspond to the edge rows of the
returned unrooted tree. Only `custom` includes root proportions for those rows;
they are absent from `full`. Clock CV uses all returned tips. See `?MAD` for the
ordered list elements and statistics column names.

Fitted, restored, and placeholder model summaries accept both gene labels and species-only labels. As in the
existing l1ou adapter, labels without a recognizable genus/species pair count
verbatim; missing labels are rejected instead of being counted as a species.
Trait imputation accepts numeric matrices and data frames. Restoring observed
leaves only replaces cells that had non-missing observations.

`merge_replicates()` preserves the input and its class when `replicate_sep` is
empty or no replicate groups are present. When it averages groups, it returns a
data frame. Row means ignore missing values; all-missing groups remain `NA`.

`get_nearest_tips()` finds subjects sharing the nearest MRCA with the query by
the number of nodes on the query-to-MRCA path. It ignores branch lengths and
can therefore select a subject with a greater patristic distance. Its named
result contains the subject labels in `nearests` and the MRCA node number as a
character string in `mrca`.
