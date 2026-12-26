# rkftools 0.1.23

- Add a square project logo for software listings.

# rkftools 0.1.22

- Restore regime labels from legacy placeholder matrices. Use
  `get_placeholder_regime(..., as_data_frame=TRUE)` to combine placeholders
  with fitted regime tables while keeping trait columns numeric.
- Reuse common ancestors across candidate root edges in serial and parallel
  MAD scoring.

# rkftools 0.1.21

- Preserve unary nodes outside collapsed clades and map original nodes through
  unary chains and complete-tree collapses. Warn when the representative tip
  affects the retained branch length.
- Use original row labels for every regime-table replacement and report
  ambiguous labels with their candidate node numbers. Preserve factor labels
  and empty leaf-table schemas during restoration.
- Share MAD scoring across serial and parallel execution, stabilize scoring
  across branch-length scales, and preserve tip names during rerooting.
- Consolidate tree, species, trait and model-table helpers. Reject inconsistent
  branch-table references and exclude single-tip clades from pairwise trait
  comparisons.

# rkftools 0.1.20

- Add `plot_root_position_species_overlap()` and a bundled example gene tree.
- Speed up candidate-root scoring by counting species shared among neighboring
  clades without comparing every pair of clades.

# rkftools 0.1.19

- Update the CI dependency-setup action to retain the pak library environment
  on Ubuntu runners using sudo-rs, preserving the existing R and benchmark matrix.

# rkftools 0.1.18

- Clamp negative MAD input edges before unrooting combines root branches,
  preserving adjacent positive lengths and rejecting overflow during unrooting.
- Preserve positional tip alignment for l1ou parameter matrices without row
  names, and check original row names before data-frame conversion repairs them.
- Resolve nearest-tip queries independently of matching internal-node labels.
- Compare root partitions without collisions from delimiters in tip labels.

# rkftools 0.1.17

- Simplify bootstrap-table control flow after mode validation, preserving
  support values, node ordering, and input errors.

# rkftools 0.1.16

- Preserve individual retained edge lengths when collapsing short branches in
  unary trees, including reordered edges and missing or negative lengths.
- Restore regime node names without cascading replacements, and use the same
  species parsing for original and restored model summaries.
- Name every unnamed l1ou trait column consistently. Reject duplicate, blank,
  missing, or metadata-colliding trait names in model and placeholder tables.
- Prevent overflow in weighted complementarity for large finite inputs by
  scaling the weights before summation.
- Add regressions for all six documentation-audit findings, including real
  optional-backend checks.

# rkftools 0.1.15

- Clarify installation prerequisites, branch-table IDs and missing values,
  in-memory outputs, model-table schemas, argument parsing, and parallel caps.
  Correct development-library reuse and the fitted-fixture path.
- Expand generated argument-parser and branch-conversion help without changing
  runtime behavior.

# rkftools 0.1.14

- Add repository-specific agent guidance and change-based verification routing.
  Support focused regression runs through the existing Make/testthat entrypoint
  while preserving unfiltered package and CI checks. Exclude agent-only files
  from the built R package.

# rkftools 0.1.13

- Consolidate redundant regression cases, repeated shared-validator checks, and
  shape-only smoke tests; retain topology, branch-length, alignment, and missing
  data contracts. Replace the Rphylopars mock with reordered matrix input in its
  real integration test and simplify error assertions.

# rkftools 0.1.12

- Correct MAD's built-in help and document every output mode, including the
  rooted-tree list and custom-only root proportions, without changing results.
- Document conditional return types for replicate merging, the nearest-tip
  criterion, and the binary/multifurcating root-matching paths.
- Enable Markdown in generated R help so code and function links render.
- Generate both usage figures directly from the published examples and align
  the root-scoring example with the unrooted tree's edge indices.
- Fix archived-source benchmark commands to use the development library and
  clarify standalone scripts' library configuration.

# rkftools 0.1.11

- Preserve root-to-tip distances when padding short branches, propagating length
  transfers through every ancestor for unary, binary, and multifurcating trees.
  If necessary, extend all finite root-to-tip paths by the same amount.
- Validate phylo node roles, numbering, connectivity, and parent relationships
  before traversal. Score deep trees iteratively without recursion limits.
- Preserve imputed missing cells, handle single-row replicate matrices, and
  retain numeric trait columns and species-only labels in optional integrations.
- Keep all original tips and consistent edge indices in MAD full/custom results
  with zero-distance duplicates. Support complete-clade and unary node mapping.
- Fix custom branch-table column names. Reuse integer tree indices and descendant
  caches for table conversion and count root partitions without per-edge strings.
- Split tree, trait, and model internals into focused modules without changing
  public exports. Move all smoke regressions into the standard testthat suite.
- Add real optional-backend fixtures, source-aware development commands, repeated
  correctness-checked benchmarks, and isolated dependency setup.
- Share release-R checks and coverage in CI, retain the full compatibility matrix
  on scheduled/manual runs, and check the release tarball before publication.

# rkftools 0.1.10

- Preserve zero-length root edges so root polytomies remain rooted across
  repeated branch-table conversions.
- Stabilize Brownian GLS ancestral-state estimates for very short and zero
  branches without discarding informative covariance directions.
- Restore v0.1.8 behavior for unrooted binary trees in branch-length
  transformations and reconciliation scores, and distinguish trivalent binary
  roots from true polytomies.
- Reduce root-position species-overlap scoring on high-degree nodes from cubic
  to quadratic time and add a star-tree benchmark.
- Align the README branch-table contract with multifurcation support.

# rkftools 0.1.9

- Preserve unary, binary, and multifurcating topologies in branch-table
  conversion, short-edge padding, and ultrametric adjustment.
- Generalize duplication-confidence and root-position species-overlap scoring
  to any number of child clades using maximum pairwise Jaccard overlap.
- Match multifurcating root partitions and map polytomy nodes into rooted binary
  refinements, including root polytomies.
- Estimate collapsed multifurcating clade traits with Brownian-motion GLS.
- Score multifurcating trees directly in MAD without random binary resolution.
- Add regression coverage for internal and root polytomies across conversions,
  reconciliation, branch lengths, ancestral traits, mapping, and rooting.

# rkftools 0.1.8

- Establish an 80% coverage floor from the initial 81.3% baseline.
- Make branch-table conversion symmetric for unary nodes, preserve root-edge
  lengths, and reject non-finite branch lengths.
- Add strict reusable validators for tree topology, integer node identifiers,
  logical controls, finite thresholds, and optional integration inputs.
- Replace repeated rerooting in `get_phy2_root_in_phy1()` with single-pass edge
  bipartition matching and cache pairwise trait similarities across clades.
- Centralize phylogenetic traversal indices and preallocate collapsed-table and
  placeholder-table construction.
- Make transformation helpers quiet by default with opt-in `verbose` messages,
  aggregate parsing warnings, and reject malformed NOTUNG records.
- Add focused testthat suites, optional-package integration checks, roxygen2
  function documentation, scheduled CRAN checks, R-devel CI, benchmarks, and
  release metadata automation.

# rkftools 0.1.7

- Validate branch tables before conversion and preserve zero-length branches.
- Fix trait-name alignment, replicate parsing, missing-value similarity, and
  collapsed-clade reconstruction.
- Replace repeated rerooting and clade extraction with linear-time tree
  traversals for root scoring and node-label transfer.
- Make short-branch collapse topology-aware so unrelated negative branches are
  not removed.
- Harden species parsing, command-line parsing, MAD edge cases, and input
  validation throughout the public API.
- Add optional dependency metadata, multi-platform CI, and expanded regression
  tests and documentation.
