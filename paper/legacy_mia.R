# Legacy mia (Bioconductor 3.16/3.17, 2023) agglomerateByRank semantics, used by the paper:
# taxa are merged by their full lineage up to `rank` (pasted with "_", NA kept as "NA"),
# nothing is dropped for an empty rank, rows are named by that lineage string and kept in
# order of first appearance. Verified against the authors' saved outputs
# (data/qiita_*/qiita_*_ancombc2.rds): same 748 genera / 451 species, same names, same order.
# mia >= 1.13 drops empty ranks (empty.rm = TRUE) and names rows by the rank value.
legacy_agglomerate = function(x, rank) {
  ranks = mia::taxonomyRanks(x)
  k = match(rank, ranks)
  td = as.data.frame(SummarizedExperiment::rowData(x))[, ranks[seq_len(k)], drop = FALSE]
  g = apply(as.matrix(td), 1L, paste, collapse = "_")
  cnt = rowsum(SummarizedExperiment::assay(x, "counts"), g, reorder = FALSE)
  rd = SummarizedExperiment::rowData(x)[match(rownames(cnt), g), , drop = FALSE]
  for (r in ranks[seq_along(ranks) > k]) rd[[r]] = NA_character_
  rownames(rd) = rownames(cnt)
  TreeSummarizedExperiment::TreeSummarizedExperiment(
    assays = S4Vectors::SimpleList(counts = cnt),
    colData = SummarizedExperiment::colData(x), rowData = rd)
}
methods::setMethod(mia::agglomerateByRank, "TreeSummarizedExperiment",
                   function(x, rank = mia::taxonomyRanks(x)[1], ...) legacy_agglomerate(x, rank))
