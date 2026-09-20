args <- commandArgs(trailingOnly = TRUE)
load(args[[1]])
rows <- CellChatDB.human$interaction
rows$lr_name <- rownames(rows)
to_map <- function(df, pattern) {
  cols <- grep(pattern, colnames(df), value = TRUE)
  setNames(lapply(seq_len(nrow(df)), function(i) {
    x <- unname(unlist(df[i, cols, drop = FALSE]))
    x[!is.na(x) & nzchar(x)]
  }), rownames(df))
}
jsonlite::write_json(list(interactions = rows,
  complex_subunits = to_map(CellChatDB.human$complex, "subunit"),
  cofactor_genes = to_map(CellChatDB.human$cofactor, "cofactor")),
  args[[2]], auto_unbox = FALSE, pretty = TRUE, na = "null", dataframe = "rows")
