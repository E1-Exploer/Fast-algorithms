args <- commandArgs(TRUE)
resources <- args[1]; out <- args[2]
genes <- readLines(file.path(out, "genes.txt"))
cells <- readLines(file.path(out, "cells.txt"))
stopifnot(length(cells) == 800L)
prior <- readRDS(file.path(resources, "ligand_target_matrix_nsga2r_final.rds"))
lr <- as.data.frame(readRDS(file.path(resources, "lr_network_human_21122021.rds")))
full_shape <- dim(prior)
targets <- genes[genes %in% rownames(prior)]
ligands <- genes[genes %in% colnames(prior)]
prior <- prior[targets, ligands, drop=FALSE]
writeBin(as.double(prior), file.path(out, "prior.bin"), size=8L, endian="little")
# Use actual pairs with unit weights. Database/source strings are provenance,
# not numeric LR weights. Duplicated pairs are retained in both benchmark arms.
LR <- data.frame(ligand=lr$from, receptor=lr$to)
LR <- LR[LR$ligand %in% genes & LR$receptor %in% genes, , drop=FALSE]
cpm <- matrix(readBin(file.path(out, "cpm.bin"), "double",
                      n=length(genes)*length(cells), size=8L, endian="little"),
              nrow=length(genes), dimnames=list(genes, cells))
saveRDS(list(expression=cpm, LR=LR), file.path(out, "csomap.rds"))
jsonlite::write_json(list(
    prior_url="https://zenodo.org/records/7074291/files/ligand_target_matrix_nsga2r_final.rds",
    lr_url="https://zenodo.org/records/7074291/files/lr_network_human_21122021.rds",
    full_prior_shape=full_shape, matched_prior_shape=dim(prior),
    matched_lr_pairs=nrow(LR), target_names=targets, ligand_names=ligands,
    ligand_selection="all prior ligand columns present in the saved 2000-gene expression slice, in slice order",
    background="all prior target rows present in the saved expression slice, in slice order"
  ), file.path(out, "priors.json"), auto_unbox=TRUE, pretty=TRUE)
