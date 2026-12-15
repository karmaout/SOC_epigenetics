#!/usr/bin/env Rscript
# Run from the project root. Compare Fos status within animals and behavioral conditions across animals.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1]] else "reports/tables/Fos_DEG_class_accessibility"
review <- "results/reviewer_revision_20261108"
classes <- c("Upregulated", "Downregulated")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# F02 uses gene classes from the Fos+ vs Fos- RNA contrast within PR.
f02 <- fread(file.path(review, "tables/accessibility_relative_to_nonDEG.tsv"))
f02 <- f02[contrast == "PR_FosPositive_vs_FosNegative"]
stopifnot(all(f02$behavior_group == "P_R"), all(f02$non_DEG_CPM > 0),
          max(abs(f02$relative_log2 - log2(f02$mean_peak_CPM / f02$non_DEG_CPM))) < 1e-11,
          !anyDuplicated(f02, by = c("region", "scope", "library_id", "fos", "category")))
f02[region == "PC", region := "pPC"]
within_pr <- f02[, {
  sizes <- unique(.SD[, .(category, n_genes)])
  n_mapped <- setNames(sizes$n_genes, sizes$category)
  by_fos <- dcast(.SD[category %in% classes], library_id + category ~ fos, value.var = "relative_log2")
  by_fos[, delta := Fos_positive - Fos_negative]
  by_animal <- dcast(by_fos, library_id ~ category, value.var = "delta")
  d <- as.matrix(by_animal[, -"library_id"])
  stopifnot(nrow(d) == 3L, all(is.finite(d)), !anyDuplicated(names(n_mapped)))
  # Fixed RNA classes. Flip each animal's entire vector to preserve dependence between classes.
  signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), nrow(d))))
  observed <- sum(colMeans(d)^2)
  permuted <- rowSums((signs %*% d / nrow(d))^2)
  effect <- colMeans(d)
  list(animals = nrow(d), mapped_up = sum(n_mapped[names(n_mapped) == classes[1]]),
       mapped_down = sum(n_mapped[names(n_mapped) == classes[2]]), mapped_nonDEG = unname(n_mapped["Non-DEG"]),
       up_FosPos_minus_FosNeg_log2 = unname(effect[classes[1]]),
       down_FosPos_minus_FosNeg_log2 = unname(effect[classes[2]]),
       sign_patterns = nrow(signs), joint_sum_squared_mean_differences = observed,
       exploratory_joint_P = mean(permuted >= observed - 1e-12))
}, by = .(region, scope)]

# For the pooled PR/UR gene lists, the same region-specific genes and peaks must be used in every Fos sample.
animal_scores <- list()
sensitivity <- list()
for (reg in c("BLA", "PC")) {
  label <- if (reg == "PC") "pPC" else reg
  rna <- fread(file.path("results/VGLUT1_DEG/tables", paste0(label, "_PR_vs_UR.tsv")))
  rna[, category := fcase(FDR < .05 & logFC >= .5, classes[1],
                           FDR < .05 & logFC <= -.5, classes[2], FDR >= .05, "Non-DEG")]
  p <- readRDS(file.path(review, "inputs", paste0(reg, "_retrieval_pseudobulk.rds")))
  a <- as.data.table(p$annotation)
  s <- as.data.table(p$samples)
  s[, behavior_group := as.character(behavior_group)]
  stopifnot(identical(a$peak_id, rownames(p$ATAC)), identical(s$key, colnames(p$ATAC)),
            !anyDuplicated(s, by = c("library_id", "fos")), all(table(s$library_id) == 2L),
            setequal(s$behavior_group, c("P_R", "U_R")), all(table(s$behavior_group, s$fos) == 3L),
            !anyDuplicated(rna$gene))
  for (scope_name in c("promoter", "all_linked_peaks")) {
    keep <- !is.na(a$gene) & rowSums(p$ATAC) > 0 & (scope_name == "all_linked_peaks" | a$promoter)
    by_gene <- rowsum(p$ATAC[keep, , drop = FALSE], a$gene[keep])
    by_gene <- by_gene / as.numeric(table(a$gene[keep])[rownames(by_gene)])
    cats <- rna$category[match(rownames(by_gene), rna$gene)]
    ref <- which(cats == "Non-DEG")
    baseline <- colMeans(by_gene[ref, , drop = FALSE])
    stopifnot(length(ref) > 0, all(baseline > 0))
    for (cl in classes) {
      ix <- which(cats == cl)
      row <- data.table(region = label, scope = scope_name, RNA_class = cl,
                        RNA_genes = sum(rna$category == cl, na.rm = TRUE),
                        mapped_genes = length(ix), mapped_nonDEG = length(ref),
                        PR_minus_UR_FosPos_log2 = NA_real_, PR_minus_UR_FosNeg_log2 = NA_real_,
                        Fos_by_condition_difference_log2 = NA_real_)
      if (length(ix)) {
        # A common per-library CPM factor cancels in the class/non-DEG ratio.
        ratio <- log2(colMeans(by_gene[ix, , drop = FALSE]) / baseline)
        stopifnot(all(is.finite(ratio)), identical(names(ratio), s$key))
        scores <- s[, .(region = label, scope = scope_name, RNA_class = cl, library_id,
                         behavior_group, fos, n_cells, log2_class_over_nonDEG = as.numeric(ratio))]
        animal_scores[[length(animal_scores) + 1L]] <- scores
        shifts <- dcast(scores, library_id + behavior_group ~ fos, value.var = "log2_class_over_nonDEG")
        shifts[, fos_difference := Fos_positive - Fos_negative]
        stopifnot(all(table(shifts$behavior_group) == 3L))
        cols <- c("Fos_positive", "Fos_negative", "fos_difference")
        change <- colMeans(shifts[behavior_group == "P_R", ..cols]) - colMeans(shifts[behavior_group == "U_R", ..cols])
        stopifnot(abs(change[1] - change[2] - change[3]) < 1e-12)
        row[, `:=`(PR_minus_UR_FosPos_log2 = change[1], PR_minus_UR_FosNeg_log2 = change[2],
                  Fos_by_condition_difference_log2 = change[3])]
      }
      sensitivity[[length(sensitivity) + 1L]] <- row
    }
  }
}
stopifnot(nrow(within_pr) == 4L, all(within_pr$sign_patterns == 8L),
          all(within_pr$exploratory_joint_P >= .25))
fwrite(within_pr, file.path(out, "within_PR_Fos_by_DEG_class.tsv"), sep = "\t", na = "NA")
fwrite(rbindlist(sensitivity), file.path(out, "retrieval_DEG_classes_by_Fos.tsv"), sep = "\t", na = "NA")
fwrite(rbindlist(animal_scores), file.path(out, "retrieval_DEG_classes_by_animal.tsv"), sep = "\t", na = "NA")
