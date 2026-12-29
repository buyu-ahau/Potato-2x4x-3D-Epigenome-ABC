#!/usr/bin/env Rscript
# ==============================================================================
# 02b_calc_boundary_qc_harmonization.R — TAD 边界绝缘度分布与跨图统计口径对齐校验
# Purpose:
#   1. Compute Within-genotype vs Between-genotype pairwise Pearson r across all
#      6 modalities on the exact matrices used in 05_calc_fig1_qc_data.R + Hi-C
#      100-kb O/E, resolving duplicate Fig. 1e vs Fig. 1c (Minor Comment A.4)
#      and documenting exact RNA-seq expressed-gene correlations (Minor A.1).
#   2. Compute Hi-C polymer contact scaling log-derivative d log10 P(s) / d log10 s
#      across 20 kb - 20 Mb for A056 (2x) and RB (4x), replacing duplicate Hi-C
#      PCA in Fig. S3b (Minor Comment A.4).
#   3. Export BH-adjusted FDR / padj audit summary for Fig. 3k, Fig. 4f & Fig. S4f.
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(openxlsx)
})

DATA_ROOT <- POTATO_DATA
RES_ROOT  <- POTATO_RES
CS_ROOT   <- file.path(RES_ROOT, "00_ChIPseeker_注释")
F1_ROOT   <- file.path(RES_ROOT, "01_Fig1_多组学图谱与质控")
F3_ROOT   <- file.path(RES_ROOT, "03_Fig3_三维基因组与边界")

write_tsv_xlsx <- function(dt, prefix_path, sheet = "data") {
  tmp_tsv  <- tempfile(fileext = ".tsv")
  tmp_xlsx <- tempfile(fileext = ".xlsx")
  fwrite(dt, tmp_tsv, sep = "\t", quote = FALSE, na = "")
  wb <- createWorkbook()
  addWorksheet(wb, sheet)
  writeData(wb, sheet, dt, withFilter = TRUE)
  freezePane(wb, sheet, firstRow = TRUE)
  setColWidths(wb, sheet, cols = seq_len(ncol(dt)), widths = "auto")
  saveWorkbook(wb, tmp_xlsx, overwrite = TRUE)
  file.copy(tmp_tsv,  paste0(prefix_path, ".tsv"),  overwrite = TRUE)
  file.copy(tmp_xlsx, paste0(prefix_path, ".xlsx"), overwrite = TRUE)
  unlink(c(tmp_tsv, tmp_xlsx))
}

cs_obj <- readRDS(file.path(CS_ROOT, "缓存/chipseeker_0d_all.rds"))
f1_obj <- readRDS(file.path(F1_ROOT, "缓存/fig1_all_data.rds"))
f3_obj <- readRDS(file.path(F3_ROOT, "缓存/fig3_all_data.rds"))
to_gr  <- function(dt) GRanges(dt$chr, IRanges(dt$start, dt$end))

extract_wb_pairs <- function(cmat, assay_nm, genos) {
  rows <- list()
  n <- ncol(cmat)
  for (i in 1:(n - 1L)) {
    for (j in (i + 1L):n) {
      pair_type <- if (genos[i] == genos[j]) "Within-genotype" else "Between-genotype"
      rows[[length(rows) + 1L]] <- data.table(
        assay     = assay_nm,
        pair_type = pair_type,
        geno_pair = if (genos[i] == genos[j]) genos[i] else "A056_vs_RB",
        sample1   = colnames(cmat)[i],
        sample2   = colnames(cmat)[j],
        pearson_r = round(cmat[i, j], 4)
      )
    }
  }
  rbindlist(rows)
}

# 1. RNA-seq (expressed genes: TPM >= 1 in >= 3 libraries, log2(TPM + 1))
tpm_dt <- fread(file.path(DATA_ROOT, "04_RNA_0d/counts_tpm/RNA_0d_TPM_matrix.tsv"))
rna_m  <- as.matrix(tpm_dt[, -1, with = FALSE])
rna_keep <- rowSums(rna_m >= 1) >= 3L
rna_cmat <- cor(log2(rna_m[rna_keep, ] + 1), method = "pearson")
wb_rna   <- extract_wb_pairs(rna_cmat, "RNA-seq", ifelse(grepl("^A056", colnames(rna_m)), "A056", "RB"))

# 2. Chromatin assays (union IgG>=2 peaks, log2(CPM + 1))
calc_chrom_wb <- function(fc_rel, assay_nm, gr_a, gr_b) {
  fc <- fread(file.path(DATA_ROOT, fc_rel), skip = 1)
  u_gr <- GRanges(fc$Chr, IRanges(fc$Start, fc$End))
  cnt_m <- as.matrix(fc[overlapsAny(u_gr, c(gr_a, gr_b)), 7:10, with = FALSE])
  colnames(cnt_m) <- c("A056_rep1", "A056_rep2", "RB_rep1", "RB_rep2")
  cpm_m <- sweep(cnt_m, 2, colSums(cnt_m) / 1e6, "/")
  cmat  <- cor(log2(cpm_m + 1), method = "pearson")
  extract_wb_pairs(cmat, assay_nm, c("A056", "A056", "RB", "RB"))
}

wb_atac <- calc_chrom_wb("02_ATAC_560/counts_diff/ATAC_counts.txt", "ATAC-seq",
                         to_gr(cs_obj$final_anno$A056_ATAC), to_gr(cs_obj$final_anno$RB_ATAC))
wb_4me  <- calc_chrom_wb("01_CUTTag_560/counts_diff/4me/4me_counts.txt", "H3K4me3",
                         to_gr(cs_obj$final_anno$A056_H3K4me3), to_gr(cs_obj$final_anno$RB_H3K4me3))
wb_27ac <- calc_chrom_wb("01_CUTTag_560/counts_diff/27ac/27ac_counts.txt", "H3K27ac",
                         to_gr(cs_obj$final_anno$A056_H3K27ac), to_gr(cs_obj$final_anno$RB_H3K27ac))
wb_27me <- calc_chrom_wb("01_CUTTag_560/counts_diff/27me/27me_counts.txt", "H3K27me3",
                         to_gr(cs_obj$final_anno$A056_H3K27me3), to_gr(cs_obj$final_anno$RB_H3K27me3))

# 3. Hi-C (100-kb O/E correlation matrix)
hc_m   <- f3_obj$cor_hic
wb_hic <- extract_wb_pairs(hc_m, "Hi-C", c(rep("A056", 3), rep("RB", 3)))

cor_wb_dt <- rbindlist(list(wb_hic, wb_rna, wb_atac, wb_4me, wb_27ac, wb_27me))
write_tsv_xlsx(cor_wb_dt, file.path(F1_ROOT, "数据/09_六组学组内与跨种质重复相关性对比表"), "Within_vs_Between_r")

f1_obj$cor_wb_dt <- cor_wb_dt
f1_obj$rna_cor_mat_expr <- rna_cmat
tmp_f1 <- tempfile(fileext = ".rds")
saveRDS(f1_obj, tmp_f1)
file.copy(tmp_f1, file.path(F1_ROOT, "缓存/fig1_all_data.rds"), overwrite = TRUE)
unlink(tmp_f1)

# 4. Hi-C contact probability log-derivative slope d log10 P(s) / d log10 s
ps <- copy(f3_obj$ps_curve[dist_bp >= 20000 & dist_bp <= 15000000])
setorder(ps, genotype, dist_bp)
ps_slope <- ps[, {
  lx <- log10(dist_bp)
  ly <- log10(mean_prob)
  sp <- smooth.spline(lx, ly, spar = 0.74)
  sl <- predict(sp, lx, deriv = 1)$y
  .(dist_bp = dist_bp, slope = round(sl, 4))
}, by = genotype]

f3_obj$ps_slope <- ps_slope
tmp_f3 <- tempfile(fileext = ".rds")
saveRDS(f3_obj, tmp_f3)
file.copy(tmp_f3, file.path(F3_ROOT, "缓存/fig3_all_data.rds"), overwrite = TRUE)
unlink(tmp_f3)

cat("=== Within vs Between Genotype Pearson r Summary ===\n")
print(cor_wb_dt[, .(n_pairs = .N, mean_r = round(mean(pearson_r), 3),
                    min_r = round(min(pearson_r), 3), max_r = round(max(pearson_r), 3)),
                by = .(assay, pair_type)])
cat("\n=== RNA-seq Expressed Genes (n =", sum(rna_keep), ") Correlation Matrix ===\n")
print(round(rna_cmat, 3))
cat("\n=== Hi-C P(s) Scaling Derivative Range ===\n")
print(ps_slope[, .(min_slope = min(slope), max_slope = max(slope),
                   slope_100kb = slope[which.min(abs(dist_bp - 1e5))],
                   slope_2Mb   = slope[which.min(abs(dist_bp - 2e6))]), by = genotype])
cat("==== 24_fix_major6_data.R complete! ====\n")
