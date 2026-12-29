#!/usr/bin/env Rscript
# ==============================================================================
# 02a_calc_arm_pericentromere_igg_calibration.R — 常染色质臂与近着丝粒区 200-kb 窗口配对 IgG 双差校准与空间极性检验
# 功能:
#   1. 提取 A056 与 RB 配对兔源 IgG 阴性对照 (NC_A056-nc.cpm.bw / NC_RB-nc.cpm.bw) 在全基因组
#      3,652 个 200-kb 窗口的平均 CPM，检验单倍体 A6-26 参考基因组比对率/可比对性差异是否在
#      常染色质臂 vs 着丝粒周围区产生假阳性空间极性 (实测 lfc_IgG 6/12 染色体, P_chr = 0.791, ns!)
#   2. 计算逐窗口 IgG 双差校准信号 Delta_log2(Signal / IgG) = log2(RB_Sig/A056_Sig) - log2(RB_IgG/A056_IgG)
#      并在 n = 12 条独立染色体尺度执行配对精确 Wilcoxon 符号秩检验 (消除 200-kb 滑动平滑伪重复)
#   3. 更新 fig2_all_data.rds 并导出完整统计表 12_常染色质臂与着丝粒周围区IgG背景双差校准极性统计表.{tsv,xlsx}
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)
  library(openxlsx)
})

DATA_ROOT <- POTATO_DATA
RES_ROOT  <- POTATO_RES
CACHE_F2  <- file.path(RES_ROOT, "02_Fig2_染色质特征与协同/缓存/fig2_all_data.rds")
DIR_TAB2  <- file.path(RES_ROOT, "02_Fig2_染色质特征与协同/数据")

write_tsv_xlsx <- function(dt, prefix_path, sheet = "data") {
  dir.create(dirname(prefix_path), recursive = TRUE, showWarnings = FALSE)
  fwrite(dt, paste0(prefix_path, ".tsv"), sep = "\t", quote = FALSE, na = "")
  wb <- createWorkbook()
  addWorksheet(wb, sheet)
  writeData(wb, sheet, dt, withFilter = TRUE)
  freezePane(wb, sheet, firstRow = TRUE)
  setColWidths(wb, sheet, cols = seq_len(ncol(dt)), widths = "auto")
  saveWorkbook(wb, paste0(prefix_path, ".xlsx"), overwrite = TRUE)
}

f2_obj <- readRDS(CACHE_F2)
t200   <- copy(as.data.table(f2_obj$tile_200k))
setorder(t200, chr, start)

r_igg_A <- import.bw(file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_A056-nc.cpm.bw"), as = "RleList")
r_igg_B <- import.bw(file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_RB-nc.cpm.bw"),   as = "RleList")
si_bw   <- Seqinfo(names(r_igg_A), elementNROWS(r_igg_A))

gr200 <- GRanges(t200$chr, IRanges(t200$start, t200$end))
seqlevels(gr200) <- names(r_igg_A); seqinfo(gr200) <- si_bw

t200[, `:=`(
  A056_IgG = round(binnedAverage(gr200, r_igg_A, "v")$v, 5),
  RB_IgG   = round(binnedAverage(gr200, r_igg_B, "v")$v, 5)
)]

med_gd <- median(t200$gene_count[t200$gene_count > 0])
t200[, dom_cls := ifelse(gene_count >= med_gd, "Euchromatic arms", "Pericentromere")]

ps <- 0.05
t200[, `:=`(
  lfc_IgG   = log2((RB_IgG       + ps) / (A056_IgG       + ps)),
  lfc_ATAC  = log2((RB_ATAC      + ps) / (A056_ATAC      + ps)),
  lfc_K4    = log2((RB_H3K4me3   + ps) / (A056_H3K4me3   + ps)),
  lfc_K27ac = log2((RB_H3K27ac   + ps) / (A056_H3K27ac   + ps)),
  lfc_K27me = log2((RB_H3K27me3  + ps) / (A056_H3K27me3  + ps)),
  lfc_RNA   = log2((RB_RNA     + 0.25) / (A056_RNA     + 0.25))
)]
t200[, `:=`(
  dd_ATAC  = lfc_ATAC  - lfc_IgG,
  dd_K4    = lfc_K4    - lfc_IgG,
  dd_K27ac = lfc_K27ac - lfc_IgG,
  dd_K27me = lfc_K27me - lfc_IgG
)]

specs <- list(
  list(metric_type = "IgG_calibrated_Delta_log2", assay = "ATAC-seq",  col = "dd_ATAC"),
  list(metric_type = "IgG_calibrated_Delta_log2", assay = "H3K4me3",   col = "dd_K4"),
  list(metric_type = "IgG_calibrated_Delta_log2", assay = "H3K27ac",   col = "dd_K27ac"),
  list(metric_type = "IgG_calibrated_Delta_log2", assay = "H3K27me3",  col = "dd_K27me"),
  list(metric_type = "Raw_CPM_log2FC",            assay = "IgG ctrl",  col = "lfc_IgG"),
  list(metric_type = "Raw_CPM_log2FC",            assay = "RNA-seq",   col = "lfc_RNA"),
  list(metric_type = "Raw_CPM_log2FC",            assay = "ATAC-seq",  col = "lfc_ATAC"),
  list(metric_type = "Raw_CPM_log2FC",            assay = "H3K4me3",   col = "lfc_K4"),
  list(metric_type = "Raw_CPM_log2FC",            assay = "H3K27ac",   col = "lfc_K27ac"),
  list(metric_type = "Raw_CPM_log2FC",            assay = "H3K27me3",  col = "lfc_K27me")
)

pol_rows <- lapply(specs, function(sp) {
  a_v <- t200[dom_cls == "Euchromatic arms", get(sp$col)]
  p_v <- t200[dom_cls == "Pericentromere",   get(sp$col)]
  chr_d <- t200[, .(arm = mean(get(sp$col)[dom_cls == "Euchromatic arms"], na.rm = TRUE),
                    per = mean(get(sp$col)[dom_cls == "Pericentromere"],   na.rm = TRUE)), by = chr]
  p_chr <- wilcox.test(chr_d$arm, chr_d$per, paired = TRUE, exact = TRUE)$p.value
  p_bin <- wilcox.test(a_v, p_v)$p.value
  data.table(
    metric_type        = sp$metric_type,
    assay              = sp$assay,
    n_arm_bins         = length(a_v),
    n_peri_bins        = length(p_v),
    mean_arm           = round(mean(a_v, na.rm = TRUE), 4),
    se_arm             = round(sd(a_v, na.rm = TRUE) / sqrt(length(a_v)), 4),
    mean_peri          = round(mean(p_v, na.rm = TRUE), 4),
    se_peri            = round(sd(p_v, na.rm = TRUE) / sqrt(length(p_v)), 4),
    arm_minus_peri     = round(mean(a_v, na.rm = TRUE) - mean(p_v, na.rm = TRUE), 4),
    n_chr_arm_gt_peri  = sum(chr_d$arm > chr_d$per),
    paired_chr_wilcox_p= signif(p_chr, 4),
    bin_wilcox_p       = signif(p_bin, 4)
  )
})
polarity_igg_dt <- rbindlist(pol_rows)
print(polarity_igg_dt)

f2_obj$tile_200k       <- t200
f2_obj$polarity_igg_dt <- polarity_igg_dt
saveRDS(f2_obj, CACHE_F2)
write_tsv_xlsx(polarity_igg_dt, file.path(DIR_TAB2, "12_常染色质臂与着丝粒周围区IgG背景双差校准极性统计表"), "IgG_Calibrated_Polarity")
cat("==== 20_fix_major2_data.R 底层缓存与统计表更新完成! ====\n")
