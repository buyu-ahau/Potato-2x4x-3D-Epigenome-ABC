#!/usr/bin/env Rscript
# ==============================================================================
# 02b_calc_diff_peak_normalization_benchmarks.R — 四组学差异峰三种归一化策略（峰内 RiP、核内总深度 CPM、常染色质 IgG 缩放）敏感性基准
# Purpose:
#   1. Unify primary DESeq2 (RiP median-of-ratios) differential peak threshold to
#      adjusted P < 0.05 & |log2FC| >= 0.585 (1.5-fold) across Fig. 2d, Fig. 2f,
#      Fig. 2k, Fig. S2b, and Tables 05-08 (matching Fig. 1l & Fig. 2d 100%),
#      while archiving stringent |log2FC| >= 1.0 (2-fold) counts in parallel.
#   2. Scale Fig. 2f summit-centered (±3 kb) profiles & heatmap matrices to exact
#      DESeq2 RiP-normalized CPM units so peak classification and signal display
#      use the identical normalization factor.
#   3. Benchmark 4 normalization regimes across all 4 chromatin assays:
#      (1) RiP (DESeq2 median-of-ratios on union peaks — compositional peakome share)
#      (2) Total-mapped (deduplicated nuclear valid read pairs — CPM scale)
#      (3) IgG-calibrated (library size × matched euchromatic IgG control ratio)
#      (4) Out-of-peak background (reads outside union peaks — internal RoP control)
# Outputs:
#   - $POTATO_RES/02_Fig2_染色质特征与协同/数据/05_四组学品种差异峰数量汇总表.{tsv,xlsx}
#   - $POTATO_RES/02_Fig2_染色质特征与协同/数据/06_差异峰中心正负3kb信号平均曲线.{tsv,xlsx}
#   - $POTATO_RES/02_Fig2_染色质特征与协同/数据/07_四组学品种差异峰DESeq2完整注释总表.xlsx
#   - $POTATO_RES/02_Fig2_染色质特征与协同/数据/08_Figure八类候选基因染色质状态与差异峰清单.{tsv,xlsx}
#   - $POTATO_RES/02_Fig2_染色质特征与协同/数据/13_四组学差异峰三种归一化策略敏感性对比表.{tsv,xlsx}
#   - $POTATO_RES/02_Fig2_染色质特征与协同/缓存/fig2_all_data.rds
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(ChIPseeker)
  library(DESeq2)
  library(rtracklayer)
  library(openxlsx)
})

options(ChIPseeker.downstreamDistance = 3000)

DATA_ROOT   <- POTATO_DATA
SHARED_ANNO <- POTATO_ANNO
RES_ROOT    <- POTATO_RES
CS_ROOT     <- file.path(RES_ROOT, "00_ChIPseeker_注释")
OUT_ROOT    <- file.path(RES_ROOT, "02_Fig2_染色质特征与协同")
DIR_CACHE   <- file.path(OUT_ROOT, "缓存")
DIR_TABLE   <- file.path(OUT_ROOT, "数据")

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

txdb <- loadDb(file.path(CS_ROOT, "缓存/TxDb_A6-26.sqlite"))
cs_obj <- readRDS(file.path(CS_ROOT, "缓存/chipseeker_0d_all.rds"))
f1_obj <- readRDS(file.path(RES_ROOT, "01_Fig1_多组学图谱与质控/缓存/fig1_all_data.rds"))
f2_obj <- readRDS(file.path(DIR_CACHE, "fig2_all_data.rds"))
chrom_sizes <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                     header = FALSE, col.names = c("chr", "len"))
to_gr <- function(dt) GRanges(dt$chr, IRanges(dt$start, dt$end))

# Euchromatic-arm IgG background ratio (RB_IgG / A056_IgG) across n = 1,822 euchromatic 200-kb bins
t200 <- as.data.table(f2_obj$tile_200k)
med_gd <- median(t200$gene_count[t200$gene_count > 0])
igg_ratio_euchrom <- t200[gene_count >= med_gd, mean(RB_IgG) / mean(A056_IgG)]
cat(sprintf("Matched euchromatic IgG CPM ratio (RB / A056) = %.4f (log2 = %+.3f)\n",
            igg_ratio_euchrom, log2(igg_ratio_euchrom)))

# Gene annotations & TPM
tpm_mat_dt <- fread(file.path(DATA_ROOT, "04_RNA_0d/counts_tpm/RNA_0d_TPM_matrix.tsv"))
tpm_mean_dt <- tpm_mat_dt[, .(
  gene_id  = Gene_ID,
  TPM_A056 = (`A056-0d-1` + `A056-0d-2` + `A056-0d-3`) / 3,
  TPM_RB   = (`RB-0d-1`   + `RB-0d-2`   + `RB-0d-3`) / 3
)]
ann_gene <- fread(file.path(SHARED_ANNO, "merged_RNA_DEG_CUT_annotated.tsv"),
                  select = c("Gene_ID", "Preferred_name", "Description", "Ath_gene", "Ath_description"))
for (j in names(ann_gene)) set(ann_gene, which(ann_gene[[j]] %in% c("-", "")), j, NA_character_)
ann_gene[, Ath_gene := toupper(sub("\\.[0-9]+$", "", Ath_gene))]

classify_3 <- function(raw_anno) {
  fcase(grepl("^Promoter", raw_anno), "Promoter",
        grepl("^Distal", raw_anno),   "Distal Intergenic",
        default = "Genic")
}

cat("==== [1/3] Loading 16 chromatin replicate bigWigs into group mean RleLists ====\n")
bw_files <- list(
  A056_ATAC_1 = file.path(DATA_ROOT, "02_ATAC_560/bw/A056-0d-1.cpm.bw"),
  A056_ATAC_2 = file.path(DATA_ROOT, "02_ATAC_560/bw/A056-0d-2.cpm.bw"),
  RB_ATAC_1   = file.path(DATA_ROOT, "02_ATAC_560/bw/RB-0d-1.cpm.bw"),
  RB_ATAC_2   = file.path(DATA_ROOT, "02_ATAC_560/bw/RB-0d-2.cpm.bw"),
  A056_4me_1  = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-4me-0d-1.cpm.bw"),
  A056_4me_2  = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-4me-0d-2.cpm.bw"),
  RB_4me_1    = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-4me-0d-1.cpm.bw"),
  RB_4me_2    = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-4me-0d-2.cpm.bw"),
  A056_27ac_1 = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-27ac-0d-1.cpm.bw"),
  A056_27ac_2 = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-27ac-0d-2.cpm.bw"),
  RB_27ac_1   = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-27ac-0d-1.cpm.bw"),
  RB_27ac_2   = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-27ac-0d-2.cpm.bw"),
  A056_27me_1 = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-27me-0d-1.cpm.bw"),
  A056_27me_2 = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-27me-0d-2.cpm.bw"),
  RB_27me_1   = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-27me-0d-1.cpm.bw"),
  RB_27me_2   = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-27me-0d-2.cpm.bw")
)
rles <- lapply(bw_files, import.bw, as = "RleList")
mean_rle2 <- function(a, b) (rles[[a]] + rles[[b]]) / 2
grp_rles <- list(
  A056_ATAC     = mean_rle2("A056_ATAC_1", "A056_ATAC_2"),
  RB_ATAC       = mean_rle2("RB_ATAC_1",   "RB_ATAC_2"),
  A056_H3K4me3  = mean_rle2("A056_4me_1",  "A056_4me_2"),
  RB_H3K4me3    = mean_rle2("RB_4me_1",    "RB_4me_2"),
  A056_H3K27ac  = mean_rle2("A056_27ac_1", "A056_27ac_2"),
  RB_H3K27ac    = mean_rle2("RB_27ac_1",   "RB_27ac_2"),
  A056_H3K27me3 = mean_rle2("A056_27me_1", "A056_27me_2"),
  RB_H3K27me3   = mean_rle2("RB_27me_1",   "RB_27me_2")
)
rm(rles); gc()

calc_center_profile <- function(rle_obj, chr_v, center_v, flank = 3000L, bin_w = 100L) {
  nb <- as.integer(2L * flank / bin_w)
  out_m <- matrix(0, nrow = length(chr_v), ncol = nb)
  offs <- seq(-flank, flank - bin_w, by = bin_w)
  len_map <- setNames(chrom_sizes$len, chrom_sizes$chr)
  for (c_nm in unique(chr_v)) {
    idx <- which(chr_v == c_nm)
    clen <- len_map[[c_nm]]
    ctrs <- pmax(flank + 1L, pmin(center_v[idx], clen - flank))
    vec <- as.numeric(rle_obj[[c_nm]])
    if (length(vec) < clen) vec <- c(vec, rep(0, clen - length(vec)))
    csum <- c(0, cumsum(vec))
    st_m <- outer(ctrs, offs, "+")
    en_m <- st_m + bin_w - 1L
    out_m[idx, ] <- matrix((csum[as.vector(en_m) + 1L] - csum[as.vector(st_m)]) / bin_w,
                           nrow = length(idx), ncol = nb)
  }
  out_m
}

run_deseq_custom_sf <- function(cnt_m, cd, sf_vec) {
  dds <- DESeqDataSetFromMatrix(cnt_m, cd, ~ geno)
  sizeFactors(dds) <- sf_vec
  dds <- suppressMessages(estimateDispersions(dds, fitType = "local", quiet = TRUE))
  dds <- nbinomWaldTest(dds, quiet = TRUE)
  as.data.table(as.data.frame(results(dds, contrast = c("geno", "RB", "A056"))), keep.rownames = "union_id")
}

cat("==== [2/3] Running DESeq2 across 4 normalization strategies & harmonizing cutoffs ====\n")
diff_specs <- list(
  list(assay = "ATAC-seq", fc = "02_ATAC_560/counts_diff/ATAC_counts.txt",       ga = "A056_ATAC",     gb = "RB_ATAC",     ra = "A056_ATAC",     rb = "RB_ATAC"),
  list(assay = "H3K4me3",  fc = "01_CUTTag_560/counts_diff/4me/4me_counts.txt",  ga = "A056_H3K4me3",  gb = "RB_H3K4me3",  ra = "A056_H3K4me3",  rb = "RB_H3K4me3"),
  list(assay = "H3K27ac",  fc = "01_CUTTag_560/counts_diff/27ac/27ac_counts.txt",ga = "A056_H3K27ac",  gb = "RB_H3K27ac",  ra = "A056_H3K27ac",  rb = "RB_H3K27ac"),
  list(assay = "H3K27me3", fc = "01_CUTTag_560/counts_diff/27me/27me_counts.txt",ga = "A056_H3K27me3", gb = "RB_H3K27me3", ra = "A056_H3K27me3", rb = "RB_H3K27me3")
)

diff_tables <- list()
diff_summary_rows <- list()
diff_curve_rows <- list()
diff_hm_list <- list()
norm_sens_rows <- list()
wb_diff <- createWorkbook()

for (sp in diff_specs) {
  fc <- fread(file.path(DATA_ROOT, sp$fc), skip = 1)
  u_gr <- GRanges(fc$Chr, IRanges(fc$Start, fc$End))
  pA <- to_gr(cs_obj$final_anno[[sp$ga]])
  pB <- to_gr(cs_obj$final_anno[[sp$gb]])
  keep <- overlapsAny(u_gr, c(pA, pB))
  fc_sub <- fc[keep]
  u_sub_gr <- GRanges(fc_sub$Chr, IRanges(fc_sub$Start, fc_sub$End), union_id = fc_sub$Geneid)
  in_sh <- overlapsAny(u_sub_gr, pA) & overlapsAny(u_sub_gr, pB)

  cnt_m <- as.matrix(fc_sub[, 7:10, with = FALSE])
  rownames(cnt_m) <- fc_sub$Geneid
  colnames(cnt_m) <- c("A056_rep1", "A056_rep2", "RB_rep1", "RB_rep2")
  cd <- data.frame(geno = factor(c("A056", "A056", "RB", "RB"), levels = c("A056", "RB")), row.names = colnames(cnt_m))

  qa_sub    <- f1_obj$qc_all[assay == sp$assay][order(genotype, replicate)]
  tot_pairs <- qa_sub$valid_pairs
  rip_sum   <- colSums(cnt_m)
  frip_u    <- rip_sum / tot_pairs
  oop_pairs <- pmax(1, tot_pairs - rip_sum)

  # 1. Primary compositional RiP DESeq2 (exact match to Fig. 1l & Fig. 2d)
  dds_rip <- DESeq(DESeqDataSetFromMatrix(cnt_m, cd, ~ geno), quiet = TRUE)
  sf_rip  <- sizeFactors(dds_rip)
  res_rip <- as.data.table(as.data.frame(results(dds_rip, contrast = c("geno", "RB", "A056"))), keep.rownames = "union_id")

  # 2. Total-mapped deduplicated valid pairs (CPM scale)
  sf_lib  <- tot_pairs / exp(mean(log(tot_pairs)))
  res_lib <- run_deseq_custom_sf(cnt_m, cd, sf_lib)

  # 3. Matched-IgG background calibrated scale (Signal / IgG)
  eff_igg <- tot_pairs * c(1, 1, igg_ratio_euchrom, igg_ratio_euchrom)
  sf_igg  <- eff_igg / exp(mean(log(eff_igg)))
  res_igg <- run_deseq_custom_sf(cnt_m, cd, sf_igg)

  # 4. Internal out-of-peak background (RoP) validation
  sf_oop  <- oop_pairs / exp(mean(log(oop_pairs)))
  res_oop <- run_deseq_custom_sf(cnt_m, cd, sf_oop)

  for (nm_item in list(
    list(code = "RiP",       label = "RiP (Median-of-ratios)", sf = sf_rip, r = res_rip),
    list(code = "Total_CPM", label = "Total-mapped (CPM)",     sf = sf_lib, r = res_lib),
    list(code = "IgG_cal",   label = "IgG-calibrated",         sf = sf_igg, r = res_igg),
    list(code = "OutOfPeak", label = "Out-of-peak background", sf = sf_oop, r = res_oop)
  )) {
    rr <- nm_item$r
    lfc_r <- round(rr$log2FoldChange, 4)
    rb15 <- sum(!is.na(rr$padj) & rr$padj < 0.05 & lfc_r >=  0.585)
    a015 <- sum(!is.na(rr$padj) & rr$padj < 0.05 & lfc_r <= -0.585)
    rb20 <- sum(!is.na(rr$padj) & rr$padj < 0.05 & lfc_r >=  1.0)
    a020 <- sum(!is.na(rr$padj) & rr$padj < 0.05 & lfc_r <= -1.0)
    norm_sens_rows[[length(norm_sens_rows) + 1L]] <- data.table(
      assay               = sp$assay,
      norm_code           = nm_item$code,
      norm_method         = nm_item$label,
      union_peaks         = nrow(rr),
      valid_pairs_A056_M  = round(mean(tot_pairs[1:2]) / 1e6, 3),
      valid_pairs_RB_M    = round(mean(tot_pairs[3:4]) / 1e6, 3),
      union_FRiP_A056_pct = round(100 * mean(frip_u[1:2]), 2),
      union_FRiP_RB_pct   = round(100 * mean(frip_u[3:4]), 2),
      FRiP_ratio_RB_A056  = round(mean(frip_u[3:4]) / mean(frip_u[1:2]), 3),
      sf_ratio_RB_A056    = round(mean(nm_item$sf[3:4]) / mean(nm_item$sf[1:2]), 3),
      RB_up_1p5fold       = rb15,
      A056_up_1p5fold     = a015,
      total_diff_1p5fold  = rb15 + a015,
      RB_up_pct_union     = round(100 * rb15 / nrow(rr), 2),
      A056_up_pct_union   = round(100 * a015 / nrow(rr), 2),
      RB_share_of_diff_pct= round(100 * rb15 / pmax(1L, rb15 + a015), 2),
      RB_up_2fold         = rb20,
      A056_up_2fold       = a020,
      median_log2FC_union = round(median(rr$log2FoldChange, na.rm = TRUE), 3),
      median_log2FC_shared= round(median(rr$log2FoldChange[in_sh], na.rm = TRUE), 3)
    )
  }

  cs_u <- as.data.table(annotatePeak(u_sub_gr, tssRegion = c(-3000, 500), TxDb = txdb, level = "gene", verbose = FALSE))
  dt_u <- data.table(
    union_id = fc_sub$Geneid,
    assay    = sp$assay,
    chr      = fc_sub$Chr,
    start    = fc_sub$Start,
    end      = fc_sub$End,
    width    = fc_sub$End - fc_sub$Start + 1L
  )
  dt_u <- merge(dt_u, res_rip[, .(union_id, baseMean = round(baseMean, 2),
                                  log2FC_RB_vs_A056 = round(log2FoldChange, 4), pvalue, padj)],
                by = "union_id", sort = FALSE)
  dt_u <- merge(dt_u, res_lib[, .(union_id, log2FC_TotalCPM = round(log2FoldChange, 4), padj_TotalCPM = padj)],
                by = "union_id", sort = FALSE)
  dt_u <- merge(dt_u, res_igg[, .(union_id, log2FC_IgGcal = round(log2FoldChange, 4), padj_IgGcal = padj)],
                by = "union_id", sort = FALSE)

  # Unified primary threshold: padj < 0.05 & |log2FC| >= 0.585 (matching Fig. 1l & Fig. 2d!)
  dt_u[, diff_direction := fcase(
    !is.na(padj) & padj < 0.05 & log2FC_RB_vs_A056 >=  0.585, "RB_up",
    !is.na(padj) & padj < 0.05 & log2FC_RB_vs_A056 <= -0.585, "A056_up",
    default = "Stable"
  )]
  dt_u[, diff_direction_2fold := fcase(
    !is.na(padj) & padj < 0.05 & log2FC_RB_vs_A056 >=  1.0, "RB_up",
    !is.na(padj) & padj < 0.05 & log2FC_RB_vs_A056 <= -1.0, "A056_up",
    default = "Stable"
  )]
  dt_u[, diff_direction_IgGcal := fcase(
    !is.na(padj_IgGcal) & padj_IgGcal < 0.05 & log2FC_IgGcal >=  0.585, "RB_up",
    !is.na(padj_IgGcal) & padj_IgGcal < 0.05 & log2FC_IgGcal <= -0.585, "A056_up",
    default = "Stable"
  )]

  dt_u <- merge(dt_u, cs_u[, .(union_id, region_3 = classify_3(annotation), annotation, distanceToTSS, gene_id = geneId)],
                by = "union_id", sort = FALSE)
  dt_u <- merge(dt_u, ann_gene, by.x = "gene_id", by.y = "Gene_ID", all.x = TRUE, sort = FALSE)
  dt_u <- merge(dt_u, tpm_mean_dt, by = "gene_id", all.x = TRUE, sort = FALSE)
  setorder(dt_u, padj, na.last = TRUE)
  diff_tables[[sp$assay]] <- dt_u

  addWorksheet(wb_diff, sp$assay)
  writeData(wb_diff, sp$assay, dt_u, withFilter = TRUE)
  freezePane(wb_diff, sp$assay, firstRow = TRUE)

  n_rb <- sum(dt_u$diff_direction == "RB_up")
  n_a0 <- sum(dt_u$diff_direction == "A056_up")
  n_st <- sum(dt_u$diff_direction == "Stable")
  diff_summary_rows[[sp$assay]] <- data.table(
    assay         = sp$assay,
    union_peaks   = nrow(dt_u),
    RB_up         = n_rb,
    A056_up       = n_a0,
    Stable        = n_st,
    RB_up_pct     = round(100 * n_rb / nrow(dt_u), 2),
    A056_up_pct   = round(100 * n_a0 / nrow(dt_u), 2),
    RB_up_2fold   = sum(dt_u$diff_direction_2fold == "RB_up"),
    A056_up_2fold = sum(dt_u$diff_direction_2fold == "A056_up")
  )

  # Summit-centered (±3 kb) profiles & heatmap matrices converted to exact DESeq2 RiP-normalized CPM scale
  sig_sub <- dt_u[diff_direction %in% c("RB_up", "A056_up")]
  setorder(sig_sub, -log2FC_RB_vs_A056)
  ctrs <- as.integer((sig_sub$start + sig_sub$end) / 2)
  m_a056_raw <- calc_center_profile(grp_rles[[sp$ra]], sig_sub$chr, ctrs, flank = 3000L, bin_w = 100L)
  m_rb_raw   <- calc_center_profile(grp_rles[[sp$rb]], sig_sub$chr, ctrs, flank = 3000L, bin_w = 100L)

  # Exact conversion from library-CPM (reads / valid_M) to DESeq2 RiP-CPM: multiply by (valid_M / sf_rip) / geom_mean
  conv_A <- mean(tot_pairs[1:2] / 1e6) / mean(sf_rip[1:2])
  conv_B <- mean(tot_pairs[3:4] / 1e6) / mean(sf_rip[3:4])
  g_conv <- sqrt(conv_A * conv_B)
  m_a056 <- m_a056_raw * (conv_A / g_conv)
  m_rb   <- m_rb_raw   * (conv_B / g_conv)
  pos_kb <- seq(-2.95, 2.95, by = 0.10)

  for (dir_lbl in c("RB_up", "A056_up")) {
    ii <- which(sig_sub$diff_direction == dir_lbl)
    if (length(ii) == 0) next
    diff_curve_rows[[length(diff_curve_rows) + 1L]] <- data.table(
      assay        = sp$assay,
      diff_group   = dir_lbl,
      n_peaks      = length(ii),
      pos_kb       = pos_kb,
      A056_CPM     = round(colMeans(m_a056[ii, , drop = FALSE]), 4),
      RB_CPM       = round(colMeans(m_rb[ii, , drop = FALSE]), 4),
      A056_CPM_raw = round(colMeans(m_a056_raw[ii, , drop = FALSE]), 4),
      RB_CPM_raw   = round(colMeans(m_rb_raw[ii, , drop = FALSE]), 4)
    )
  }

  idx_rb_all <- which(sig_sub$diff_direction == "RB_up")
  idx_a0_all <- which(sig_sub$diff_direction == "A056_up")
  if (length(idx_rb_all) > 1L) idx_rb_all <- idx_rb_all[order(rowMeans(m_rb[idx_rb_all, 25:36, drop = FALSE]), decreasing = TRUE)]
  if (length(idx_a0_all) > 1L) idx_a0_all <- idx_a0_all[order(rowMeans(m_a056[idx_a0_all, 25:36, drop = FALSE]), decreasing = TRUE)]
  hm_keep <- c(idx_rb_all, idx_a0_all)
  diff_hm_list[[sp$assay]] <- list(
    meta     = sig_sub[hm_keep, .(union_id, diff_direction, log2FC_RB_vs_A056)],
    mat_A056 = m_a056[hm_keep, , drop = FALSE],
    mat_RB   = m_rb[hm_keep, , drop = FALSE],
    pos_kb   = pos_kb
  )
}

diff_summary_dt <- rbindlist(diff_summary_rows)
diff_curves_dt  <- rbindlist(diff_curve_rows)
norm_sens_dt    <- rbindlist(norm_sens_rows)

cat("==== [3/3] Exporting harmonized tables & updating fig2_all_data.rds ====\n")
write_tsv_xlsx(diff_summary_dt, file.path(DIR_TABLE, "05_四组学品种差异峰数量汇总表"), "Diff_summary")
write_tsv_xlsx(diff_curves_dt,  file.path(DIR_TABLE, "06_差异峰中心正负3kb信号平均曲线"), "Diff_peak_curves")
write_tsv_xlsx(norm_sens_dt,    file.path(DIR_TABLE, "13_四组学差异峰三种归一化策略敏感性对比表"), "Norm_sensitivity")

tmp_wb <- tempfile(fileext = ".xlsx")
saveWorkbook(wb_diff, tmp_wb, overwrite = TRUE)
file.copy(tmp_wb, file.path(DIR_TABLE, "07_四组学品种差异峰DESeq2完整注释总表.xlsx"), overwrite = TRUE)
unlink(tmp_wb)

cand_patterns <- list(
  "1_Tuberization_SP6A"     = "SP6A|FT|AT1G65480",
  "2_Photoperiod_BEL5_CDF1" = "BEL5|BLH1|CDF1|AT5G62430|AT5G02030",
  "3_Immunity_NPR1"         = "NPR1|AT1G64280",
  "4_Photosynthesis_LHC"    = "^LHCA|^LHCB",
  "5_Cytokinin_HK2_3_4"     = "AHK2|AHK3|AHK4|CRE1|AT5G35750|AT1G27320|AT2G01830",
  "6_Proliferation_CYCD_CDK"= "^CYCD|^CDKA|^CDKB",
  "7_Hormone_Wound_PIN_ARF" = "^PIN[1-8]|^ARF[1-9]|^IAA[1-9]|WIND1|RAP2\\.4|AT1G78080",
  "8_Regeneration_WUS_WOX"  = "^WUS$|WOX11|WOX5|AT2G17950|AT3G03660|AT3G11260"
)
all_diff_long <- rbindlist(diff_tables)
cand_hits <- list()
for (mod_nm in names(cand_patterns)) {
  pat <- cand_patterns[[mod_nm]]
  hit <- all_diff_long[
    grepl(pat, Preferred_name, ignore.case = TRUE) |
    grepl(pat, Ath_gene, ignore.case = TRUE) |
    grepl(pat, Description, ignore.case = TRUE)
  ]
  if (nrow(hit) > 0) {
    hit[, module_group := mod_nm]
    cand_hits[[mod_nm]] <- hit
  }
}
cand_genes_dt <- rbindlist(cand_hits, fill = TRUE)
if (nrow(cand_genes_dt) > 0) {
  write_tsv_xlsx(cand_genes_dt, file.path(DIR_TABLE, "08_代表性八类候选基因染色质状态与差异峰清单"), "Candidate_8_groups")
}

f2_obj$diff_summary <- diff_summary_dt
f2_obj$diff_curves  <- diff_curves_dt
f2_obj$diff_hm      <- diff_hm_list
f2_obj$cand_genes   <- cand_genes_dt
f2_obj$norm_sens    <- norm_sens_dt

tmp_rds <- tempfile(fileext = ".rds")
saveRDS(f2_obj, tmp_rds)
file.copy(tmp_rds, file.path(DIR_CACHE, "fig2_all_data.rds"), overwrite = TRUE)
unlink(tmp_rds)

cat("\n=== Harmonized Primary RiP Summary (padj < 0.05 & |log2FC| >= 0.585) ===\n")
print(diff_summary_dt)
cat("\n=== Normalization Sensitivity Summary ===\n")
print(norm_sens_dt[, .(assay, norm_code, union_FRiP_A056_pct, union_FRiP_RB_pct, sf_ratio_RB_A056,
                       RB_up_1p5fold, A056_up_1p5fold, RB_share_of_diff_pct, median_log2FC_union)], nrows = 30)
cat("==== Major Comment 3 calculation & cache update complete! ====\n")
