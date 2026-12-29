#!/usr/bin/env Rscript
# ==============================================================================
# 02_calc_fig1_qc_and_tracks.R — Fig. 1 与 Fig. S1 多组学质控、PCA、相关性与代表性轨迹计算
# 用途:
#   1. 汇总 6 组学 30 个文库 (RNA 6 + ATAC 4 + CUT&Tag 12 + Hi-C 6 + IgG 2) 测序产出与质控指标
#   2. 计算 5 组学 (RNA / ATAC / H3K4me3 / H3K27ac / H3K27me3) PCA 坐标与重复间相关性 (统一基于 IgG>=2 定稿峰集)
#   3. 利用 cumsum 精确积分从 18 个 bigWig 提取全基因组真实 TSS ±3 kb (50 bp bin, 分正负链) 富集曲线 (CPM 及 相对IgG富集倍数)
#   4. 自动优选兼具「活跃表达基因 (RNA+ATAC+K4me3+K27ac)」与「邻近沉默基因 (H3K27me3 宽域)」的代表性多组学区域轨道数据
#   5. 提取 0d ATAC 插入片段长度分布 (供 Fig. S1)
# 输入:
#   $POTATO_DATA/
#   $POTATO_RES/00_ChIPseeker_注释/缓存/{TxDb_A6-26.sqlite, chipseeker_0d_all.rds}
# 输出:
#   缓存: $POTATO_RES/01_Fig1_多组学图谱与质控/缓存/fig1_all_data.rds
#   表格: $POTATO_RES/01_Fig1_多组学图谱与质控/数据/*.{tsv,xlsx}
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(rtracklayer)
  library(openxlsx)
})

DATA_ROOT <- POTATO_DATA
CS_ROOT   <- file.path(POTATO_RES, "00_ChIPseeker_注释")
OUT_ROOT  <- file.path(POTATO_RES, "01_Fig1_多组学图谱与质控")
DIR_CACHE <- file.path(OUT_ROOT, "缓存")
DIR_TABLE <- file.path(OUT_ROOT, "数据")
dir.create(DIR_CACHE, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_TABLE, recursive = TRUE, showWarnings = FALSE)

write_tsv_xlsx <- function(dt, prefix_path, sheet = "data") {
  fwrite(dt, paste0(prefix_path, ".tsv"), sep = "\t", quote = FALSE, na = "")
  wb <- createWorkbook()
  addWorksheet(wb, sheet)
  writeData(wb, sheet, dt, withFilter = TRUE)
  freezePane(wb, sheet, firstRow = TRUE)
  setColWidths(wb, sheet, cols = seq_len(ncol(dt)), widths = "auto")
  saveWorkbook(wb, paste0(prefix_path, ".xlsx"), overwrite = TRUE)
}

txdb <- loadDb(file.path(CS_ROOT, "缓存/TxDb_A6-26.sqlite"))
cs_obj <- readRDS(file.path(CS_ROOT, "缓存/chipseeker_0d_all.rds"))
chrom_sizes <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                     header = FALSE, col.names = c("chr", "len"))

cat("==== [1/5] 汇总 6 组学全套文库测序与质控表 ====\n")
rna_qc <- fread(file.path(DATA_ROOT, "04_RNA_0d/counts_tpm/QC_summary_RNA0d.tsv"))
rna_rows <- rna_qc[, .(
  sample_id = sample,
  genotype = fifelse(grepl("^A056", sample), "A056", "RB"),
  assay = "RNA-seq",
  replicate = paste0("rep", sub(".*-", "", sample)),
  raw_read_pairs = as.numeric(input_pairs),
  align_rate_pct = as.numeric(sub("%$", "", unique_pct)),
  dup_rate_pct = NA_real_,
  valid_pairs = as.numeric(fc_assigned_pairs),
  metric_note = paste0("Exon assigned ", fc_assigned_pct)
)]

atac_qc <- fread(file.path(DATA_ROOT, "02_ATAC_560/qc/QC_summary_560.tsv"))
atac_rows <- atac_qc[, .(
  sample_id = paste0(sub("-0d-", "_ATAC_rep", sample)),
  genotype = fifelse(grepl("^A056", sample), "A056", "RB"),
  assay = "ATAC-seq",
  replicate = paste0("rep", sub(".*-", "", sample)),
  raw_read_pairs = as.numeric(input_pairs),
  align_rate_pct = as.numeric(sub("%$", "", align_rate)),
  dup_rate_pct = as.numeric(sub("%$", "", dup_rate)),
  valid_pairs = as.numeric(final_pairs),
  metric_note = sprintf("Nuclear FRiP=%.3f; NFR<100bp=%.1f%%", `核基因组FRiP`, `NFR<100bp%`)
)]

ct_qc <- fread(file.path(DATA_ROOT, "01_CUTTag_560/qc/QC_summary_560.tsv"))
mk_map <- c("4me" = "H3K4me3", "27ac" = "H3K27ac", "27me" = "H3K27me3")
ct_qc[, mark_code := sub("^(A056|RB)-([^-]+)-.*", "\\2", sample)]
ct_rows <- ct_qc[, .(
  sample_id = paste0(fifelse(grepl("^A056", sample), "A056_", "RB_"), mk_map[mark_code], "_rep", sub(".*-", "", sample)),
  genotype = fifelse(grepl("^A056", sample), "A056", "RB"),
  assay = unname(mk_map[mark_code]),
  replicate = paste0("rep", sub(".*-", "", sample)),
  raw_read_pairs = as.numeric(input_pairs),
  align_rate_pct = as.numeric(sub("%$", "", align_rate)),
  dup_rate_pct = as.numeric(sub("%$", "", dup_rate)),
  valid_pairs = as.numeric(final_pairs),
  metric_note = sprintf("FRiP=%.3f", FRiP)
)]

hic_man <- fread(file.path(DATA_ROOT, "03_HiC_0d_fixed/sample_manifest_fixed.tsv"))
hic_rows <- rbindlist(lapply(seq_len(nrow(hic_man)), function(i) {
  m <- hic_man[i]
  s <- m$server_lib_name
  sdir <- file.path(DATA_ROOT, "03_HiC_0d_fixed/stats_per_rep", s)
  pstat_f <- list.files(sdir, pattern = "mpairstat$|pairstat$", full.names = TRUE)[1]
  mstat_f <- list.files(sdir, pattern = "mergestat$", full.names = TRUE)[1]
  ps <- fread(pstat_f, comment.char = "#", header = FALSE)
  tot_p <- as.numeric(ps[V1 == "Total_pairs_processed", V2][1])
  unm_p <- as.numeric(ps[V1 == "Unmapped_pairs", V2][1])
  ms <- fread(mstat_f, header = FALSE, col.names = c("k", "v"))
  val_all <- as.numeric(ms[k == "valid_interaction", v])
  val_rmd <- as.numeric(ms[k == "valid_interaction_rmdup", v])
  cis_rmd <- as.numeric(ms[k == "cis_interaction", v])
  data.table(
    sample_id = m$sample_id,
    genotype = m$true_genotype,
    assay = "Hi-C",
    replicate = m$replicate,
    raw_read_pairs = tot_p,
    align_rate_pct = round(100 * (tot_p - unm_p) / tot_p, 2),
    dup_rate_pct = round(100 * (1 - val_rmd / val_all), 2),
    valid_pairs = val_rmd,
    metric_note = sprintf("Cis=%.1f%% (%s)", 100 * cis_rmd / val_rmd, m$swap_note)
  )
}))

qc_all_dt <- rbindlist(list(rna_rows, atac_rows, ct_rows, hic_rows))
assay_ord <- c("RNA-seq", "ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3", "Hi-C")
qc_all_dt[, assay := factor(assay, levels = assay_ord)]
setorder(qc_all_dt, assay, genotype, replicate)
write_tsv_xlsx(qc_all_dt, file.path(DIR_TABLE, "01_六组学28文库测序与质控总表"), "QC_summary")

# 按 品种×组学 汇总有效数据产出与定稿峰数
pk_cnt_map <- sapply(cs_obj$final_anno[1:8], nrow)
qc_group_dt <- qc_all_dt[, .(
  n_replicates = .N,
  total_raw_M_pairs = round(sum(raw_read_pairs) / 1e6, 2),
  mean_align_pct = round(mean(align_rate_pct, na.rm = TRUE), 2),
  total_valid_M_pairs = round(sum(valid_pairs) / 1e6, 2)
), by = .(assay, genotype)]
qc_group_dt[, final_peaks := fifelse(
  assay %in% c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3"),
  as.integer(pk_cnt_map[paste0(genotype, "_", sub("-seq$", "", as.character(assay)))]),
  NA_integer_
)]
write_tsv_xlsx(qc_group_dt, file.path(DIR_TABLE, "02_六组学按品种汇总产出表"), "Group_summary")

cat("==== [2/5] 计算 5 组学 PCA 坐标与重复间 Pearson 相关性 ====\n")
run_pca_and_cor <- function(log_mat, assay_name, genotypes, reps, top_n = 1000L) {
  rv <- apply(log_mat, 1, var)
  keep_idx <- order(rv, decreasing = TRUE)[seq_len(min(top_n, sum(rv > 0)))]
  pc <- prcomp(t(log_mat[keep_idx, , drop = FALSE]), center = TRUE, scale. = FALSE)
  ve <- round(100 * (pc$sdev^2) / sum(pc$sdev^2), 1)
  pca_dt <- data.table(
    assay = assay_name,
    sample = colnames(log_mat),
    genotype = genotypes,
    replicate = reps,
    PC1 = pc$x[, 1],
    PC2 = pc$x[, 2],
    var_PC1 = ve[1],
    var_PC2 = ve[2]
  )
  # Ensure A056 is consistently on the left (PC1 < 0) and RB on the right (PC1 > 0) for visual alignment
  if (mean(pca_dt[genotype == "RB", PC1]) < mean(pca_dt[genotype == "A056", PC1])) {
    pca_dt[, PC1 := -PC1]
  }
  cmat <- cor(log_mat, method = "pearson")
  cor_pairs <- list()
  for (gv in c("A056", "RB")) {
    idx <- which(genotypes == gv)
    cmb <- combn(idx, 2, simplify = FALSE)
    for (pair in cmb) {
      cor_pairs[[length(cor_pairs) + 1L]] <- data.table(
        assay = assay_name, genotype = gv,
        repA = colnames(log_mat)[pair[1]], repB = colnames(log_mat)[pair[2]],
        pearson_r = round(cmat[pair[1], pair[2]], 4)
      )
    }
  }
  list(pca = pca_dt, cor_within = rbindlist(cor_pairs), cor_matrix = cmat)
}

# RNA PCA
tpm_mat_dt <- fread(file.path(DATA_ROOT, "04_RNA_0d/counts_tpm/RNA_0d_TPM_matrix.tsv"))
rna_m <- as.matrix(tpm_mat_dt[, -1, with = FALSE])
rownames(rna_m) <- tpm_mat_dt$Gene_ID
rna_keep <- rowSums(rna_m >= 1) >= 3
rna_log <- log2(rna_m[rna_keep, ] + 1)
res_rna <- run_pca_and_cor(rna_log, "RNA-seq", c(rep("A056", 3), rep("RB", 3)), paste0("rep", c(1:3, 1:3)))

# Epigenomic PCAs (using featureCounts on union final IgG>=2 peaks, log2(CPM+1))
read_fc_filtered <- function(fc_path, assay_label, gr_a, gr_b) {
  fc <- fread(fc_path, skip = 1)
  u_gr <- GRanges(fc$Chr, IRanges(fc$Start, fc$End))
  keep <- overlapsAny(u_gr, c(gr_a, gr_b))
  fc_sub <- fc[keep]
  cnt_m <- as.matrix(fc_sub[, 7:10, with = FALSE])
  colnames(cnt_m) <- c("A056_rep1", "A056_rep2", "RB_rep1", "RB_rep2")
  lib_sz <- colSums(cnt_m)
  cpm_m <- sweep(cnt_m, 2, lib_sz / 1e6, "/")
  log_m <- log2(cpm_m + 1)
  run_pca_and_cor(log_m, assay_label, c("A056", "A056", "RB", "RB"), c("rep1", "rep2", "rep1", "rep2"))
}

to_gr <- function(dt) GRanges(dt$chr, IRanges(dt$start, dt$end))
res_atac <- read_fc_filtered(
  file.path(DATA_ROOT, "02_ATAC_560/counts_diff/ATAC_counts.txt"), "ATAC-seq",
  to_gr(cs_obj$final_anno$A056_ATAC), to_gr(cs_obj$final_anno$RB_ATAC)
)
res_4me <- read_fc_filtered(
  file.path(DATA_ROOT, "01_CUTTag_560/counts_diff/4me/4me_counts.txt"), "H3K4me3",
  to_gr(cs_obj$final_anno$A056_H3K4me3), to_gr(cs_obj$final_anno$RB_H3K4me3)
)
res_27ac <- read_fc_filtered(
  file.path(DATA_ROOT, "01_CUTTag_560/counts_diff/27ac/27ac_counts.txt"), "H3K27ac",
  to_gr(cs_obj$final_anno$A056_H3K27ac), to_gr(cs_obj$final_anno$RB_H3K27ac)
)
res_27me <- read_fc_filtered(
  file.path(DATA_ROOT, "01_CUTTag_560/counts_diff/27me/27me_counts.txt"), "H3K27me3",
  to_gr(cs_obj$final_anno$A056_H3K27me3), to_gr(cs_obj$final_anno$RB_H3K27me3)
)

pca_all_dt <- rbindlist(list(res_rna$pca, res_atac$pca, res_4me$pca, res_27ac$pca, res_27me$pca))
cor_within_dt <- rbindlist(list(res_rna$cor_within, res_atac$cor_within, res_4me$cor_within, res_27ac$cor_within, res_27me$cor_within))
write_tsv_xlsx(pca_all_dt, file.path(DIR_TABLE, "03_五组学PCA坐标表"), "PCA")
write_tsv_xlsx(cor_within_dt, file.path(DIR_TABLE, "04_五组学重复间Pearson相关性"), "Replicate_r")
cat("  重复相关性汇总:\n")
print(cor_within_dt[, .(mean_r = round(mean(pearson_r), 4), min_r = round(min(pearson_r), 4)), by = .(assay, genotype)])

cat("==== [3/5] 精确积分提取全基因组基因 TSS ±3 kb 四组学富集剖面 ====\n")
genes_gr <- genes(txdb)
g_dt <- data.table(
  gene_id = names(genes_gr),
  chr = as.character(seqnames(genes_gr)),
  g_start = start(genes_gr),
  g_end = end(genes_gr),
  strand = as.character(strand(genes_gr))
)
g_dt[, tss := fifelse(strand == "-", g_end, g_start)]
g_dt <- merge(g_dt, chrom_sizes, by = "chr")
FLANK <- 3000L; BIN_W <- 50L; N_BINS <- as.integer(2L * FLANK / BIN_W)
g_dt <- g_dt[tss - FLANK >= 1L & tss + FLANK <= len]

# 合并表达水平分组: Expressed (该品种均值 TPM >= 1) vs Silent (TPM < 0.1)
tpm_mean_dt <- tpm_mat_dt[, .(
  gene_id = Gene_ID,
  TPM_A056 = (`A056-0d-1` + `A056-0d-2` + `A056-0d-3`) / 3,
  TPM_RB   = (`RB-0d-1`   + `RB-0d-2`   + `RB-0d-3`) / 3
)]
g_dt <- merge(g_dt, tpm_mean_dt, by = "gene_id", all.x = TRUE)
g_dt[is.na(TPM_A056), `:=`(TPM_A056 = 0, TPM_RB = 0)]
setorder(g_dt, chr, tss)

# 超快 cumsum 向量化函数: 返回 nrow(g_dt) × N_BINS 矩阵
calc_tss_matrix_bw <- function(bw_path, g_tbl) {
  rle_list <- import.bw(bw_path, as = "RleList")
  out_mat <- matrix(0, nrow = nrow(g_tbl), ncol = N_BINS)
  offsets <- seq(-FLANK, FLANK - BIN_W, by = BIN_W)
  for (c_nm in unique(g_tbl$chr)) {
    if (!c_nm %in% names(rle_list)) next
    idx_rows <- which(g_tbl$chr == c_nm)
    sub_g <- g_tbl[idx_rows]
    vec <- as.numeric(rle_list[[c_nm]])
    if (length(vec) < sub_g$len[1]) vec <- c(vec, rep(0, sub_g$len[1] - length(vec)))
    csum <- c(0, cumsum(vec))
    # n_genes_chr × N_BINS
    st_mat <- outer(sub_g$tss, offsets, "+")
    en_mat <- st_mat + BIN_W - 1L
    val_mat <- matrix((csum[as.vector(en_mat) + 1L] - csum[as.vector(st_mat)]) / BIN_W,
                      nrow = nrow(sub_g), ncol = N_BINS)
    neg_idx <- which(sub_g$strand == "-")
    if (length(neg_idx) > 0) {
      val_mat[neg_idx, ] <- val_mat[neg_idx, N_BINS:1, drop = FALSE]
    }
    out_mat[idx_rows, ] <- val_mat
  }
  out_mat
}

bw_specs <- list(
  A056_IgG     = file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_A056-nc.cpm.bw"),
  RB_IgG       = file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_RB-nc.cpm.bw"),
  A056_ATAC_1  = file.path(DATA_ROOT, "02_ATAC_560/bw/A056-0d-1.cpm.bw"),
  A056_ATAC_2  = file.path(DATA_ROOT, "02_ATAC_560/bw/A056-0d-2.cpm.bw"),
  RB_ATAC_1    = file.path(DATA_ROOT, "02_ATAC_560/bw/RB-0d-1.cpm.bw"),
  RB_ATAC_2    = file.path(DATA_ROOT, "02_ATAC_560/bw/RB-0d-2.cpm.bw"),
  A056_4me_1   = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-4me-0d-1.cpm.bw"),
  A056_4me_2   = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-4me-0d-2.cpm.bw"),
  RB_4me_1     = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-4me-0d-1.cpm.bw"),
  RB_4me_2     = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-4me-0d-2.cpm.bw"),
  A056_27ac_1  = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-27ac-0d-1.cpm.bw"),
  A056_27ac_2  = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-27ac-0d-2.cpm.bw"),
  RB_27ac_1    = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-27ac-0d-1.cpm.bw"),
  RB_27ac_2    = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-27ac-0d-2.cpm.bw"),
  A056_27me_1  = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-27me-0d-1.cpm.bw"),
  A056_27me_2  = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-27me-0d-2.cpm.bw"),
  RB_27me_1    = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-27me-0d-1.cpm.bw"),
  RB_27me_2    = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-27me-0d-2.cpm.bw")
)

tss_tsv_file <- file.path(DIR_TABLE, "05_四组学TSS正负3kb信号富集曲线.tsv")
if (file.exists(tss_tsv_file)) {
  cat("  [复用已算好的 TSS 剖面表]\n")
  tss_profile_dt <- fread(tss_tsv_file)
} else {
  tss_mats <- list()
  for (nm in names(bw_specs)) {
    tss_mats[[nm]] <- calc_tss_matrix_bw(bw_specs[[nm]], g_dt)
  }

  bin_centers <- seq(-FLANK + BIN_W / 2, FLANK - BIN_W / 2, by = BIN_W)
  group_pairs <- list(
    list(geno = "A056", assay = "ATAC-seq", m1 = "A056_ATAC_1", m2 = "A056_ATAC_2", igg = "A056_IgG", tpm_col = "TPM_A056"),
    list(geno = "RB",   assay = "ATAC-seq", m1 = "RB_ATAC_1",   m2 = "RB_ATAC_2",   igg = "RB_IgG",   tpm_col = "TPM_RB"),
    list(geno = "A056", assay = "H3K4me3",  m1 = "A056_4me_1",  m2 = "A056_4me_2",  igg = "A056_IgG", tpm_col = "TPM_A056"),
    list(geno = "RB",   assay = "H3K4me3",  m1 = "RB_4me_1",    m2 = "RB_4me_2",    igg = "RB_IgG",   tpm_col = "TPM_RB"),
    list(geno = "A056", assay = "H3K27ac",  m1 = "A056_27ac_1", m2 = "A056_27ac_2", igg = "A056_IgG", tpm_col = "TPM_A056"),
    list(geno = "RB",   assay = "H3K27ac",  m1 = "RB_27ac_1",   m2 = "RB_27ac_2",   igg = "RB_IgG",   tpm_col = "TPM_RB"),
    list(geno = "A056", assay = "H3K27me3", m1 = "A056_27me_1", m2 = "A056_27me_2", igg = "A056_IgG", tpm_col = "TPM_A056"),
    list(geno = "RB",   assay = "H3K27me3", m1 = "RB_27me_1",   m2 = "RB_27me_2",   igg = "RB_IgG",   tpm_col = "TPM_RB")
  )

  prof_rows <- list()
  for (gp in group_pairs) {
    sig_m <- (tss_mats[[gp$m1]] + tss_mats[[gp$m2]]) / 2
    igg_m <- tss_mats[[gp$igg]]
    tpm_v <- g_dt[[gp$tpm_col]]
    sets <- list(
      All_genes       = seq_len(nrow(g_dt)),
      Expressed_TPM1  = which(tpm_v >= 1),
      Silent_TPM0.1   = which(tpm_v < 0.1)
    )
    for (snm in names(sets)) {
      idx <- sets[[snm]]
      ms <- colMeans(sig_m[idx, , drop = FALSE])
      mi <- colMeans(igg_m[idx, , drop = FALSE])
      prof_rows[[length(prof_rows) + 1L]] <- data.table(
        genotype = gp$geno,
        assay = gp$assay,
        gene_set = snm,
        n_genes = length(idx),
        pos_bp = bin_centers,
        mean_CPM = round(ms, 4),
        igg_CPM = round(mi, 4),
        ratio_over_IgG = round((ms + 0.02) / (mi + 0.02), 4),
        log2_over_IgG = round(log2((ms + 0.02) / (mi + 0.02)), 4)
      )
    }
  }
  tss_profile_dt <- rbindlist(prof_rows)
  write_tsv_xlsx(tss_profile_dt, file.path(DIR_TABLE, "05_四组学TSS正负3kb信号富集曲线"), "TSS_profiles")
}

# 补充 H3K27me3 定稿峰靶基因 vs 普通表达基因的 fold/IgG 剖面 (仅读 6 个小 bw, ~3秒)
if (!"Polycomb_target" %in% unique(tss_profile_dt$gene_set)) {
  cat("  [补充计算 H3K27me3 靶基因 vs 活跃非靶基因 fold/IgG 剖面]\n")
  bin_centers <- seq(-FLANK + BIN_W / 2, FLANK - BIN_W / 2, by = BIN_W)
  me_bw_keys <- c("A056_27me_1", "A056_27me_2", "A056_IgG", "RB_27me_1", "RB_27me_2", "RB_IgG")
  me_mats <- lapply(setNames(me_bw_keys, me_bw_keys), function(k) calc_tss_matrix_bw(bw_specs[[k]], g_dt))
  g_body_gr <- GRanges(g_dt$chr, IRanges(pmax(1L, g_dt$g_start - 2000L), pmin(g_dt$len, g_dt$g_end + 500L)))
  extra_me <- list()
  for (gv in c("A056", "RB")) {
    sig_m <- (me_mats[[paste0(gv, "_27me_1")]] + me_mats[[paste0(gv, "_27me_2")]]) / 2
    igg_m <- me_mats[[paste0(gv, "_IgG")]]
    me_pk_gr <- to_gr(cs_obj$final_anno[[paste0(gv, "_H3K27me3")]])
    has_me <- overlapsAny(g_body_gr, me_pk_gr)
    tpm_v <- g_dt[[paste0("TPM_", gv)]]
    sets_me <- list(
      Polycomb_target = which(has_me & tpm_v < 1),
      Active_nonTarget = which(!has_me & tpm_v >= 1)
    )
    for (snm in names(sets_me)) {
      idx <- sets_me[[snm]]
      ms <- colMeans(sig_m[idx, , drop = FALSE])
      mi <- colMeans(igg_m[idx, , drop = FALSE])
      extra_me[[length(extra_me) + 1L]] <- data.table(
        genotype = gv, assay = "H3K27me3", gene_set = snm, n_genes = length(idx),
        pos_bp = bin_centers, mean_CPM = round(ms, 4), igg_CPM = round(mi, 4),
        ratio_over_IgG = round((ms + 0.02) / (mi + 0.02), 4),
        log2_over_IgG = round(log2((ms + 0.02) / (mi + 0.02)), 4)
      )
    }
  }
  tss_profile_dt <- rbindlist(list(tss_profile_dt, rbindlist(extra_me)))
  write_tsv_xlsx(tss_profile_dt, file.path(DIR_TABLE, "05_四组学TSS正负3kb信号富集曲线"), "TSS_profiles")
}

cat("==== [4/5] 优选代表性基因组多组学展示窗口 (Fig. 1E) ====\n")
k27me_shared <- subsetByOverlaps(
  to_gr(cs_obj$final_anno$A056_H3K27me3[width >= 1000]),
  to_gr(cs_obj$final_anno$RB_H3K27me3[width >= 1000])
)
act_a <- subsetByOverlaps(to_gr(cs_obj$final_anno$A056_H3K4me3), to_gr(cs_obj$final_anno$A056_H3K27ac))
act_b <- subsetByOverlaps(to_gr(cs_obj$final_anno$RB_H3K4me3), to_gr(cs_obj$final_anno$RB_H3K27ac))
act_shared <- subsetByOverlaps(act_a, act_b)
atac_shared <- subsetByOverlaps(to_gr(cs_obj$final_anno$A056_ATAC), to_gr(cs_obj$final_anno$RB_ATAC))

cand_scores <- lapply(seq_len(length(k27me_shared)), function(i) {
  p_me <- k27me_shared[i]
  c_nm <- as.character(seqnames(p_me))
  c_len <- chrom_sizes[chr == c_nm, len]
  mid <- as.integer((start(p_me) + end(p_me)) / 2)
  w_st <- max(1L, min(mid - 35000L, c_len - 70000L))
  w_en <- w_st + 70000L
  win_gr <- GRanges(c_nm, IRanges(w_st, w_en))
  n_act <- countOverlaps(win_gr, act_shared)
  n_atac <- countOverlaps(win_gr, atac_shared)
  in_g <- g_dt[chr == c_nm & g_start >= w_st & g_end <= w_en]
  n_hi_exp <- sum(in_g$TPM_A056 >= 15 & in_g$TPM_RB >= 15)
  n_silent <- sum(in_g$TPM_A056 < 0.5 & in_g$TPM_RB < 0.5)
  crowd_pen <- ifelse(nrow(in_g) >= 3L & nrow(in_g) <= 12L, 2000, -4000)
  data.table(
    chr = c_nm, win_start = w_st, win_end = w_en,
    me_start = start(p_me), me_end = end(p_me),
    me_width = width(p_me), n_act = n_act, n_atac = n_atac,
    n_hi_exp = n_hi_exp, n_silent = n_silent, n_genes = nrow(in_g),
    score = 2.5 * width(p_me) + 900 * n_act + 1100 * n_atac + 1500 * n_hi_exp + 800 * n_silent + crowd_pen
  )
})
cand_dt <- rbindlist(cand_scores)
setorder(cand_dt, -score)
best_win <- cand_dt[1]
cat(sprintf("  选中代表性窗口: %s:%s-%s (活跃共定位峰=%d, 高表达基因=%d, 沉默H3K27me3区宽=%d bp)\n",
            best_win$chr, format(best_win$win_start, big.mark = ","), format(best_win$win_end, big.mark = ","),
            best_win$n_act, best_win$n_hi_exp, best_win$me_width))

extract_window_binned <- function(bw_paths, chr_nm, st, en, bin_w = 50L) {
  sel <- GRanges(chr_nm, IRanges(st, en))
  bins_st <- seq(st, en - bin_w + 1L, by = bin_w)
  mats <- lapply(bw_paths, function(p) {
    cov_rle <- import.bw(p, which = sel, as = "RleList")[[chr_nm]]
    v <- as.numeric(Views(cov_rle, start = st, end = en)[[1]])
    colMeans(matrix(v[seq_len(length(bins_st) * bin_w)], nrow = bin_w))
  })
  Reduce("+", mats) / length(mats)
}

w_chr <- best_win$chr; w_st <- best_win$win_start; w_en <- best_win$win_end; t_bin <- 50L
pos_mid <- seq(w_st, w_en - t_bin + 1L, by = t_bin) + t_bin / 2

track_specs <- list(
  list(assay = "RNA-seq",  geno = "A056", files = file.path(DATA_ROOT, "04_RNA_0d/bw", paste0("A056-0d-", 1:3, ".cpm.bw"))),
  list(assay = "RNA-seq",  geno = "RB",   files = file.path(DATA_ROOT, "04_RNA_0d/bw", paste0("RB-0d-",   1:3, ".cpm.bw"))),
  list(assay = "ATAC-seq", geno = "A056", files = file.path(DATA_ROOT, "02_ATAC_560/bw", paste0("A056-0d-", 1:2, ".cpm.bw"))),
  list(assay = "ATAC-seq", geno = "RB",   files = file.path(DATA_ROOT, "02_ATAC_560/bw", paste0("RB-0d-",   1:2, ".cpm.bw"))),
  list(assay = "H3K4me3",  geno = "A056", files = file.path(DATA_ROOT, "01_CUTTag_560/bw", paste0("A056-4me-0d-", 1:2, ".cpm.bw"))),
  list(assay = "H3K4me3",  geno = "RB",   files = file.path(DATA_ROOT, "01_CUTTag_560/bw", paste0("RB-4me-0d-",   1:2, ".cpm.bw"))),
  list(assay = "H3K27ac",  geno = "A056", files = file.path(DATA_ROOT, "01_CUTTag_560/bw", paste0("A056-27ac-0d-", 1:2, ".cpm.bw"))),
  list(assay = "H3K27ac",  geno = "RB",   files = file.path(DATA_ROOT, "01_CUTTag_560/bw", paste0("RB-27ac-0d-",   1:2, ".cpm.bw"))),
  list(assay = "H3K27me3", geno = "A056", files = file.path(DATA_ROOT, "01_CUTTag_560/bw", paste0("A056-27me-0d-", 1:2, ".cpm.bw"))),
  list(assay = "H3K27me3", geno = "RB",   files = file.path(DATA_ROOT, "01_CUTTag_560/bw", paste0("RB-27me-0d-",   1:2, ".cpm.bw")))
)
track_dt <- rbindlist(lapply(track_specs, function(ts) {
  data.table(chr = w_chr, pos = pos_mid, assay = ts$assay, genotype = ts$geno,
             cpm = round(extract_window_binned(ts$files, w_chr, w_st, w_en, t_bin), 4))
}))

win_gr <- GRanges(w_chr, IRanges(w_st, w_en))
ex_ov <- subsetByOverlaps(exonsBy(txdb, by = "gene"), win_gr)
ex_dt <- rbindlist(lapply(names(ex_ov), function(gid) {
  e <- reduce(ex_ov[[gid]])
  data.table(gene_id = gid, chr = w_chr, start = pmax(start(e), w_st), end = pmin(end(e), w_en),
             strand = as.character(strand(e))[1])
}))
gn_ov <- subsetByOverlaps(genes_gr, win_gr)
gn_dt <- data.table(
  gene_id = names(gn_ov), chr = w_chr,
  start = pmax(start(gn_ov), w_st), end = pmin(end(gn_ov), w_en),
  strand = as.character(strand(gn_ov))
)
gn_dt <- merge(gn_dt, tpm_mean_dt, by = "gene_id", all.x = TRUE)

cat("==== [5/5] 整理 ATAC 插入片段长度分布 (供 Fig. S1) ====\n")
frag_path <- POTATO_FRAG
frag_dt <- NULL
if (file.exists(frag_path)) {
  raw_frag <- fread(frag_path)
  frag_dt <- raw_frag[grepl("^new_", sample) & len >= 30 & len <= 700]
  frag_dt[, sample_clean := sub("^new_", "", sample)]
  frag_dt[, genotype := fifelse(grepl("^A056", sample_clean), "A056", "RB")]
  frag_dt[, density_pct := 100 * count / sum(count), by = sample_clean]
  write_tsv_xlsx(frag_dt, file.path(DIR_TABLE, "06_ATAC插入片段长度分布"), "Fragment_length")
}

saveRDS(list(
  qc_all = qc_all_dt,
  qc_group = qc_group_dt,
  pca_all = pca_all_dt,
  cor_within = cor_within_dt,
  dist_3 = cs_obj$dist_3,
  dist_12 = cs_obj$dist_12,
  tss_profile = tss_profile_dt,
  locus = list(window = best_win, tracks = track_dt, genes = gn_dt, exons = ex_dt, cand_top10 = head(cand_dt, 10)),
  frag_dt = frag_dt
), file.path(DIR_CACHE, "fig1_all_data.rds"))

cat("==== Fig. 1 全套底层数据计算完成! 目录:", OUT_ROOT, "====\n")
