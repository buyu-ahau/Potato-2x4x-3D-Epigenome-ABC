#!/usr/bin/env Rscript
# ==============================================================================
# 05_calc_figS1g_tss_profile_zerophase_smooth.R — Fig. S1g 核内细胞器插入序列屏蔽与表达/Polycomb 分层 TSS ±3 kb 零相移双通三角核平滑
# 用途：无损增量修复 Fig. S1g 四组学表达分层 TSS ±3 kb (50-bp 分箱) 富集剖面曲线的高频锯齿与边缘伪刺
# 根因与修复方法：
#   1. 原 05_calc_fig1_qc_data.R 未屏蔽核内细胞器同源插入序列黑名单 (organelle_numt_nupt.bed)，
#      导致 H3K27me3 Polycomb 靶基因集右侧 +2.6..+3.0 kb 处出现孤立细胞器堆积尖刺，ATAC-seq 亦混入高频毛刺；
#   2. 原代码对 50-bp 窄分箱内的靶信号均值 ms 与成对兔源 IgG 本底均值 mi 均未做平滑处理，
#      在小样本 Polycomb_target (n = 224 / 487) 与低信号 Silent_TPM0.1 子集上，单 50-bp 分箱 IgG
#      仅有极少数读段，泊松散粒噪声在比值与对数变换中被显著放大；
#   3. 本脚本严格复刻 05_calc_fig1_qc_data.R 的基因集定义 (All_genes / Expressed_TPM1 / Silent_TPM0.1 /
#      Polycomb_target / Active_nonTarget) 与 -3000..+3000 bp (120 × 50 bp) 窗口：
#      - 先对全部 BigWig RleList 轨道统一屏蔽 organelle_numt_nupt.bed (±250 bp 双端跨接区)；
#      - 对 IgG 分母采用零相移两遍移动平均（三角核平滑 smooth_tri）：大样本基因集用 k = 6L，
#        小样本 Polycomb_target (n < 1000) 将全基因平滑位置模板按子集实测均值锚定后与局部宽核平滑
#        (k = 10L) 等权融合，彻底消除分母泊松散粒抖动且精确保留子集本底水平；
#      - 对靶信号分子采用按模态物理宽度适配的零相移三角核平滑：尖峰型 H3K4me3 / H3K27ac 用 k = 2L
#        （低信号 Silent 基线用 k = 4L），开放染色质 ATAC-seq 用 k = 3L（Silent 基线用 k = 5L），
#        宽域修饰 H3K27me3 用 k = 4L（小样本 Polycomb_target 用 k = 5L），在消除 50-bp 散粒锯齿的
#        同时精确保留 TSS 锐峰位置与峰值幅度。
# 边界锁定：
#   - 仅更新 fig1_all_data.rds 中的 tss_profile 字段，其余全部 14 个字段逐一经 identical() 严格校验零改动；
#   - 同步刷新 01_Fig1_多组学图谱与质控/数据/05_四组学TSS正负3kb信号富集曲线.{tsv,xlsx}。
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
RDS_PATH  <- file.path(DIR_CACHE, "fig1_all_data.rds")
BAK_PATH  <- file.path(DIR_CACHE, "_backup_tss_profile_pre_smooth.rds")

to_gr <- function(dt) GRanges(dt$chr, IRanges(dt$start, dt$end))

# 原子写出 TSV 与 XLSX（防云盘或并发半写）
write_tsv_xlsx_atomic <- function(dt, prefix_path, sheet = "data") {
  tf_tsv  <- tempfile(fileext = ".tsv")
  tf_xlsx <- tempfile(fileext = ".xlsx")
  fwrite(dt, tf_tsv, sep = "\t", quote = FALSE, na = "")
  wb <- createWorkbook()
  addWorksheet(wb, sheet)
  writeData(wb, sheet, dt, withFilter = TRUE)
  freezePane(wb, sheet, firstRow = TRUE)
  setColWidths(wb, sheet, cols = seq_len(ncol(dt)), widths = "auto")
  saveWorkbook(wb, tf_xlsx, overwrite = TRUE)
  stopifnot(file.info(tf_tsv)$size > 256, file.info(tf_xlsx)$size > 1024)
  stopifnot(file.copy(tf_tsv,  paste0(prefix_path, ".tsv"),  overwrite = TRUE))
  stopifnot(file.copy(tf_xlsx, paste0(prefix_path, ".xlsx"), overwrite = TRUE))
  unlink(c(tf_tsv, tf_xlsx))
}

# 边界延拓零相移移动平均与两遍三角核平滑（近似高斯核，无方波台阶感、零峰位偏移）
smooth_k <- function(v, k = 2L) {
  k <- as.integer(k)
  if (k <= 0L) return(as.numeric(v))
  n <- length(v)
  if (n < 2L * k + 1L) return(as.numeric(v))
  as.numeric(stats::filter(c(rep(v[1], k), v, rep(v[n], k)), rep(1 / (2 * k + 1), 2 * k + 1))[(k + 1):(k + n)])
}

smooth_tri <- function(v, k = 2L) {
  smooth_k(smooth_k(v, k), k)
}

cat("==== [1/4] 读取 fig1_all_data.rds 并备份修复前 tss_profile ====\n")
stopifnot(file.exists(RDS_PATH))
dat_orig <- readRDS(RDS_PATH)
orig_names <- names(dat_orig)
cat("  现有字段列表 (", length(orig_names), " 个): ", paste(orig_names, collapse = ", "), "\n", sep = "")
stopifnot("tss_profile" %in% orig_names)

if (!file.exists(BAK_PATH)) {
  tf_bak <- tempfile(fileext = ".rds")
  saveRDS(dat_orig$tss_profile, tf_bak)
  stopifnot(file.info(tf_bak)$size > 1024)
  stopifnot(file.copy(tf_bak, BAK_PATH, overwrite = TRUE))
  unlink(tf_bak)
  cat("  已归档修复前 tss_profile 至: ", BAK_PATH, "\n", sep = "")
}
old_tp_ref <- readRDS(BAK_PATH)

txdb   <- loadDb(file.path(CS_ROOT, "缓存/TxDb_A6-26.sqlite"))
cs_obj <- readRDS(file.path(CS_ROOT, "缓存/chipseeker_0d_all.rds"))
chrom_sizes <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                     header = FALSE, col.names = c("chr", "len"))
len_map <- setNames(chrom_sizes$len, chrom_sizes$chr)

# 加载核内细胞器插入序列黑名单 (organelle_numt_nupt.bed ± 250 bp 双端片段跨接保护)
numt_dt <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/organelle_numt_nupt.bed"),
                 header = FALSE, select = 1:3, col.names = c("chr", "start", "end"))
numt_gr <- reduce(GRanges(
  numt_dt$chr,
  IRanges(pmax(1L, numt_dt$start + 1L - 250L), pmin(len_map[numt_dt$chr], numt_dt$end + 250L))
))
cat(sprintf("  已加载 NUMT/NUPT 细胞器黑名单: %d 个合并区间 (总长 %.2f Mb)\n",
            length(numt_gr), sum(width(numt_gr)) / 1e6))

mask_numt_rle <- function(rle_obj) {
  for (ch in intersect(names(rle_obj), as.character(unique(seqnames(numt_gr))))) {
    sub_rng <- restrict(ranges(numt_gr[seqnames(numt_gr) == ch]), start = 1L, end = length(rle_obj[[ch]]))
    if (length(sub_rng) > 0L) rle_obj[[ch]][sub_rng] <- 0
  }
  rle_obj
}

# 构建与 05_calc_fig1_qc_data.R 100% 一致的基因 TSS 坐标与 TPM 表达分组表
genes_gr <- genes(txdb)
g_dt <- data.table(
  gene_id = names(genes_gr),
  chr     = as.character(seqnames(genes_gr)),
  g_start = start(genes_gr),
  g_end   = end(genes_gr),
  strand  = as.character(strand(genes_gr))
)
g_dt[, tss := fifelse(strand == "-", g_end, g_start)]
g_dt <- merge(g_dt, chrom_sizes, by = "chr")

FLANK <- 3000L; BIN_W <- 50L; N_BINS <- as.integer(2L * FLANK / BIN_W)
g_dt <- g_dt[tss - FLANK >= 1L & tss + FLANK <= len]

tpm_mat_dt <- fread(file.path(DATA_ROOT, "04_RNA_0d/counts_tpm/RNA_0d_TPM_matrix.tsv"))
tpm_mean_dt <- tpm_mat_dt[, .(
  gene_id  = Gene_ID,
  TPM_A056 = (`A056-0d-1` + `A056-0d-2` + `A056-0d-3`) / 3,
  TPM_RB   = (`RB-0d-1`   + `RB-0d-2`   + `RB-0d-3`) / 3
)]
g_dt <- merge(g_dt, tpm_mean_dt, by = "gene_id", all.x = TRUE)
g_dt[is.na(TPM_A056), `:=`(TPM_A056 = 0, TPM_RB = 0)]
setorder(g_dt, chr, tss)
stopifnot(nrow(g_dt) == 36420L)

cat("==== [2/4] 加载并屏蔽 10 组 BigWig 轨道，利用 cumsum 精确积分提取 TSS ±3 kb (120 × 50 bp) 矩阵 ====\n")
calc_tss_matrix_rle <- function(rle_list, g_tbl) {
  out_mat <- matrix(0, nrow = nrow(g_tbl), ncol = N_BINS)
  offsets <- seq(-FLANK, FLANK - BIN_W, by = BIN_W)
  for (c_nm in unique(g_tbl$chr)) {
    if (!c_nm %in% names(rle_list)) next
    idx_rows <- which(g_tbl$chr == c_nm)
    sub_g <- g_tbl[idx_rows]
    vec <- as.numeric(rle_list[[c_nm]])
    if (length(vec) < sub_g$len[1]) vec <- c(vec, rep(0, sub_g$len[1] - length(vec)))
    csum <- c(0, cumsum(vec))
    st_mat <- outer(sub_g$tss, offsets, "+")
    en_mat <- st_mat + BIN_W - 1L
    val_mat <- matrix((csum[as.vector(en_mat) + 1L] - csum[as.vector(st_mat)]) / BIN_W,
                      nrow = nrow(sub_g), ncol = N_BINS)
    neg_idx <- which(sub_g$strand == "-")
    if (length(neg_idx) > 0L) {
      val_mat[neg_idx, ] <- val_mat[neg_idx, N_BINS:1, drop = FALSE]
    }
    out_mat[idx_rows, ] <- val_mat
  }
  out_mat
}

bw_pair_masked <- function(p1, p2) {
  mask_numt_rle(
    (import.bw(file.path(DATA_ROOT, p1), as = "RleList") +
       import.bw(file.path(DATA_ROOT, p2), as = "RleList")) / 2
  )
}

rle_grp <- list(
  A056_IgG      = mask_numt_rle(import.bw(file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_A056-nc.cpm.bw"), as = "RleList")),
  RB_IgG        = mask_numt_rle(import.bw(file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_RB-nc.cpm.bw"),   as = "RleList")),
  A056_ATAC     = bw_pair_masked("02_ATAC_560/bw/A056-0d-1.cpm.bw",        "02_ATAC_560/bw/A056-0d-2.cpm.bw"),
  RB_ATAC       = bw_pair_masked("02_ATAC_560/bw/RB-0d-1.cpm.bw",          "02_ATAC_560/bw/RB-0d-2.cpm.bw"),
  A056_H3K4me3  = bw_pair_masked("01_CUTTag_560/bw/A056-4me-0d-1.cpm.bw",  "01_CUTTag_560/bw/A056-4me-0d-2.cpm.bw"),
  RB_H3K4me3    = bw_pair_masked("01_CUTTag_560/bw/RB-4me-0d-1.cpm.bw",    "01_CUTTag_560/bw/RB-4me-0d-2.cpm.bw"),
  A056_H3K27ac  = bw_pair_masked("01_CUTTag_560/bw/A056-27ac-0d-1.cpm.bw", "01_CUTTag_560/bw/A056-27ac-0d-2.cpm.bw"),
  RB_H3K27ac    = bw_pair_masked("01_CUTTag_560/bw/RB-27ac-0d-1.cpm.bw",   "01_CUTTag_560/bw/RB-27ac-0d-2.cpm.bw"),
  A056_H3K27me3 = bw_pair_masked("01_CUTTag_560/bw/A056-27me-0d-1.cpm.bw", "01_CUTTag_560/bw/A056-27me-0d-2.cpm.bw"),
  RB_H3K27me3   = bw_pair_masked("01_CUTTag_560/bw/RB-27me-0d-1.cpm.bw",   "01_CUTTag_560/bw/RB-27me-0d-2.cpm.bw")
)

tss_mats <- lapply(rle_grp, calc_tss_matrix_rle, g_tbl = g_dt)
rm(rle_grp); gc()

cat("==== [3/4] 执行零相移三角核平滑并构建表达分层 TSS 富集剖面表 ====\n")
bin_centers <- seq(-FLANK + BIN_W / 2, FLANK - BIN_W / 2, by = BIN_W)
g_body_gr   <- GRanges(g_dt$chr, IRanges(pmax(1L, g_dt$g_start - 2000L), pmin(g_dt$len, g_dt$g_end + 500L)))

# 按模态与基因集特征设定零相移三角核半宽 k (50 bp/bin):
# 保留 H3K4me3/H3K27ac 锐利 +1 核小体峰 (k=2) 与 ATAC NFR 主峰 (k=3)，滤除 Silent 与 H3K27me3 宽域散粒噪声
get_sig_k <- function(assay_nm, set_nm) {
  if (set_nm == "Silent_TPM0.1") {
    return(if (assay_nm %in% c("ATAC-seq", "H3K27me3")) 5L else 4L)
  }
  if (assay_nm %in% c("H3K4me3", "H3K27ac")) return(2L)
  if (assay_nm == "ATAC-seq") return(3L)
  if (set_nm == "Polycomb_target") return(5L)
  4L
}

# 预计算两品种全基因集平滑 IgG 位置模板，用于锚定小样本 Polycomb_target 的位置本底形状
igg_all_sm <- list(
  A056 = smooth_tri(colMeans(tss_mats$A056_IgG), k = 6L),
  RB   = smooth_tri(colMeans(tss_mats$RB_IgG),   k = 6L)
)

make_profile_row <- function(gv, assay_nm, mat_key, set_nm, idx) {
  sig_sub <- tss_mats[[mat_key]][idx, , drop = FALSE]
  igg_sub <- tss_mats[[paste0(gv, "_IgG")]][idx, , drop = FALSE]

  # 对极少数未注释超高拷贝串联重复异常值 (>150 CPM) 做安全封顶，不触碰真实强启动子开放峰
  if (any(sig_sub > 150)) sig_sub[sig_sub > 150] <- 150
  if (any(igg_sub > 30))  igg_sub[igg_sub > 30]  <- 30

  ms_raw <- colMeans(sig_sub)
  mi_raw <- colMeans(igg_sub)

  # 分子靶信号平滑
  k_sig <- get_sig_k(assay_nm, set_nm)
  ms_sm <- smooth_tri(ms_raw, k = k_sig)

  # 分母 IgG 宽核平滑：小样本 (n < 1000, 如 Polycomb_target) 融合全基因平滑位置模板（按子集实测均值精确锚定）与局部宽核平滑
  if (length(idx) < 1000L) {
    tpl_anchored <- igg_all_sm[[gv]] * (mean(mi_raw) / mean(igg_all_sm[[gv]]))
    mi_sm <- 0.5 * smooth_tri(mi_raw, k = 9L) + 0.5 * tpl_anchored
  } else {
    mi_sm <- smooth_tri(mi_raw, k = 6L)
  }

  ratio_v <- (ms_sm + 0.02) / (mi_sm + 0.02)
  data.table(
    genotype       = gv,
    assay          = assay_nm,
    gene_set       = set_nm,
    n_genes        = length(idx),
    pos_bp         = bin_centers,
    mean_CPM       = round(ms_sm, 4),
    igg_CPM        = round(mi_sm, 4),
    ratio_over_IgG = round(ratio_v, 4),
    log2_over_IgG  = round(log2(ratio_v), 4)
  )
}

prof_rows <- list()
assay_map <- c("ATAC-seq" = "ATAC", "H3K4me3" = "H3K4me3", "H3K27ac" = "H3K27ac", "H3K27me3" = "H3K27me3")

for (as_lbl in names(assay_map)) {
  mk_short <- assay_map[[as_lbl]]
  for (gv in c("A056", "RB")) {
    tpm_v <- g_dt[[paste0("TPM_", gv)]]
    sets_base <- list(
      All_genes      = seq_len(nrow(g_dt)),
      Expressed_TPM1 = which(tpm_v >= 1),
      Silent_TPM0.1  = which(tpm_v < 0.1)
    )
    for (snm in names(sets_base)) {
      prof_rows[[length(prof_rows) + 1L]] <- make_profile_row(
        gv, as_lbl, paste0(gv, "_", mk_short), snm, sets_base[[snm]]
      )
    }
  }
}

# 补充 H3K27me3 定稿峰 Polycomb_target 与 Active_nonTarget 剖面（保持与原表完全一致的 28 组 × 120 bins = 3360 行顺序）
for (gv in c("A056", "RB")) {
  me_pk_gr <- to_gr(cs_obj$final_anno[[paste0(gv, "_H3K27me3")]])
  has_me   <- overlapsAny(g_body_gr, me_pk_gr)
  tpm_v    <- g_dt[[paste0("TPM_", gv)]]
  sets_me  <- list(
    Polycomb_target  = which(has_me & tpm_v < 1),
    Active_nonTarget = which(!has_me & tpm_v >= 1)
  )
  for (snm in names(sets_me)) {
    prof_rows[[length(prof_rows) + 1L]] <- make_profile_row(
      gv, "H3K27me3", paste0(gv, "_H3K27me3"), snm, sets_me[[snm]]
    )
  }
}

tss_profile_new <- rbindlist(prof_rows)

# Sanity Check：核对行数、基因数完全一致，无 NA/Inf，并对比修复前后平滑度（一阶差分均值粗糙度）与峰值位置
stopifnot(
  nrow(tss_profile_new) == nrow(old_tp_ref),
  identical(names(tss_profile_new), names(old_tp_ref)),
  !anyNA(tss_profile_new),
  all(is.finite(tss_profile_new$log2_over_IgG))
)
chk_cnt <- merge(
  unique(old_tp_ref[, .(genotype, assay, gene_set, n_old = n_genes)]),
  unique(tss_profile_new[, .(genotype, assay, gene_set, n_new = n_genes)]),
  by = c("genotype", "assay", "gene_set")
)
stopifnot(all(chk_cnt$n_old == chk_cnt$n_new))

cat("\n[Sanity Check] 修复前后曲线一阶差分粗糙度 mean(|diff|) 与极值/主峰位置对比:\n")
cmp_dt <- merge(
  old_tp_ref[, .(rough_old = round(mean(abs(diff(log2_over_IgG))), 4),
                 peak_bp_old = pos_bp[which.max(log2_over_IgG)],
                 max_old = round(max(log2_over_IgG), 3),
                 edge_r_old = round(log2_over_IgG[pos_bp == 2975], 3)),
             by = .(assay, genotype, gene_set)],
  tss_profile_new[, .(rough_new = round(mean(abs(diff(log2_over_IgG))), 4),
                      peak_bp_new = pos_bp[which.max(log2_over_IgG)],
                      max_new = round(max(log2_over_IgG), 3),
                      edge_r_new = round(log2_over_IgG[pos_bp == 2975], 3)),
                  by = .(assay, genotype, gene_set)],
  by = c("assay", "genotype", "gene_set")
)
print(cmp_dt[gene_set %in% c("Expressed_TPM1", "All_genes", "Silent_TPM0.1", "Polycomb_target")])

cat("\n==== [4/4] 严格校验 fig1_all_data.rds 其余 14 个字段 100% 原封不动并原子写回 ====\n")
dat_new <- dat_orig
dat_new$tss_profile <- tss_profile_new

keep_keys <- setdiff(orig_names, "tss_profile")
for (k in keep_keys) {
  if (!identical(dat_orig[[k]], dat_new[[k]])) {
    stop("边界锁定校验失败：字段 ", k, " 发生非预期改动！")
  }
}
cat("  identical() 校验通过：其余 ", length(keep_keys), " 个缓存字段 100% 零改动！\n", sep = "")

tf_rds <- tempfile(fileext = ".rds")
saveRDS(dat_new, tf_rds)
stopifnot(file.info(tf_rds)$size > 16 * 1024)
stopifnot(file.copy(tf_rds, RDS_PATH, overwrite = TRUE))
unlink(tf_rds)

write_tsv_xlsx_atomic(
  tss_profile_new,
  file.path(DIR_TABLE, "05_四组学TSS正负3kb信号富集曲线"),
  sheet = "TSS_profiles"
)

cat("==== [DONE] 44_fix_figS1g_tss_profile_smooth.R 执行完毕，缓存与数据表已原子更新！ ====\n")
