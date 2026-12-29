#!/usr/bin/env Rscript
# ==============================================================================
# 03_calc_binwise_IgG_genebody_metagene.R — 核内细胞器插入序列屏蔽与全基因体 110 分箱逐位置配对 IgG(bin) 背景校准计算
# 用途：增量修复全基因体 (-3 kb -> TSS -> Scaled Gene Body [50 bins] -> TES -> +3 kb)
#       四组学富集曲线与热图矩阵的逐位置分箱 IgG(bin) 本底校准
# 根因与修复原理：
#   - 原 11_calc_fig4_transcriptome_integration.R 第 215 行采用单基因全窗口标量均值
#     rowMeans(calc_metagene(IgG)) 作分母，未能抵消兔源成对 IgG 自身从上游启动子
#     (~0.10 CPM) 到基因体 3' 端 (~0.20 CPM) 约 2 倍的可比对性/核小体密度斜坡，
#     导致 Fig. 1j / Fig. 4e / Fig. S4d 中 ATAC-seq、H3K27ac 与 H3K27me3 在基因体 3' 端
#     （TES 前侧）出现虚高翘尾；
#   - 本脚本严格对齐 07_calc_fig2_chromatin_states.R (Fig. 2b) 口径：在相同 g_sub 基因集
#     上先求平滑位置本底向量 ig_vec = smooth_k(colMeans(ig_mat), k = 4L)，再按列逐分箱
#     计算真实 Signal(bin) / IgG(bin) = (raw_mat + 0.02) / (ig_vec + 0.02)（不除 scale_b，
#     保持与 Fig. 2b 双品种真实基线完全一致，同时 Fig. 4e 顶部重编程曲线由下游绘图脚本
#     显式减去 Stable 基线 sm_delta = sm_raw - st_val）。
# 边界锁定：
#   - 严禁重跑 11_calc_fig4_transcriptome_integration.R；
#   - 仅增量更新 fig4_all_data.rds 中的 c4_curves 与 c4_hm 两个字段，其余全部 17 个字段
#     （含 M4/M6/M9 审计字段）逐一经 identical() 严格校验 100% 原封不动；
#   - 同步刷新 03_上调下调稳定基因全基因体四组学曲线表.{tsv,xlsx}。
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)
  library(openxlsx)
})

DATA_ROOT <- POTATO_DATA
OUT_ROOT  <- file.path(POTATO_RES, "04_Fig4_染色质与转录差异整合")
DIR_CACHE <- file.path(OUT_ROOT, "缓存")
DIR_TABLE <- file.path(OUT_ROOT, "数据")
RDS_PATH  <- file.path(DIR_CACHE, "fig4_all_data.rds")
BAK_PATH  <- file.path(DIR_CACHE, "_backup_c4_metagene_pre_binwise_igg.rds")

# 原子写出 TSV 与 XLSX 工具函数（先写临时文件再覆盖目标路径）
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

cat("==== [1/4] 读取现有 fig4_all_data.rds 并备份修复前 c4_curves / c4_hm ====\n")
stopifnot(file.exists(RDS_PATH))
dat_orig <- readRDS(RDS_PATH)
orig_names <- names(dat_orig)
cat("  现有字段列表 (", length(orig_names), " 个): ", paste(orig_names, collapse = ", "), "\n", sep = "")
stopifnot(all(c("deg_dt", "c4_curves", "c4_hm") %in% orig_names))

# 首次运行时归档修复前的 c4_curves 与 c4_hm，便于审计溯源
if (!file.exists(BAK_PATH)) {
  tf_bak <- tempfile(fileext = ".rds")
  saveRDS(list(c4_curves = dat_orig$c4_curves, c4_hm = dat_orig$c4_hm), tf_bak)
  stopifnot(file.info(tf_bak)$size > 1024)
  stopifnot(file.copy(tf_bak, BAK_PATH, overwrite = TRUE))
  unlink(tf_bak)
  cat("  已归档修复前 c4_curves / c4_hm 至: ", BAK_PATH, "\n", sep = "")
}
old_hm_ref <- readRDS(BAK_PATH)$c4_hm

# 读取染色体长度与项目标准核内细胞器插入序列黑名单 (organelle_numt_nupt.bed，与 03_chipseeker 及手稿 Methods 完全一致)
chrom_sizes <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                     header = FALSE, col.names = c("chr", "len"))
len_map <- setNames(chrom_sizes$len, chrom_sizes$chr)

numt_dt <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/organelle_numt_nupt.bed"),
                 header = FALSE, select = 1:3, col.names = c("chr", "start", "end"))
# 左右扩展 250 bp 以覆盖双端测序片段在 NUMT/NUPT 边界的跨接堆积伪影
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

# 在独立副本上按 (chr, start) 排序，确保不触碰 dat_orig$deg_dt 原表行序或任何属性
deg_sorted <- copy(dat_orig$deg_dt)
setorder(deg_sorted, chr, start)
g_sub <- deg_sorted[
  deg_class %in% c("RB-up", "Stable", "RB-down") &
    width >= 500L &
    start > 3500L &
    end < len_map[chr] - 3500L
]

cat(sprintf("  g_sub 基因数核对: RB-up = %d | Stable = %d | RB-down = %d | 总计 = %d\n",
            sum(g_sub$deg_class == "RB-up"),
            sum(g_sub$deg_class == "Stable"),
            sum(g_sub$deg_class == "RB-down"),
            nrow(g_sub)))
stopifnot(
  sum(g_sub$deg_class == "RB-up")   == 3052L,
  sum(g_sub$deg_class == "Stable")  == 6783L,
  sum(g_sub$deg_class == "RB-down") == 2869L
)

cat("==== [2/4] 加载 10 个组平均与成对兔源 IgG BigWig 轨道并计算 110-bin 原始矩阵 ====\n")
bw_pair <- function(p1, p2) {
  mask_numt_rle(
    (import.bw(file.path(DATA_ROOT, p1), as = "RleList") +
       import.bw(file.path(DATA_ROOT, p2), as = "RleList")) / 2
  )
}

rle_m <- list(
  A056_ATAC     = bw_pair("02_ATAC_560/bw/A056-0d-1.cpm.bw",        "02_ATAC_560/bw/A056-0d-2.cpm.bw"),
  RB_ATAC       = bw_pair("02_ATAC_560/bw/RB-0d-1.cpm.bw",          "02_ATAC_560/bw/RB-0d-2.cpm.bw"),
  A056_H3K4me3  = bw_pair("01_CUTTag_560/bw/A056-4me-0d-1.cpm.bw",  "01_CUTTag_560/bw/A056-4me-0d-2.cpm.bw"),
  RB_H3K4me3    = bw_pair("01_CUTTag_560/bw/RB-4me-0d-1.cpm.bw",    "01_CUTTag_560/bw/RB-4me-0d-2.cpm.bw"),
  A056_H3K27ac  = bw_pair("01_CUTTag_560/bw/A056-27ac-0d-1.cpm.bw", "01_CUTTag_560/bw/A056-27ac-0d-2.cpm.bw"),
  RB_H3K27ac    = bw_pair("01_CUTTag_560/bw/RB-27ac-0d-1.cpm.bw",   "01_CUTTag_560/bw/RB-27ac-0d-2.cpm.bw"),
  A056_H3K27me3 = bw_pair("01_CUTTag_560/bw/A056-27me-0d-1.cpm.bw", "01_CUTTag_560/bw/A056-27me-0d-2.cpm.bw"),
  RB_H3K27me3   = bw_pair("01_CUTTag_560/bw/RB-27me-0d-1.cpm.bw",   "01_CUTTag_560/bw/RB-27me-0d-2.cpm.bw"),
  A056_IgG      = mask_numt_rle(import.bw(file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_A056-nc.cpm.bw"), as = "RleList")),
  RB_IgG        = mask_numt_rle(import.bw(file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_RB-nc.cpm.bw"),   as = "RleList"))
)

# 110 分箱定义：1..30 上游 3 kb (100 bp/bin)，31..80 基因体 50 等比例分箱，81..110 下游 3 kb (100 bp/bin)
N_UP <- 30L; N_BODY <- 50L; N_DN <- 30L; N_TOT <- 110L
calc_metagene <- function(rle_obj, tbl) {
  out_m <- matrix(0, nrow = nrow(tbl), ncol = N_TOT)
  up_off <- seq(-3000L, -100L, by = 100L)
  dn_off <- seq(1L, 2901L, by = 100L)
  for (c_nm in unique(tbl$chr)) {
    idx <- which(tbl$chr == c_nm)
    sg  <- tbl[idx]
    clen <- len_map[[c_nm]]
    vec <- as.numeric(rle_obj[[c_nm]])
    if (length(vec) < clen) vec <- c(vec, rep(0, clen - length(vec)))
    csum <- c(0, cumsum(vec))

    # 基因组左翼 30 × 100 bp
    l_st <- outer(sg$start, up_off, "+")
    l_en <- l_st + 99L
    m_l  <- matrix((csum[as.vector(l_en) + 1L] - csum[as.vector(l_st)]) / 100, nrow(sg), N_UP)

    # 基因体 50 等比例缩放分箱
    fracs <- seq(0, 1, length.out = N_BODY + 1L)
    b_ed  <- round(outer(rep(1, nrow(sg)), fracs) * sg$width)
    b_st  <- sg$start + b_ed[, 1:N_BODY, drop = FALSE]
    b_en  <- pmax(b_st, sg$start + b_ed[, 2:(N_BODY + 1L), drop = FALSE] - 1L)
    m_b   <- matrix((csum[as.vector(b_en) + 1L] - csum[as.vector(b_st)]) / as.vector(b_en - b_st + 1L), nrow(sg), N_BODY)

    # 基因组右翼 30 × 100 bp
    r_st <- outer(sg$end, dn_off, "+")
    r_en <- r_st + 99L
    m_r  <- matrix((csum[as.vector(r_en) + 1L] - csum[as.vector(r_st)]) / 100, nrow(sg), N_DN)

    comb <- cbind(m_l, m_b, m_r)
    # 负链基因按 110:1 翻转使 TSS 统一对齐第 30/31 分箱边界、TES 对齐第 80/81 分箱边界
    neg_i <- which(sg$strand == "-")
    if (length(neg_i) > 0L) comb[neg_i, ] <- comb[neg_i, N_TOT:1, drop = FALSE]
    out_m[idx, ] <- comb
  }
  out_m
}

# 与 07_calc_fig2_chromatin_states.R 完全一致的边界延拓移动平均平滑函数
smooth_k <- function(v, k = 4L) {
  n <- length(v)
  if (n < 2L * k + 1L) return(v)
  as.numeric(stats::filter(c(rep(v[1], k), v, rep(v[n], k)), rep(1 / (2 * k + 1), 2 * k + 1))[(k + 1):(k + n)])
}

cat("==== [3/4] 执行逐位置分箱 IgG(bin) 校准并打印 Sanity Check 核验表 ====\n")
ig_matA <- calc_metagene(rle_m$A056_IgG, g_sub)
ig_matB <- calc_metagene(rle_m$RB_IgG,   g_sub)
ig_vecA <- smooth_k(colMeans(ig_matA), k = 4L)
ig_vecB <- smooth_k(colMeans(ig_matB), k = 4L)

chk_bins <- c(15L, 30L, 31L, 33L, 55L, 77L, 80L, 82L)
cat("\n[Sanity Check 1] 成对兔源 IgG 逐位置平滑本底向量 (k = 4, CPM):\n")
cat("  A056 IgG(bin):", paste(sprintf("b%02d=%.4f", chk_bins, ig_vecA[chk_bins]), collapse = " "), "\n")
cat("  RB   IgG(bin):", paste(sprintf("b%02d=%.4f", chk_bins, ig_vecB[chk_bins]), collapse = " "), "\n")

c4_curve_rows <- list()
c4_hm_list    <- list()

for (mk in c("ATAC", "H3K4me3", "H3K27ac", "H3K27me3")) {
  as_lbl <- ifelse(mk == "ATAC", "ATAC-seq", mk)
  raw_mA <- calc_metagene(rle_m[[paste0("A056_", mk)]], g_sub)
  raw_mB <- calc_metagene(rle_m[[paste0("RB_",   mk)]], g_sub)

  # 按列逐分箱校准：单拷贝常规区 (>99.8%) 严格使用平滑位置本底向量 ig_vec(bin)，
  # 对极少数未注释高拷贝串联重复位点 (局部 IgG > 1.0 CPM，即 >6 倍全基因组背景) 使用局部实测多拷贝 IgG 防溢出；
  # 不除 scale_b，与 Fig. 2b 真实 Signal(bin)/IgG(bin) 口径完全统一
  denom_A <- matrix(rep(ig_vecA, each = nrow(raw_mA)), nrow = nrow(raw_mA), ncol = N_TOT)
  denom_B <- matrix(rep(ig_vecB, each = nrow(raw_mB)), nrow = nrow(raw_mB), ncol = N_TOT)
  hi_igA  <- ig_matA > 1.0
  hi_igB  <- ig_matB > 1.0
  if (any(hi_igA)) denom_A[hi_igA] <- ig_matA[hi_igA]
  if (any(hi_igB)) denom_B[hi_igB] <- ig_matB[hi_igB]

  mA <- (raw_mA + 0.02) / (denom_A + 0.02)
  mB <- (raw_mB + 0.02) / (denom_B + 0.02)

  for (cls in c("RB-up", "Stable", "RB-down")) {
    ii   <- which(g_sub$deg_class == cls)
    mu_A <- colMeans(mA[ii, , drop = FALSE])
    mu_B <- colMeans(mB[ii, , drop = FALSE])
    # 基于类别集平均富集曲线计算逐分箱 log2(4x/2x)，消除单基因 100-bp 零读段稀疏性导致的 Jensen 不等式偏移，并与表格列代数一致
    d_lfc <- log2((mu_B + 0.05) / (mu_A + 0.05))
    c4_curve_rows[[length(c4_curve_rows) + 1L]] <- data.table(
      assay       = as_lbl,
      deg_class   = cls,
      n_genes     = length(ii),
      bin_idx     = seq_len(N_TOT),
      A056_enrich = round(mu_A,  4),
      RB_enrich   = round(mu_B,  4),
      delta_log2  = round(d_lfc, 4)
    )
  }

  # 按原结构与排序窗口 25:45 保存三类基因热图矩阵（完全兼容下游 37 与 40 脚本）
  i_up <- which(g_sub$deg_class == "RB-up")
  i_st <- head(which(g_sub$deg_class == "Stable"), 1000L)
  i_dn <- which(g_sub$deg_class == "RB-down")
  i_up <- i_up[order(rowMeans(mB[i_up, 25:45, drop = FALSE]), decreasing = TRUE)]
  i_st <- i_st[order(rowMeans(mA[i_st, 25:45, drop = FALSE]), decreasing = TRUE)]
  i_dn <- i_dn[order(rowMeans(mA[i_dn, 25:45, drop = FALSE]), decreasing = TRUE)]

  c4_hm_list[[as_lbl]] <- list(
    up_A = mA[i_up, ], up_B = mB[i_up, ],
    st_A = mA[i_st, ], st_B = mB[i_st, ],
    dn_A = mA[i_dn, ], dn_B = mB[i_dn, ]
  )
}

c4_curves_dt <- rbindlist(c4_curve_rows)
stopifnot(!anyNA(c4_curves_dt), all(is.finite(c4_curves_dt$A056_enrich)),
          all(is.finite(c4_curves_dt$RB_enrich)), all(is.finite(c4_curves_dt$delta_log2)))

cat("\n[Sanity Check 2] Fig. 1j 全集均值曲线修复前 (Scalar IgG) vs 修复后 (Bin-wise IgG) 对比:\n")
for (as_lbl in names(c4_hm_list)) {
  old_A <- colMeans(rbind(old_hm_ref[[as_lbl]]$up_A, old_hm_ref[[as_lbl]]$st_A, old_hm_ref[[as_lbl]]$dn_A))
  old_B <- colMeans(rbind(old_hm_ref[[as_lbl]]$up_B, old_hm_ref[[as_lbl]]$st_B, old_hm_ref[[as_lbl]]$dn_B))
  new_A <- colMeans(rbind(c4_hm_list[[as_lbl]]$up_A, c4_hm_list[[as_lbl]]$st_A, c4_hm_list[[as_lbl]]$dn_A))
  new_B <- colMeans(rbind(c4_hm_list[[as_lbl]]$up_B, c4_hm_list[[as_lbl]]$st_B, c4_hm_list[[as_lbl]]$dn_B))
  cat(sprintf("  === %s ===\n", as_lbl))
  cat(sprintf("    A056 BEFORE: %s | TSS(b31)=%.3f vs 3'(b77)=%.3f, TES(b80)=%.3f\n",
              paste(sprintf("b%02d=%.3f", chk_bins, old_A[chk_bins]), collapse = " "), old_A[31], old_A[77], old_A[80]))
  cat(sprintf("    A056 AFTER : %s | TSS(b31)=%.3f vs 3'(b77)=%.3f, TES(b80)=%.3f\n",
              paste(sprintf("b%02d=%.3f", chk_bins, new_A[chk_bins]), collapse = " "), new_A[31], new_A[77], new_A[80]))
  cat(sprintf("    RB   BEFORE: %s | TSS(b31)=%.3f vs 3'(b77)=%.3f, TES(b80)=%.3f\n",
              paste(sprintf("b%02d=%.3f", chk_bins, old_B[chk_bins]), collapse = " "), old_B[31], old_B[77], old_B[80]))
  cat(sprintf("    RB   AFTER : %s | TSS(b31)=%.3f vs 3'(b77)=%.3f, TES(b80)=%.3f\n",
              paste(sprintf("b%02d=%.3f", chk_bins, new_B[chk_bins]), collapse = " "), new_B[31], new_B[77], new_B[80]))

  # 强制断言：活性开放染色质与组蛋白修饰 (ATAC-seq, H3K4me3, H3K27ac) 在两品种中均为显著 TSS > TES 且 TSS > b77
  if (as_lbl %in% c("ATAC-seq", "H3K4me3", "H3K27ac")) {
    stopifnot(max(new_A[30:32]) > new_A[77], max(new_A[30:32]) > new_A[80])
    stopifnot(max(new_B[30:32]) > new_B[77], max(new_B[30:32]) > new_B[80])
  }
}

cat("\n[Sanity Check 3] Fig. S4d 三类表达基因 (RB-up / Stable / RB-down) Signal/IgG 曲线核验:\n")
for (as_lbl in unique(c4_curves_dt$assay)) {
  cat(sprintf("  === %s ===\n", as_lbl))
  for (cls in c("RB-up", "Stable", "RB-down")) {
    sub_d <- c4_curves_dt[assay == as_lbl & deg_class == cls]
    cat(sprintf("    %-7s 2x(A056): %s\n", cls, paste(sprintf("b%02d=%.3f", chk_bins, sub_d$A056_enrich[chk_bins]), collapse = " ")))
    cat(sprintf("    %-7s 4x(RB)  : %s\n", cls, paste(sprintf("b%02d=%.3f", chk_bins, sub_d$RB_enrich[chk_bins]),   collapse = " ")))
  }
}
# 断言三大活性模态 (ATAC-seq, H3K4me3, H3K27ac) 在 4x 实线中 TSS 均显著满足 4x-up > 2x-up，且在 4x-up 基因上 4x >> 2x
for (act_m in c("ATAC-seq", "H3K4me3", "H3K27ac")) {
  stopifnot(
    c4_curves_dt[assay == act_m & deg_class == "RB-up"   & bin_idx == 31L, RB_enrich] >
      c4_curves_dt[assay == act_m & deg_class == "RB-down" & bin_idx == 31L, RB_enrich],
    c4_curves_dt[assay == act_m & deg_class == "RB-up"   & bin_idx == 31L, RB_enrich] >
      c4_curves_dt[assay == act_m & deg_class == "RB-up"   & bin_idx == 31L, A056_enrich]
  )
}

cat("\n[Sanity Check 4] Fig. 4e 顶部减 Stable 重编程曲线 (sm_delta = sm_raw - st_val) 核验:\n")
for (as_lbl in unique(c4_curves_dt$assay)) {
  cv <- copy(c4_curves_dt[assay == as_lbl])
  setorder(cv, deg_class, bin_idx)
  cv[, sm_raw := smooth_k(delta_log2, 2L), by = deg_class]
  st_ref <- cv[deg_class == "Stable", .(bin_idx, st_val = sm_raw)]
  cv <- merge(cv, st_ref, by = "bin_idx", sort = FALSE)
  setorder(cv, deg_class, bin_idx)
  cv[, sm_delta := sm_raw - st_val]
  cat(sprintf("  === %s ===\n", as_lbl))
  for (cls in c("RB-up", "Stable", "RB-down")) {
    sd_v <- cv[deg_class == cls, sm_delta]
    cat(sprintf("    %-7s sm_delta: %s\n", cls, paste(sprintf("b%02d=%+.3f", chk_bins, sd_v[chk_bins]), collapse = " ")))
  }
}

cat("\n==== [4/4] 严格校验其余 17 个缓存字段 100% 原封不动并原子写回磁盘 ====\n")
dat_new <- dat_orig
dat_new$c4_curves <- c4_curves_dt
dat_new$c4_hm     <- c4_hm_list

keep_keys <- setdiff(orig_names, c("c4_curves", "c4_hm"))
for (k in keep_keys) {
  if (!identical(dat_orig[[k]], dat_new[[k]])) {
    stop("边界锁定校验失败：字段 ", k, " 发生非预期变动！")
  }
}
cat("  identical() 校验通过：其余 ", length(keep_keys), " 个缓存字段 100% 零改动！\n", sep = "")

tf_rds <- tempfile(fileext = ".rds")
saveRDS(dat_new, tf_rds)
stopifnot(file.info(tf_rds)$size > 1024 * 1024)
stopifnot(file.copy(tf_rds, RDS_PATH, overwrite = TRUE))
unlink(tf_rds)

write_tsv_xlsx_atomic(
  c4_curves_dt,
  file.path(DIR_TABLE, "03_上调下调稳定基因全基因体四组学曲线表"),
  sheet = "DEG_class_metagene"
)

cat("==== [DONE] 43_fix_metagene_binwise_igg.R 执行完毕，缓存与数据表已原子更新！ ====\n")
