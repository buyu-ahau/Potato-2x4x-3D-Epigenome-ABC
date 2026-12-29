#!/usr/bin/env Rscript
# ==============================================================================
# 03_calc_unique_enhancer_conservation_and_M0_M4_sensitivity.R — 去伪重复唯一增强子水平保守性距离偏相关与 5 套 Hi-C 接触模型（M0-M4）敏感性基准
# 多组学定量校准模块 M8：消除跨种质增强子活性 E-P 展开伪重复 + 10-kb Hi-C 接触项透明化拆分与敏感性验证
#
# 核心修正与审稿闭环设计:
#   1. [彻底消除 E-P 边展开伪重复]:
#      - 增强子活性 Ae = sqrt(ATAC * H3K27ac) 属于元件固有属性。所有 Activity 跨种质相关性
#        严格在唯一增强子水平 (analysis_unit = "Unique_Enhancer") 计算，杜绝按多靶基因重复展开：
#        * SharedActive (n = 158, 构成 381 对共享 E-P 连接的唯一增强子)
#        * SharedEnh_AllActive (n = 161, 双品种均达 ABC >= 0.020 的全部增强子，含 3 个换靶增强子)
#        * Stable (n = 125, 构成 281 对定量稳态 E-P 连接的唯一增强子)
#        * Union (n = 202, 双品种 ABC > 0 且至少一侧 >= 0.020 的唯一增强子)
#        * DualValid_All (n = 526, 无任何 ABC 阈值预筛的双品种共同准入纯净非编码远端元件)
#   2. [修正 10-kb Hi-C O/E 染色体边界期望分母 & 拆分同箱/跨箱来源]:
#      - 修正旧脚本 23_fix_major5_data.R 第 106 行误用全基因组总 bin 数减 d 的跨染色体边界误差，
#        严格按各染色体内部有效 bin 对数 sum(pmax(0, bins_per_chr - d)) 计算距离期望接触；
#      - 显式区分同 10-kb bin (d_bin == 0, 纯幂律插补, O/E 记为 NA 而非 0) 与跨 bin (d_bin >= 1,
#        实测 Hi-C 耦合)，并统计跨 bin 连接中实测 Hi-C > 0 与 == 0 的真实比例。
#   3. [距离残差偏相关防下溢 & 距离分层去重]:
#      - 同时提供三次多项式 log10(distance) 残差偏相关 (partial_r / partial_rho) 与解析对数 P 值
#        (log10_raw_P / log10_partial_P)，彻底消除双精度下溢为 0 的问题；
#      - 距离分层主表合并稀疏尾档为 3 档 (1.5-10, 10-25, 25-200 kb, 每档 >= 65 对)，附表保留原始
#        4 档 (标注 50-200 kb 仅 7 对 / 4 唯一增强子)，且每档内 r_Activity 均按 enh_id 严格去重。
#   4. [全分母接触项公式敏感性交叉验证]:
#      - 先以硬断言校验对 M1 v2 基线 ABC 分数的 0 误差复现；
#      - 在同一完整分母体系下对比：(M0) M1 v2 收缩幂律公式、(M1) Fulco/EngreitzLab 加法距离伪计数
#        (d_pseudo = 100 kb)、(M2) 加法距离伪计数 (d_pseudo = 200 kb)、(M3) 纯距离幂律 PL(d)、
#        (M4) 跨 bin 无收缩实测 Hi-C 缩放公式，量化阳性增强子/E-P 重合率与相关性稳健度。
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(rtracklayer)
  library(rhdf5)
  library(openxlsx)
})

set.seed(20261211)

DATA_ROOT <- POTATO_DATA
RES_ROOT  <- POTATO_RES
CS_ROOT   <- file.path(RES_ROOT, "00_ChIPseeker_注释")
F4_ROOT   <- file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合")
OUT_ROOT  <- file.path(RES_ROOT, "05_Fig5_保守增强子ABC预测与筛选")
DIR_CACHE <- file.path(OUT_ROOT, "缓存")
DIR_TABLE <- file.path(OUT_ROOT, "数据")
DIR_BAK   <- file.path(OUT_ROOT, "_archive_pre_M1_audit")

# 原子写出 TSV 与多工作表 XLSX（先写临时文件再覆盖，防云盘/并发半写文件）
write_tsv_xlsx <- function(dt, prefix_path, sheet = "data", extra_sheets = NULL) {
  dir.create(dirname(prefix_path), recursive = TRUE, showWarnings = FALSE)
  tmp_tsv  <- tempfile(pattern = "m8_tsv_",  fileext = ".tsv")
  tmp_xlsx <- tempfile(pattern = "m8_xlsx_", fileext = ".xlsx")
  fwrite(dt, tmp_tsv, sep = "\t", quote = FALSE, na = "NA")

  wb <- createWorkbook()
  addWorksheet(wb, sheet)
  writeData(wb, sheet, dt, withFilter = TRUE)
  freezePane(wb, sheet, firstRow = TRUE)
  setColWidths(wb, sheet, cols = seq_len(ncol(dt)), widths = "auto")

  if (!is.null(extra_sheets)) {
    for (sh_nm in names(extra_sheets)) {
      addWorksheet(wb, sh_nm)
      writeData(wb, sh_nm, extra_sheets[[sh_nm]], withFilter = TRUE)
      freezePane(wb, sh_nm, firstRow = TRUE)
      setColWidths(wb, sh_nm, cols = seq_len(ncol(extra_sheets[[sh_nm]])), widths = "auto")
    }
  }

  saveWorkbook(wb, tmp_xlsx, overwrite = TRUE)
  ok1 <- file.copy(tmp_tsv,  paste0(prefix_path, ".tsv"),  overwrite = TRUE)
  ok2 <- file.copy(tmp_xlsx, paste0(prefix_path, ".xlsx"), overwrite = TRUE)
  unlink(c(tmp_tsv, tmp_xlsx))
  if (!ok1 || !ok2) stop("写出表格失败: ", prefix_path)
}

save_rds_atomic <- function(obj, target_path) {
  dir.create(dirname(target_path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = "rds_m8_", fileext = ".rds")
  saveRDS(obj, tmp)
  ok <- file.copy(tmp, target_path, overwrite = TRUE)
  unlink(tmp)
  if (!ok) stop("写出 RDS 失败: ", target_path)
}

# 解析计算双侧皮尔逊相关 P 值与 log10(P)，彻底避免极显著时下溢为 0
cor_with_exact_p <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  n <- length(x)
  if (n < 4L) {
    return(list(n = n, r = NA_real_, rho = NA_real_, p = NA_real_, log10_p = NA_real_))
  }
  r_val   <- unname(cor(x, y, method = "pearson"))
  rho_val <- unname(cor(x, y, method = "spearman"))
  r_clip  <- pmin(pmax(r_val, -1 + 1e-15), 1 - 1e-15)
  t_stat  <- r_clip * sqrt((n - 2) / (1 - r_clip^2))
  ln_p    <- pt(-abs(t_stat), df = n - 2, log.p = TRUE) + log(2)
  log10_p <- ln_p / log(10)
  p_num   <- if (log10_p < -300) 1e-300 else exp(ln_p)
  list(n = n, r = r_val, rho = rho_val, p = p_num, log10_p = log10_p)
}

calc_cor_row <- function(set_code, set_lbl, unit_lbl, metric_code, metric_lbl, x, y, dist_bp) {
  ok <- is.finite(x) & is.finite(y) & is.finite(dist_bp)
  x <- x[ok]; y <- y[ok]; dist_bp <- dist_bp[ok]
  n <- length(x)
  raw_res <- cor_with_exact_p(x, y)

  ld <- log10(pmax(500, as.numeric(dist_bp)))
  # 样本量充足且距离存在变异时采用三次正交多项式残差；否则自适应降阶
  n_uniq_d <- uniqueN(round(ld, 6))
  deg_poly <- min(3L, max(1L, n_uniq_d - 2L), max(1L, n %/% 6L))
  if (n >= 8L && n_uniq_d >= 3L) {
    rx <- resid(lm(x ~ poly(ld, deg_poly)))
    ry <- resid(lm(y ~ poly(ld, deg_poly)))
    part_res <- cor_with_exact_p(rx, ry)
  } else {
    part_res <- list(r = NA_real_, rho = NA_real_, p = NA_real_, log10_p = NA_real_)
  }

  data.table(
    set_code        = set_code,
    pair_set        = set_lbl,
    analysis_unit   = unit_lbl,
    metric_code     = metric_code,
    metric          = metric_lbl,
    n_pairs         = n,
    raw_r           = round(raw_res$r, 4),
    raw_rho         = round(raw_res$rho, 4),
    raw_P           = signif(raw_res$p, 4),
    log10_raw_P     = round(raw_res$log10_p, 2),
    partial_r       = round(part_res$r, 4),
    partial_rho     = round(part_res$rho, 4),
    partial_P       = signif(part_res$p, 4),
    log10_partial_P = round(part_res$log10_p, 2)
  )
}

cat("==== [0/5] 校验备份与读取 M1 v2 基准缓存 ====\n")
dir.create(file.path(DIR_BAK, "数据"), recursive = TRUE, showWarnings = FALSE)
for (ext in c(".tsv", ".xlsx")) {
  f_old08 <- file.path(DIR_TABLE, paste0("08_ABC跨种质相关性距离偏相关与分层验证表", ext))
  f_bak08 <- file.path(DIR_BAK, "数据", paste0("08_ABC跨种质相关性距离偏相关与分层验证表", ext))
  if (file.exists(f_old08) && !file.exists(f_bak08)) {
    file.copy(f_old08, f_bak08, overwrite = FALSE)
  }
}

f5_obj <- readRDS(file.path(DIR_CACHE, "fig5_all_data.rds"))
f4_obj <- readRDS(file.path(F4_ROOT, "缓存/fig4_all_data.rds"))
epA    <- fread(file.path(DIR_TABLE, "03_A056_ABC预测增强子靶基因全表.tsv"))
epB    <- fread(file.path(DIR_TABLE, "04_RB_ABC预测增强子靶基因全表.tsv"))

chrom_sizes <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                     header = FALSE, col.names = c("chr", "len"))
len_map <- setNames(chrom_sizes$len, chrom_sizes$chr)
si_ref  <- Seqinfo(seqnames = chrom_sizes$chr, seqlengths = chrom_sizes$len)

distal_dt   <- copy(as.data.table(f5_obj$distal_catalog))
elem_all_dt <- copy(as.data.table(f5_obj$elem_catalog))
deg_dt      <- copy(as.data.table(f4_obj$deg_dt))
deg_dt[, tss := ifelse(strand == "+", start, end)]

cat("\n==== [1/5] 加载纠错 10-kb Hi-C 矩阵并修正染色体内部距离期望分母 ====\n")
manifest <- fread(file.path(DATA_ROOT, "03_HiC_0d_fixed/sample_manifest_fixed.tsv"))

load_hic10_full <- function(geno_nm) {
  sids <- manifest[true_genotype == geno_nm, server_lib_name]
  bins_ref <- NULL; px_acc <- list(); tot_contacts <- numeric(length(sids))
  for (k in seq_along(sids)) {
    mc_f <- file.path(DATA_ROOT, "03_HiC_0d_fixed/mcool_per_rep", paste0(sids[k], ".mcool"))
    b <- data.table(
      id    = seq_along(h5read(mc_f, "/resolutions/10000/bins/start")) - 1L,
      chrom = as.character(h5read(mc_f, "/resolutions/10000/bins/chrom")),
      start = as.integer(h5read(mc_f, "/resolutions/10000/bins/start")),
      end   = as.integer(h5read(mc_f, "/resolutions/10000/bins/end"))
    )
    if (is.null(bins_ref)) bins_ref <- b[, .(id, chrom, start, end)]
    p <- data.table(
      b1  = as.integer(h5read(mc_f, "/resolutions/10000/pixels/bin1_id")),
      b2  = as.integer(h5read(mc_f, "/resolutions/10000/pixels/bin2_id")),
      cnt = as.numeric(h5read(mc_f, "/resolutions/10000/pixels/count"))
    )
    H5close()
    tot_c <- sum(p$cnt)
    tot_contacts[k] <- tot_c
    keep  <- b$chrom[p$b1 + 1L] == b$chrom[p$b2 + 1L] & (p$b2 - p$b1) <= 60L
    ps <- p[keep]
    px_acc[[k]] <- data.table(b1 = ps$b1, b2 = ps$b2, c_val = ps$cnt / (tot_c / 1e6))
  }
  px_m <- rbindlist(px_acc)[, .(c_val = mean(c_val)), by = .(b1, b2)]
  bins_per_chr <- bins_ref[, .N, by = chrom]$N
  d_tab <- px_m[b2 > b1 & (b2 - b1) <= 25L, .(s = sum(c_val)), by = .(d = b2 - b1)]
  d_tab[, valid_pairs := sapply(d, function(dd) sum(pmax(0L, bins_per_chr - dd)))]
  d_tab[, mean_c := s / pmax(1, valid_pairs)]
  d_tab[, dist_bp := d * 10000]
  fit_pl <- lm(log(mean_c) ~ log(dist_bp), data = d_tab[d >= 1L & d <= 20L & mean_c > 0])
  pl_a       <- as.numeric(coef(fit_pl)[1])
  pl_gam_raw <- -as.numeric(coef(fit_pl)[2])
  pl_gam     <- pmax(0.85, pl_gam_raw)
  pl_r2      <- summary(fit_pl)$r.squared
  pl_bin     <- numeric(26L)
  pl_bin[d_tab$d + 1L] <- d_tab$mean_c

  px_sub <- copy(px_m[b2 >= b1 & (b2 - b1) <= 25L])
  px_sub[, d := b2 - b1]
  px_sub[, oe := ifelse(d >= 1L & pl_bin[d + 1L] > 0, c_val / pl_bin[d + 1L], NA_real_)]
  setkey(px_sub, b1, b2)

  list(
    genotype     = geno_nm,
    libs         = paste(sids, collapse = ","),
    mean_tot_M   = round(mean(tot_contacts) / 1e6, 3),
    bins         = bins_ref,
    px           = px_sub,
    pl_a         = pl_a,
    pl_gam_raw   = pl_gam_raw,
    pl_gam       = pl_gam,
    pl_r2        = pl_r2,
    pl_bin       = pl_bin,
    decay_dt     = d_tab
  )
}

h10_A <- load_hic10_full("A056")
h10_B <- load_hic10_full("RB")

chr_bin0 <- h10_A$bins[, .(b0 = min(id)), by = chrom]
b0_map   <- setNames(chr_bin0$b0, chr_bin0$chrom)

cat(sprintf("  A056 10-kb 幂律拟合 (10-200 kb): intercept=%.4f, gamma_raw=%.4f (used=%.4f), R2=%.4f\n",
            h10_A$pl_a, h10_A$pl_gam_raw, h10_A$pl_gam, h10_A$pl_r2))
cat(sprintf("  RB   10-kb 幂律拟合 (10-200 kb): intercept=%.4f, gamma_raw=%.4f (used=%.4f), R2=%.4f\n",
            h10_B$pl_a, h10_B$pl_gam_raw, h10_B$pl_gam, h10_B$pl_r2))

cat("\n==== [2/5] 重建全分母候选对并校验 M1 v2 基线 0 误差复现 ====\n")
# 提取核心启动子 [-750, +500] 归一化活性，用于全分母接触公式敏感性对比
bw_pair <- function(p1, p2) {
  (import.bw(file.path(DATA_ROOT, p1), as = "RleList") +
   import.bw(file.path(DATA_ROOT, p2), as = "RleList")) / 2
}
rle_atac_A <- bw_pair("02_ATAC_560/bw/A056-0d-1.cpm.bw",        "02_ATAC_560/bw/A056-0d-2.cpm.bw")
rle_atac_B <- bw_pair("02_ATAC_560/bw/RB-0d-1.cpm.bw",          "02_ATAC_560/bw/RB-0d-2.cpm.bw")
rle_ac_A   <- bw_pair("01_CUTTag_560/bw/A056-27ac-0d-1.cpm.bw", "01_CUTTag_560/bw/A056-27ac-0d-2.cpm.bw")
rle_ac_B   <- bw_pair("01_CUTTag_560/bw/RB-27ac-0d-1.cpm.bw",   "01_CUTTag_560/bw/RB-27ac-0d-2.cpm.bw")

si_bw <- Seqinfo(seqnames = names(rle_atac_A), seqlengths = elementNROWS(rle_atac_A))
prom_self_gr <- trim(suppressWarnings(GRanges(
  deg_dt$chr,
  IRanges(ifelse(deg_dt$strand == "+", pmax(1L, deg_dt$start - 750L),  pmax(1L, deg_dt$end - 500L)),
          ifelse(deg_dt$strand == "+", pmin(len_map[deg_dt$chr], deg_dt$start + 500L), pmin(len_map[deg_dt$chr], deg_dt$end + 750L))),
  strand = "*", seqinfo = si_bw
)))
seqlevels(prom_self_gr) <- names(rle_atac_A)
seqinfo(prom_self_gr)   <- si_bw

qnorm_two <- function(v1, v2) {
  r1 <- rank(v1, ties.method = "min")
  r2 <- rank(v2, ties.method = "min")
  avg_sorted <- (sort(v1) + sort(v2)) / 2
  list(a = avg_sorted[r1], b = avg_sorted[r2])
}
qn_at_pr <- qnorm_two(binnedAverage(prom_self_gr, rle_atac_A, "v")$v, binnedAverage(prom_self_gr, rle_atac_B, "v")$v)
qn_ac_pr <- qnorm_two(binnedAverage(prom_self_gr, rle_ac_A,   "v")$v, binnedAverage(prom_self_gr, rle_ac_B,   "v")$v)
deg_dt[, `:=`(
  Prom_Act_A056 = sqrt(pmax(0, qn_at_pr$a) * pmax(0, qn_ac_pr$a)),
  Prom_Act_RB   = sqrt(pmax(0, qn_at_pr$b) * pmax(0, qn_ac_pr$b))
)]

exp_genes  <- deg_dt[TPM_A056 >= 1.0 | TPM_RB >= 1.0]
enh_mid_gr <- GRanges(elem_all_dt$chr, IRanges(elem_all_dt$mid, elem_all_dt$mid))
tss_win_gr <- GRanges(exp_genes$chr, IRanges(pmax(1L, exp_genes$tss - 200000L),
                                             pmin(len_map[exp_genes$chr], exp_genes$tss + 200000L)))
ov_pairs <- findOverlaps(enh_mid_gr, tss_win_gr)

ep_dt <- data.table(e_idx = queryHits(ov_pairs), g_idx = subjectHits(ov_pairs))
ep_dt[, `:=`(
  enh_id         = elem_all_dt$enh_id[e_idx],
  pool_type      = elem_all_dt$pool_type[e_idx],
  enhancer_class = elem_all_dt$enhancer_class[e_idx],
  chr            = elem_all_dt$chr[e_idx],
  enh_mid        = elem_all_dt$mid[e_idx],
  gene_id        = exp_genes$gene_id[g_idx],
  gene_tss       = exp_genes$tss[g_idx],
  dist_bp        = abs(elem_all_dt$mid[e_idx] - exp_genes$tss[g_idx]),
  in_A056        = elem_all_dt$in_A056_peak[e_idx],
  in_RB          = elem_all_dt$in_RB_peak[e_idx],
  valid_A056     = elem_all_dt$valid_enh_A056[e_idx],
  valid_RB       = elem_all_dt$valid_enh_RB[e_idx],
  Act_A056       = elem_all_dt$Act_A056[e_idx],
  Act_RB         = elem_all_dt$Act_RB[e_idx],
  Prom_A056      = exp_genes$Prom_Act_A056[g_idx],
  Prom_RB        = exp_genes$Prom_Act_RB[g_idx],
  TPM_A056       = exp_genes$TPM_A056[g_idx],
  TPM_RB         = exp_genes$TPM_RB[g_idx]
)]
ep_dt <- ep_dt[dist_bp >= 1500L]

ep_dt[, `:=`(
  bin_e = as.integer(b0_map[chr] + (enh_mid  %/% 10000L)),
  bin_g = as.integer(b0_map[chr] + (gene_tss %/% 10000L))
)]
ep_dt[, `:=`(
  b_min = pmin(bin_e, bin_g),
  b_max = pmax(bin_e, bin_g),
  d_bin = pmin(25L, abs(bin_e - bin_g))
)]

lk_all <- data.table(b1 = ep_dt$b_min, b2 = ep_dt$b_max)
obs_cA <- h10_A$px[lk_all, on = .(b1, b2), x.c_val]; obs_cA[is.na(obs_cA)] <- 0
obs_cB <- h10_B$px[lk_all, on = .(b1, b2), x.c_val]; obs_cB[is.na(obs_cB)] <- 0
oe_cA  <- ifelse(ep_dt$d_bin >= 1L, obs_cA / h10_A$pl_bin[ep_dt$d_bin + 1L], NA_real_)
oe_cB  <- ifelse(ep_dt$d_bin >= 1L, obs_cB / h10_B$pl_bin[ep_dt$d_bin + 1L], NA_real_)
ep_dt[, `:=`(obs_HiC_A056 = obs_cA, obs_HiC_RB = obs_cB, OE_A056 = oe_cA, OE_RB = oe_cB)]

# 通用 ABC 全分母求解函数（支持切换不同接触项模型）
run_abc_with_contact_mode <- function(mode_name) {
  calc_c <- function(dist_v, h_obj, obs_v, d_bin_v, is_prom = FALSE) {
    pl_fn <- function(d_bp) exp(h_obj$pl_a) * (pmax(180, as.numeric(d_bp)) ^ (-h_obj$pl_gam))
    if (is_prom) {
      base_p <- pl_fn(180)
      if (mode_name == "M1_Additive_Pseudo100kb") return(base_p + pl_fn(100000))
      if (mode_name == "M2_Additive_Pseudo200kb") return(base_p + pl_fn(200000))
      return(base_p)
    }
    base_pl <- pl_fn(pmax(500, as.numeric(dist_v)))
    eb      <- h_obj$pl_bin[d_bin_v + 1L]
    if (mode_name == "M0_M1v2_Shrinkage") {
      ratio <- ifelse(d_bin_v >= 1L & eb > 0, (obs_v + eb) / (2 * eb), 1.0)
      return(base_pl * pmin(pmax(ratio, 0.35), 8.0))
    } else if (mode_name %in% c("M1_Additive_Pseudo100kb", "M2_Additive_Pseudo200kb")) {
      d_ps   <- if (mode_name == "M1_Additive_Pseudo100kb") 100000 else 200000
      pseudo <- pmin(base_pl, pl_fn(d_ps))
      c_scal <- ifelse(d_bin_v >= 1L & eb > 0, base_pl * pmin(obs_v / eb, 20.0), base_pl)
      return(c_scal + pseudo)
    } else if (mode_name == "M3_Pure_PowerLaw") {
      return(base_pl)
    } else if (mode_name == "M4_CrossBin_Unshrunk_ObsHiC") {
      # 跨 bin 直接采用幂律缩放实测 Hi-C (仅加极小数值底 0.05 防全零除零)，同 bin 保持幂律入分母
      c_scal <- ifelse(d_bin_v >= 1L & eb > 0, base_pl * pmin(pmax(obs_v / eb, 0.05), 20.0), base_pl)
      return(c_scal)
    }
    stop("未知接触项模式: ", mode_name)
  }

  cA <- calc_c(ep_dt$dist_bp, h10_A, ep_dt$obs_HiC_A056, ep_dt$d_bin, FALSE)
  cB <- calc_c(ep_dt$dist_bp, h10_B, ep_dt$obs_HiC_RB,   ep_dt$d_bin, FALSE)
  pA <- calc_c(180, h10_A, 0, 0, TRUE)
  pB <- calc_c(180, h10_B, 0, 0, TRUE)

  tmp <- ep_dt[, .(enh_id, gene_id, pool_type, dist_bp, d_bin, in_A056, in_RB,
                   valid_A056, valid_RB, Act_A056, Act_RB, Prom_A056, Prom_RB, TPM_A056, TPM_RB)]
  tmp[, `:=`(
    AxC_A = ifelse(in_A056 & TPM_A056 >= 1.0, Act_A056 * cA, 0),
    AxC_B = ifelse(in_RB   & TPM_RB   >= 1.0, Act_RB   * cB, 0),
    PAxC_A = pmax(0.35, Prom_A056) * pA,
    PAxC_B = pmax(0.35, Prom_RB)   * pB
  )]
  tmp[, `:=`(
    den_A = PAxC_A[1] + sum(AxC_A),
    den_B = PAxC_B[1] + sum(AxC_B)
  ), by = gene_id]
  tmp[, `:=`(
    ABC_A = ifelse(pool_type == "Clean_Distal" & valid_A056 & den_A > 0 & TPM_A056 >= 1.0, round(AxC_A / den_A, 5), 0),
    ABC_B = ifelse(pool_type == "Clean_Distal" & valid_RB   & den_B > 0 & TPM_RB   >= 1.0, round(AxC_B / den_B, 5), 0)
  )]
  tmp[pool_type == "Clean_Distal"]
}

m0_clean <- run_abc_with_contact_mode("M0_M1v2_Shrinkage")
m0_A <- m0_clean[ABC_A >= 0.020][order(enh_id, gene_id)]
m0_B <- m0_clean[ABC_B >= 0.020][order(enh_id, gene_id)]
ref_A <- copy(epA)[order(enh_id, gene_id)]
ref_B <- copy(epB)[order(enh_id, gene_id)]
stopifnot(
  nrow(m0_A) == nrow(ref_A),
  nrow(m0_B) == nrow(ref_B),
  identical(m0_A$enh_id, ref_A$enh_id),
  identical(m0_A$gene_id, ref_A$gene_id),
  max(abs(m0_A$ABC_A - ref_A$ABC_A056)) == 0,
  max(abs(m0_B$ABC_B - ref_B$ABC_RB))   == 0
)
cat("  [校验通过] M0 基线全分母重算与 M1 v2 已落盘 03/04 表 ABC 分数误差 = 0.00000\n")

cat("\n==== [3/5] 唯一增强子水平去伪重复活性相关性 + 连接对级距离偏相关与分层检验 ====\n")
# 为纯净候选对挂载 M0 基线 ABC 分数与精确 O/E
clean_pairs <- merge(
  m0_clean,
  ep_dt[pool_type == "Clean_Distal", .(enh_id, gene_id, chr, enh_mid, gene_tss, obs_HiC_A056, obs_HiC_RB, OE_A056, OE_RB)],
  by = c("enh_id", "gene_id"), sort = FALSE
)
clean_pairs[, contact_source := ifelse(d_bin == 0L, "Same_10kb_bin_PowerLaw", "Cross_10kb_bin_HiC_Coupled")]

# 构造各分析子集
u_ep  <- unique(rbindlist(list(epA, epB)), by = c("enh_id", "gene_id"))
u_ep  <- merge(u_ep, clean_pairs[, .(enh_id, gene_id, obs_HiC_A056, obs_HiC_RB, OE_A056, OE_RB, contact_source)],
               by = c("enh_id", "gene_id"), all.x = TRUE, sort = FALSE)

sh_ep <- copy(u_ep[ABC_A056 >= 0.020 & ABC_RB >= 0.020])
sh_ep[, is_stable := abs(log2((ABC_RB + 0.005) / (ABC_A056 + 0.005))) <= log2(1.5)]
st_ep <- copy(sh_ep[is_stable == TRUE])
u_pos <- copy(u_ep[ABC_A056 > 0 & ABC_RB > 0])
dv_pairs <- copy(clean_pairs[valid_A056 & valid_RB & TPM_A056 >= 1.0 & TPM_RB >= 1.0 & ABC_A > 0 & ABC_B > 0])
setnames(dv_pairs, c("ABC_A", "ABC_B"), c("ABC_A056", "ABC_RB"))

stopifnot(nrow(sh_ep) == 381L, nrow(st_ep) == 281L)

# 为全部纯净远端元件计算到最近表达基因 TSS (无表达基因则最近注释基因 TSS) 的物理距离，用于无缺失偏相关
exp_tss_gr <- GRanges(exp_genes$chr, IRanges(exp_genes$tss, exp_genes$tss))
all_tss_gr <- GRanges(deg_dt$chr,    IRanges(deg_dt$tss,    deg_dt$tss))
dc_mid_gr  <- GRanges(distal_dt$chr, IRanges(distal_dt$mid, distal_dt$mid))
d2exp <- distanceToNearest(dc_mid_gr, exp_tss_gr)
d2all <- distanceToNearest(dc_mid_gr, all_tss_gr)
distal_dt[, nearest_exp_tss_bp := NA_integer_]
distal_dt[queryHits(d2exp), nearest_exp_tss_bp := mcols(d2exp)$distance]
distal_dt[is.na(nearest_exp_tss_bp), nearest_exp_tss_bp := mcols(d2all)$distance[is.na(nearest_exp_tss_bp)]]
distal_dt[, nearest_exp_tss_bp := pmax(1500L, nearest_exp_tss_bp)]

# 构造 5 个唯一增强子集合（绝对 0 重复 enh_id）
enh_sh158_ids <- unique(sh_ep$enh_id)
enh_sh161_ids <- intersect(unique(epA$enh_id), unique(epB$enh_id))
enh_st125_ids <- unique(st_ep$enh_id)
enh_un202_ids <- unique(u_pos$enh_id)
enh_dv526_ids <- distal_dt[valid_enh_A056 & valid_enh_RB, enh_id]

mk_uniq_enh_sub <- function(eids, ref_pair_dt = NULL) {
  sub <- copy(distal_dt[enh_id %in% eids])
  if (!is.null(ref_pair_dt)) {
    md <- ref_pair_dt[, .(min_target_dist_bp = min(dist_bp)), by = enh_id]
    sub <- merge(sub, md, by = "enh_id", all.x = TRUE, sort = FALSE)
    sub[is.na(min_target_dist_bp), min_target_dist_bp := nearest_exp_tss_bp]
  } else {
    sub[, min_target_dist_bp := nearest_exp_tss_bp]
  }
  stopifnot(nrow(sub) == uniqueN(sub$enh_id), sum(is.na(sub$Act_A056)) == 0L, sum(is.na(sub$Act_RB)) == 0L)
  sub
}

ue_sh158 <- mk_uniq_enh_sub(enh_sh158_ids, sh_ep)
ue_sh161 <- mk_uniq_enh_sub(enh_sh161_ids, rbindlist(list(epA[enh_id %in% enh_sh161_ids], epB[enh_id %in% enh_sh161_ids])))
ue_st125 <- mk_uniq_enh_sub(enh_st125_ids, st_ep)
ue_un202 <- mk_uniq_enh_sub(enh_un202_ids, u_pos)
ue_dv526 <- mk_uniq_enh_sub(enh_dv526_ids, NULL)

cor_rows <- list()

# A. 唯一增强子水平 Activity 相关性 (彻底去伪重复)
cor_rows[[length(cor_rows) + 1L]] <- calc_cor_row(
  "SharedActive", "Unique enhancers of shared active E-P pairs (both ABC >= 0.020)",
  "Unique_Enhancer", "Activity", "Enhancer Activity log2(Ae)",
  log2(ue_sh158$Act_A056 + 0.05), log2(ue_sh158$Act_RB + 0.05), ue_sh158$min_target_dist_bp
)
cor_rows[[length(cor_rows) + 1L]] <- calc_cor_row(
  "SharedEnh_AllActive", "All unique enhancers active in both genotypes (incl. 3 target-switched)",
  "Unique_Enhancer", "Activity", "Enhancer Activity log2(Ae)",
  log2(ue_sh161$Act_A056 + 0.05), log2(ue_sh161$Act_RB + 0.05), ue_sh161$min_target_dist_bp
)
cor_rows[[length(cor_rows) + 1L]] <- calc_cor_row(
  "DualValid_All", "All dual-admitted clean distal enhancers (no ABC threshold pre-filter)",
  "Unique_Enhancer", "Activity", "Enhancer Activity log2(Ae)",
  log2(ue_dv526$Act_A056 + 0.05), log2(ue_dv526$Act_RB + 0.05), ue_dv526$min_target_dist_bp
)

# B. 连接对水平相关性 (SharedActive, Stable, Union, DualValid_AllPairs)
pair_specs <- list(
  list(code = "SharedActive", lbl = "Unfiltered shared active E-P pairs (both ABC >= 0.020)", d = sh_ep, ue = NULL),
  list(code = "Stable",       lbl = "Conserved Stable E-P pairs (|log2FC| <= 0.585)",         d = st_ep, ue = ue_st125),
  list(code = "Union",        lbl = "Union nonzero E-P pairs (at least one ABC >= 0.020)",    d = u_pos, ue = ue_un202),
  list(code = "DualValid_EP", lbl = "All unthresholded dual-admitted cis E-P pairs (<=200 kb)", d = dv_pairs, ue = NULL)
)

for (sp in pair_specs) {
  if (!is.null(sp$ue)) {
    cor_rows[[length(cor_rows) + 1L]] <- calc_cor_row(
      sp$code, paste0("Unique enhancers in ", sp$code, " set"),
      "Unique_Enhancer", "Activity", "Enhancer Activity log2(Ae)",
      log2(sp$ue$Act_A056 + 0.05), log2(sp$ue$Act_RB + 0.05), sp$ue$min_target_dist_bp
    )
  }
  dd    <- sp$d
  dd_cb <- dd[d_bin >= 1L]
  dd_sb <- dd[d_bin == 0L]

  cor_rows[[length(cor_rows) + 1L]] <- calc_cor_row(
    sp$code, sp$lbl, "EP_Connection", "ABC", "ABC score (all pairs)",
    dd$ABC_A056, dd$ABC_RB, dd$dist_bp
  )
  cor_rows[[length(cor_rows) + 1L]] <- calc_cor_row(
    sp$code, sp$lbl, "EP_Connection", "ABC_log", "log10(ABC score)",
    log10(dd$ABC_A056 + 1e-4), log10(dd$ABC_RB + 1e-4), dd$dist_bp
  )
  cor_rows[[length(cor_rows) + 1L]] <- calc_cor_row(
    sp$code, paste0(sp$lbl, " [d_bin >= 1, Hi-C coupled]"),
    "EP_Connection", "ABC_crossbin", "ABC score (cross-10kb-bin Hi-C coupled)",
    dd_cb$ABC_A056, dd_cb$ABC_RB, dd_cb$dist_bp
  )
  if (nrow(dd_sb) >= 10L) {
    cor_rows[[length(cor_rows) + 1L]] <- calc_cor_row(
      sp$code, paste0(sp$lbl, " [d_bin == 0, same-10kb-bin power-law]"),
      "EP_Connection", "ABC_samebin", "ABC score (same-10kb-bin power-law)",
      dd_sb$ABC_A056, dd_sb$ABC_RB, dd_sb$dist_bp
    )
  }
  cor_rows[[length(cor_rows) + 1L]] <- calc_cor_row(
    sp$code, paste0(sp$lbl, " [d_bin >= 1]"),
    "EP_Connection", "OE_10kb", "10-kb Hi-C log2(O/E + 0.1)",
    log2(dd_cb$OE_A056 + 0.1), log2(dd_cb$OE_RB + 0.1), dd_cb$dist_bp
  )
}

cor_bench_dt <- rbindlist(cor_rows)
# 按清晰逻辑顺序排列
set_ord <- c("SharedActive", "SharedEnh_AllActive", "Stable", "Union", "DualValid_All", "DualValid_EP")
met_ord <- c("Activity", "ABC", "ABC_log", "ABC_crossbin", "ABC_samebin", "OE_10kb")
cor_bench_dt[, `:=`(
  .s = match(set_code, set_ord),
  .m = match(metric_code, met_ord)
)]
setorder(cor_bench_dt, .s, .m)
cor_bench_dt[, c(".s", ".m") := NULL]

# 距离分箱函数（每档内部严格按 enh_id 去重计算 r_Activity）
build_dist_strat <- function(dt_in, breaks_kb, labels_kb) {
  d <- copy(dt_in)
  d[, dist_stratum := cut(dist_bp / 1000, breaks = breaks_kb, include.lowest = TRUE, labels = labels_kb)]
  d[!is.na(dist_stratum), {
    u_e <- unique(.SD, by = "enh_id")
    doe <- .SD[d_bin >= 1L & is.finite(OE_A056) & is.finite(OE_RB)]
    .(
      n_shared       = .N,
      n_unique_enh   = nrow(u_e),
      n_crossbin_oe  = nrow(doe),
      n_stable       = sum(is_stable),
      pct_stable     = round(100 * mean(is_stable), 1),
      r_Activity     = if (nrow(u_e) >= 4L) round(cor(log2(u_e$Act_A056 + 0.05), log2(u_e$Act_RB + 0.05)), 4) else NA_real_,
      rho_Activity   = if (nrow(u_e) >= 4L) round(cor(log2(u_e$Act_A056 + 0.05), log2(u_e$Act_RB + 0.05), method = "spearman"), 4) else NA_real_,
      r_ABC          = if (.N >= 4L)        round(cor(log10(ABC_A056), log10(ABC_RB)), 4) else NA_real_,
      rho_ABC        = if (.N >= 4L)        round(cor(ABC_A056, ABC_RB, method = "spearman"), 4) else NA_real_,
      r_OE_10kb      = if (nrow(doe) >= 5L) round(cor(log2(doe$OE_A056 + 0.1), log2(doe$OE_RB + 0.1)), 4) else NA_real_,
      rho_OE_10kb    = if (nrow(doe) >= 5L) round(cor(doe$OE_A056, doe$OE_RB, method = "spearman"), 4) else NA_real_
    )
  }, by = dist_stratum][order(dist_stratum)]
}

# 主表采用稳健 3 档 (每档 >= 65 对)，附表保留原始 4 档明细
dist_strat_3bin <- build_dist_strat(sh_ep, c(1.5, 10, 25, 200), c("1.5-10", "10-25", "25-200"))
dist_strat_4bin <- build_dist_strat(sh_ep, c(1.5, 10, 25, 50, 200), c("1.5-10", "10-25", "25-50", "50-200"))
dist_strat_4bin[, sample_note := ifelse(n_shared < 15L, "Sparse tail bin (n < 15 pairs; merged into 25-200 kb in main table)", "Adequate sample size")]

# 构造 161 个双品种活性增强子唯一明细表（系统 gene_id 与 gene_symbol 严格分列存放）
agg_targets <- function(ep_dt_in) {
  ep_dt_in[, .(
    n_targets          = .N,
    target_gene_ids    = paste(gene_id, collapse = ";"),
    target_symbols     = paste(ifelse(is.na(gene_symbol) | gene_symbol == "", display_name, gene_symbol), collapse = ";"),
    target_Ath_ids     = paste(ifelse(is.na(Ath_gene_id) | Ath_gene_id == "", "NA", Ath_gene_id), collapse = ";"),
    target_Ath_symbols = paste(ifelse(is.na(Ath_symbol)  | Ath_symbol  == "", "NA", Ath_symbol),  collapse = ";"),
    max_ABC            = round(max(ifelse("ABC_A056" %in% names(.SD) & all(ABC_A056 >= 0.020), ABC_A056, pmax(ABC_A056, ABC_RB))), 5)
  ), by = enh_id]
}
tgA <- epA[enh_id %in% enh_sh161_ids, .(
  n_targets_A056          = .N,
  target_gene_ids_A056    = paste(gene_id, collapse = ";"),
  target_symbols_A056     = paste(ifelse(is.na(gene_symbol) | gene_symbol == "", display_name, gene_symbol), collapse = ";"),
  target_Ath_ids_A056     = paste(ifelse(is.na(Ath_gene_id) | Ath_gene_id == "", "NA", Ath_gene_id), collapse = ";"),
  target_Ath_symbols_A056 = paste(ifelse(is.na(Ath_symbol)  | Ath_symbol  == "", "NA", Ath_symbol),  collapse = ";"),
  max_ABC_A056            = round(max(ABC_A056), 5)
), by = enh_id]
tgB <- epB[enh_id %in% enh_sh161_ids, .(
  n_targets_RB          = .N,
  target_gene_ids_RB    = paste(gene_id, collapse = ";"),
  target_symbols_RB     = paste(ifelse(is.na(gene_symbol) | gene_symbol == "", display_name, gene_symbol), collapse = ";"),
  target_Ath_ids_RB     = paste(ifelse(is.na(Ath_gene_id) | Ath_gene_id == "", "NA", Ath_gene_id), collapse = ";"),
  target_Ath_symbols_RB = paste(ifelse(is.na(Ath_symbol)  | Ath_symbol  == "", "NA", Ath_symbol),  collapse = ";"),
  max_ABC_RB            = round(max(ABC_RB), 5)
), by = enh_id]
sh_cnt <- sh_ep[, .(n_shared_targets = .N, n_stable_targets = sum(is_stable)), by = enh_id]

unique_shared_enh_dt <- merge(
  distal_dt[enh_id %in% enh_sh161_ids, .(enh_id, enhancer_class, chr, start, end, mid,
                                         ATAC_A056, ATAC_RB, H3K27ac_A056, H3K27ac_RB, Act_A056, Act_RB)],
  tgA, by = "enh_id", all.x = TRUE, sort = FALSE
)
unique_shared_enh_dt <- merge(unique_shared_enh_dt, tgB, by = "enh_id", all.x = TRUE, sort = FALSE)
unique_shared_enh_dt <- merge(unique_shared_enh_dt, sh_cnt, by = "enh_id", all.x = TRUE, sort = FALSE)
unique_shared_enh_dt[is.na(n_shared_targets), `:=`(n_shared_targets = 0L, n_stable_targets = 0L)]
unique_shared_enh_dt[, `:=`(
  in_shared_ep  = n_shared_targets > 0L,
  in_stable_ep  = n_stable_targets > 0L,
  shared_status = ifelse(n_shared_targets > 0L, "Same_Target_Shared", "Target_Switched")
)]
setorder(unique_shared_enh_dt, -in_shared_ep, -Act_RB)

cat("\n==== [4/5] 10-kb Hi-C 接触项构成透明化审计与 5 种接触公式敏感性对比 ====\n")
# 4.1 幂律参数与同 bin / 跨 bin / 零接触实测审计表
epA_m <- merge(epA[, .(enh_id, gene_id, dist_bp, d_bin)], clean_pairs[, .(enh_id, gene_id, obs_HiC_A056)], by = c("enh_id", "gene_id"))
epB_m <- merge(epB[, .(enh_id, gene_id, dist_bp, d_bin)], clean_pairs[, .(enh_id, gene_id, obs_HiC_RB)],   by = c("enh_id", "gene_id"))

mk_split_row <- function(set_nm, geno_nm, d_bin_v, obs_v, pl_h) {
  n_all <- length(d_bin_v)
  n_sb  <- sum(d_bin_v == 0L)
  n_cb  <- sum(d_bin_v >= 1L)
  n_cb_pos <- sum(d_bin_v >= 1L & obs_v > 0)
  n_cb_zero <- sum(d_bin_v >= 1L & obs_v == 0)
  data.table(
    connection_set         = set_nm,
    genotype               = geno_nm,
    n_total_pairs          = n_all,
    n_same_10kb_bin_d0     = n_sb,
    pct_same_10kb_bin_d0   = round(100 * n_sb / n_all, 2),
    n_cross_10kb_bin_ge1   = n_cb,
    pct_cross_10kb_bin_ge1 = round(100 * n_cb / n_all, 2),
    n_crossbin_obsHiC_gt0  = n_cb_pos,
    pct_crossbin_obsHiC_gt0_of_cross = round(100 * n_cb_pos / pmax(1L, n_cb), 2),
    n_crossbin_obsHiC_eq0  = n_cb_zero,
    pl_intercept_ln        = round(pl_h$pl_a, 4),
    pl_gamma_raw           = round(pl_h$pl_gam_raw, 4),
    pl_gamma_used          = round(pl_h$pl_gam, 4),
    pl_fit_R2_10_200kb     = round(pl_h$pl_r2, 4),
    self_prom_anchor_bp    = 180L,
    self_prom_act_floor    = 0.35
  )
}

hic_model_audit_dt <- rbindlist(list(
  mk_split_row("A056_Active_EP (ABC>=0.020)", "A056", epA_m$d_bin, epA_m$obs_HiC_A056, h10_A),
  mk_split_row("RB_Active_EP (ABC>=0.020)",   "RB",   epB_m$d_bin, epB_m$obs_HiC_RB,   h10_B),
  mk_split_row("Shared_Active_EP (381)",      "A056", sh_ep$d_bin, sh_ep$obs_HiC_A056, h10_A),
  mk_split_row("Shared_Active_EP (381)",      "RB",   sh_ep$d_bin, sh_ep$obs_HiC_RB,   h10_B),
  mk_split_row("Conserved_Stable_EP (281)",   "A056", st_ep$d_bin, st_ep$obs_HiC_A056, h10_A),
  mk_split_row("Conserved_Stable_EP (281)",   "RB",   st_ep$d_bin, st_ep$obs_HiC_RB,   h10_B)
))

# 4.2 5 种接触项公式在全分母下的预测一致性与相关性敏感性对比
modes_info <- list(
  list(code = "M0_M1v2_Shrinkage",          desc = "Baseline M1 v2: PL(d)*clamp(0.5+0.5*O/E, 0.35, 8.0) for d_bin>=1; PL(d) for d_bin==0"),
  list(code = "M1_Additive_Pseudo100kb",    desc = "Engreitz/Fulco additive pseudocount: C_HiC_scaled + min(PL(d), PL(100 kb))"),
  list(code = "M2_Additive_Pseudo200kb",    desc = "Engreitz/Fulco additive pseudocount: C_HiC_scaled + min(PL(d), PL(200 kb))"),
  list(code = "M3_Pure_PowerLaw",           desc = "Distance power-law only PL(d) (zero experimental Hi-C input benchmark)"),
  list(code = "M4_CrossBin_Unshrunk_ObsHiC",desc = "Unshrunk cross-bin observed Hi-C scaling PL(d)*(O/E) for d_bin>=1 (evaluated on cross-bin)")
)

base_key_A  <- paste(m0_clean[ABC_A >= 0.020]$enh_id, m0_clean[ABC_A >= 0.020]$gene_id, sep = "|")
base_key_B  <- paste(m0_clean[ABC_B >= 0.020]$enh_id, m0_clean[ABC_B >= 0.020]$gene_id, sep = "|")
base_cb_A   <- paste(m0_clean[d_bin >= 1L & ABC_A >= 0.020]$enh_id, m0_clean[d_bin >= 1L & ABC_A >= 0.020]$gene_id, sep = "|")
base_cb_B   <- paste(m0_clean[d_bin >= 1L & ABC_B >= 0.020]$enh_id, m0_clean[d_bin >= 1L & ABC_B >= 0.020]$gene_id, sep = "|")
base_enh_A  <- unique(m0_clean[ABC_A >= 0.020]$enh_id)
base_enh_B  <- unique(m0_clean[ABC_B >= 0.020]$enh_id)

jacc_fn <- function(s1, s2) length(intersect(s1, s2)) / pmax(1L, length(union(s1, s2)))

sens_rows <- list()
for (mi in modes_info) {
  mc <- if (mi$code == "M0_M1v2_Shrinkage") copy(m0_clean) else run_abc_with_contact_mode(mi$code)
  is_cb_only <- (mi$code == "M4_CrossBin_Unshrunk_ObsHiC")
  mc_eval <- if (is_cb_only) mc[d_bin >= 1L] else mc
  ref_kA  <- if (is_cb_only) base_cb_A else base_key_A
  ref_kB  <- if (is_cb_only) base_cb_B else base_key_B

  kA <- paste(mc_eval[ABC_A >= 0.020]$enh_id, mc_eval[ABC_A >= 0.020]$gene_id, sep = "|")
  kB <- paste(mc_eval[ABC_B >= 0.020]$enh_id, mc_eval[ABC_B >= 0.020]$gene_id, sep = "|")
  eA <- unique(mc_eval[ABC_A >= 0.020]$enh_id)
  eB <- unique(mc_eval[ABC_B >= 0.020]$enh_id)

  sh_m <- mc_eval[ABC_A >= 0.020 & ABC_B >= 0.020]
  st_n <- sum(abs(log2((sh_m$ABC_B + 0.005) / (sh_m$ABC_A + 0.005))) <= log2(1.5))
  cr_m <- calc_cor_row(mi$code, mi$desc, "EP_Connection", "ABC", "ABC", sh_m$ABC_A, sh_m$ABC_B, sh_m$dist_bp)

  # 与 M0 在全部双品种有效候选连接上的连续 ABC 秩相关
  m_cmp <- merge(
    m0_clean[if (is_cb_only) d_bin >= 1L else TRUE, .(enh_id, gene_id, m0_A = ABC_A, m0_B = ABC_B)],
    mc_eval[, .(enh_id, gene_id, mc_A = ABC_A, mc_B = ABC_B)],
    by = c("enh_id", "gene_id")
  )
  rho_A_vs_M0 <- cor(m_cmp[m0_A > 0 | mc_A > 0]$m0_A, m_cmp[m0_A > 0 | mc_A > 0]$mc_A, method = "spearman")
  rho_B_vs_M0 <- cor(m_cmp[m0_B > 0 | mc_B > 0]$m0_B, m_cmp[m0_B > 0 | mc_B > 0]$mc_B, method = "spearman")

  sens_rows[[length(sens_rows) + 1L]] <- data.table(
    model_code             = mi$code,
    contact_formula        = mi$desc,
    eval_scope             = ifelse(is_cb_only, "Cross-10kb-bin pairs (d_bin>=1)", "All cis pairs (>=1.5 kb)"),
    n_enh_A056             = length(eA),
    n_enh_RB               = length(eB),
    n_ep_A056              = length(kA),
    n_ep_RB                = length(kB),
    recall_M0_ep_A056_pct  = round(100 * length(intersect(kA, ref_kA)) / length(ref_kA), 2),
    recall_M0_ep_RB_pct    = round(100 * length(intersect(kB, ref_kB)) / length(ref_kB), 2),
    jaccard_vs_M0_ep_A056  = round(jacc_fn(kA, ref_kA), 4),
    jaccard_vs_M0_ep_RB    = round(jacc_fn(kB, ref_kB), 4),
    spearman_ABC_vs_M0_A056= round(rho_A_vs_M0, 4),
    spearman_ABC_vs_M0_RB  = round(rho_B_vs_M0, 4),
    n_shared_active_ep     = nrow(sh_m),
    n_conserved_stable_ep  = st_n,
    pct_stable_of_shared   = round(100 * st_n / pmax(1L, nrow(sh_m)), 2),
    shared_ABC_raw_r       = cr_m$raw_r,
    shared_ABC_partial_r   = cr_m$partial_r
  )
}
contact_sensitivity_dt <- rbindlist(sens_rows)

cat("\n==== [5/5] Sanity Check 硬断言并写出 08 多工作表与更新 fig5_all_data.rds ====\n")
# 严格数值诚实性硬断言
stopifnot(
  all(!is.na(cor_bench_dt$raw_r)),
  all(!is.na(cor_bench_dt$partial_r)),
  all(cor_bench_dt$raw_P > 0),
  all(cor_bench_dt$partial_P > 0),
  all(is.finite(cor_bench_dt$log10_partial_P)),
  cor_bench_dt[set_code == "SharedActive" & metric_code == "Activity", n_pairs] == 158L,
  cor_bench_dt[set_code == "SharedEnh_AllActive" & metric_code == "Activity", n_pairs] == 161L,
  cor_bench_dt[set_code == "Stable" & metric_code == "Activity", n_pairs] == 125L,
  cor_bench_dt[set_code == "DualValid_All" & metric_code == "Activity", n_pairs] == 526L,
  nrow(unique_shared_enh_dt) == 161L,
  sum(unique_shared_enh_dt$in_shared_ep) == 158L,
  all(!is.na(dist_strat_3bin$r_Activity)),
  all(!is.na(dist_strat_3bin$r_OE_10kb))
)

write_tsv_xlsx(
  cor_bench_dt,
  file.path(DIR_TABLE, "08_ABC跨种质相关性距离偏相关与分层验证表"),
  sheet = "Deconfounded_Correlations",
  extra_sheets = list(
    "Dist_Stratified_3Bins_Main"  = dist_strat_3bin,
    "Dist_Stratified_4Bins_Raw"   = dist_strat_4bin,
    "HiC_Contact_Source_Audit"    = hic_model_audit_dt,
    "Contact_Formula_Sensitivity" = contact_sensitivity_dt,
    "Unique_Shared_Enhancers_161" = unique_shared_enh_dt
  )
)

# 同步刷新 fig5_all_data.rds 关联槽位（不触碰 M1 已锁定的目录与剂量槽位）
f5_new <- f5_obj
f5_new$shared_ep <- sh_ep[, .(
  enh_id, enhancer_class, gene_id, chr, enh_start, enh_end, enh_mid, gene_tss,
  dist_bp, d_bin, contact_source, is_stable, Act_A056, Act_RB,
  obs_HiC_A056 = round(obs_HiC_A056, 4), obs_HiC_RB = round(obs_HiC_RB, 4),
  OE_A056 = round(OE_A056, 4), OE_RB = round(OE_RB, 4), ABC_A056, ABC_RB
)]
st_prev <- copy(as.data.table(f5_obj$stable_ep))
drop_cols <- intersect(c("obs_HiC_A056", "obs_HiC_RB", "OE_A056", "OE_RB", "contact_source"), names(st_prev))
if (length(drop_cols) > 0L) st_prev[, (drop_cols) := NULL]
st_prev <- merge(
  st_prev,
  sh_ep[is_stable == TRUE, .(enh_id, gene_id, contact_source,
                             obs_HiC_A056 = round(obs_HiC_A056, 4), obs_HiC_RB = round(obs_HiC_RB, 4),
                             OE_A056 = round(OE_A056, 4), OE_RB = round(OE_RB, 4))],
  by = c("enh_id", "gene_id"), all.x = TRUE, sort = FALSE
)
setorder(st_prev, -mean_ABC)
f5_new$stable_ep           <- st_prev
f5_new$cor_bench           <- cor_bench_dt
f5_new$dist_strat_cor      <- dist_strat_3bin
f5_new$dist_strat_cor_4bin <- dist_strat_4bin
f5_new$hic_model_audit     <- hic_model_audit_dt
f5_new$contact_sensitivity <- contact_sensitivity_dt
f5_new$unique_shared_enh   <- unique_shared_enh_dt

save_rds_atomic(f5_new, file.path(DIR_CACHE, "fig5_all_data.rds"))

cat("\n==================== M8 终验自检摘要 ====================\n")
cat("1. 去伪重复前后相关性总表 (cor_bench_dt):\n")
print(cor_bench_dt[, .(set_code, analysis_unit, metric_code, n_pairs, raw_r, raw_rho, partial_r, partial_rho, log10_partial_P)])
cat("\n2. 距离分层主表 (3 档, 档内 r_Activity 按唯一 enh_id 去重):\n")
print(dist_strat_3bin)
cat("\n3. 距离分层原始 4 档附表:\n")
print(dist_strat_4bin[, .(dist_stratum, n_shared, n_unique_enh, n_crossbin_oe, pct_stable, r_Activity, r_ABC, r_OE_10kb)])
cat("\n4. 10-kb Hi-C 同箱/跨箱与非零实测接触构成审计:\n")
print(hic_model_audit_dt[, .(connection_set, genotype, n_total_pairs, pct_same_10kb_bin_d0, pct_cross_10kb_bin_ge1, pct_crossbin_obsHiC_gt0_of_cross, pl_gamma_used, pl_fit_R2_10_200kb)])
cat("\n5. 5 种接触项公式敏感性交叉验证:\n")
print(contact_sensitivity_dt[, .(model_code, n_ep_A056, n_ep_RB, recall_M0_ep_A056_pct, recall_M0_ep_RB_pct, jaccard_vs_M0_ep_A056, jaccard_vs_M0_ep_RB, spearman_ABC_vs_M0_A056, spearman_ABC_vs_M0_RB, n_shared_active_ep, pct_stable_of_shared, shared_ABC_partial_r)])
cat("=========================================================\n")
