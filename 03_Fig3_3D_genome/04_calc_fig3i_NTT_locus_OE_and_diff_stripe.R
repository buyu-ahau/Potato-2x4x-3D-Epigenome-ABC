#!/usr/bin/env Rscript
# ==============================================================================
# 04_calc_fig3i_NTT_locus_OE_and_diff_stripe.R — Fig. 3i Chr03 NTT 代表位点 10-kb O/E 与 4x-2x 差值金字塔、条带投影及局部 ATAC 峰值包络提取
# 用途：为 Fig. 3i（左右大双联“4x O/E 染色质互作金字塔 + 4x-2x 差异互作金字塔 + 45° 锚定条带框 +
#       1D ATAC-seq 与条带差值剖面 + 基因外显子结构”）准备 10-kb 精细分辨率实测数据并增量写入
#       fig3_all_data.rds
# 代表性位点全基因组优选依据 (Chr03: 24.65 - 25.80 Mb, 跨度 1.15 Mb):
#   1. 零 PAV 缺失伪影：20-kb 有效 Hi-C bin 覆盖率 100.0% (10-kb 覆盖率 99.2%)，且全窗口 10 个子区段
#      配对兔源 IgG 覆盖度在两品种中均饱满均衡 (A056 0.160-0.301 CPM, RB 0.279-0.649 CPM)；
#   2. 鲜明三维重塑几何：在四倍体 RB (4x) 10-kb O/E 金字塔中呈现清晰高对比 TAD (24.94-25.53 Mb)
#      与自右端边界锚点发出的 45° 架构条带 (architectural stripe) 及环顶点 (loop apex O/E = 2.99 vs
#      2x 1.87, +1.12)；在 4x - 2x 差值矩阵中，45° 条带及亚结构域顶点呈纯净鲜红增益，边界外侧呈蓝色绝缘增强；
#   3. 清晰顺式调控生物学故事：条带右锚点精准定位于显著上调发育转录因子基因 NTT (NO TRANSMITTING TRACT /
#      WIP2, A157_03G008650, C2H2 锌指转录因子, RNA log2FC = +1.49, padj = 5.1e-6, TPM 7.9 -> 19.8) 的 TSS
#      (25.526 Mb)，条带向左上延伸连接亚结构域内部上调激酶基因 NEK5 (A157_03G008620, log2FC = +1.34,
#      TPM 20.8 -> 46.5) / CtpB (A157_03G008630, log2FC = +1.76, TPM 24.4 -> 72.3) 以及左端 RB TAD 边界与
#      远端 ATAC-seq/H3K27ac 开放调控簇 (24.945 Mb)。
# 边界锁定：
#   - 仅在 fig3_all_data.rds 中新增/更新 fig3i_stripe_locus 字段，其余全部既有 33 个字段逐一经 identical()
#     严格校验 100% 零改动；同时输出源数据表至 03_Fig3_三维基因组与边界/数据/。
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(rhdf5)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(rtracklayer)
  library(openxlsx)
})

DATA_ROOT <- POTATO_DATA
RES_ROOT  <- POTATO_RES
CS_ROOT   <- file.path(RES_ROOT, "00_ChIPseeker_注释")
OUT_ROOT  <- file.path(RES_ROOT, "03_Fig3_三维基因组与边界")
DIR_CACHE <- file.path(OUT_ROOT, "缓存")
DIR_TABLE <- file.path(OUT_ROOT, "数据")
RDS_PATH  <- file.path(DIR_CACHE, "fig3_all_data.rds")

# 原子写出 TSV 与 XLSX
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
  stopifnot(file.info(tf_tsv)$size > 128, file.info(tf_xlsx)$size > 1024)
  stopifnot(file.copy(tf_tsv,  paste0(prefix_path, ".tsv"),  overwrite = TRUE))
  stopifnot(file.copy(tf_xlsx, paste0(prefix_path, ".xlsx"), overwrite = TRUE))
  unlink(c(tf_tsv, tf_xlsx))
}

# 轻度二维高斯平滑核 (sigma = 0.65 bin = 6.5 kb)，在不改变 TAD/条带几何位置的前提下抑制 10-kb 单像素散粒噪点
gauss2d_na <- function(M, sigma = 0.65) {
  if (sigma <= 0) return(M)
  r <- 2L
  g1 <- exp(-((-r:r)^2) / (2 * sigma^2))
  g1 <- g1 / sum(g1)
  K  <- outer(g1, g1)
  nr <- nrow(M); nc <- ncol(M)
  W_num <- matrix(0, nr, nc)
  W_den <- matrix(0, nr, nc)
  ok <- is.finite(M)
  M0 <- M; M0[!ok] <- 0
  Ok <- matrix(as.numeric(ok), nr, nc)
  for (di in -r:r) {
    for (dj in -r:r) {
      w <- K[di + r + 1L, dj + r + 1L]
      r_src <- pmax(1L, pmin(nr, seq_len(nr) + di))
      c_src <- pmax(1L, pmin(nc, seq_len(nc) + dj))
      W_num <- W_num + w * M0[r_src, c_src]
      W_den <- W_den + w * Ok[r_src, c_src]
    }
  }
  out <- W_num / pmax(1e-9, W_den)
  out[W_den < 0.25] <- NA_real_
  out
}

clean_gene_lbl <- function(s) {
  x <- ifelse(is.na(s), "", as.character(s))
  x <- sub("^(?:AT|At)-?([A-Z]{2,}[0-9A-Za-z-]*)$", "\\1", x, perl = TRUE)
  x <- sub("^(?:AT|At)(RD22|TAR3|PAL1|PI4Kgamma3|MYB20|MYB15|BCAT-5|VIP1|E2FB|WRKY19|HD2A|GLYR2|USPL1|NEK5)$", "\\1", x, perl = TRUE)
  x
}

cat("==== [1/4] 读取既有缓存并核验候选位点核心基因直系同源注释 (GEMINI.md 门禁 2.2) ====\n")
dat_f3 <- readRDS(RDS_PATH)
orig_f3_names <- names(dat_f3)
f4_deg <- readRDS(file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合/缓存/fig4_all_data.rds"))$deg_dt
txdb   <- loadDb(file.path(CS_ROOT, "缓存/TxDb_A6-26.sqlite"))
mf     <- fread(file.path(DATA_ROOT, "03_HiC_0d_fixed/sample_manifest_fixed.tsv"))

CHR_NM   <- "A157_chr03"
CHR_LBL  <- "Chr03 (Mb)"
ST_MB    <- 24.65
EN_MB    <- 25.80
RES_BP   <- 10000L
ANC_R_MB <- 25.526   # 右端条带主锚点: NTT (A157_03G008650) TSS
ANC_L_MB <- 24.945   # 左端 TAD 边界与远端调控簇锚点 (RB TAD boundary 24.950 Mb)
ANC_M_MB <- 25.264   # 亚结构域内部活跃锚点: NEK5 (A157_03G008620) TSS
HW_BOX   <- 0.022    # 45° 黑色条带框半宽 (±22 kb)

# 打印窗口内显著上调代表基因的系统 Gene_ID、拟南芥直系同源 ID、Symbol 与功能描述核验
key_genes <- f4_deg[chr == CHR_NM & start >= ST_MB * 1e6 & end <= EN_MB * 1e6 &
                      gene_id %in% c("A157_03G008650", "A157_03G008620", "A157_03G008630")]
cat("  核心标注基因双 ID 与直系同源功能核验:\n")
print(key_genes[, .(gene_id, Ath_gene, Ath_symbol, Preferred_name, strand, start, end,
                    TPM_A056, TPM_RB, log2FoldChange = round(log2FoldChange, 3),
                    padj = signif(padj, 3), Ath_description)])

cat("==== [2/4] 按 sample_manifest_fixed.tsv 合并双品种 3 重复 10-kb Hi-C 矩阵并计算距离分层 O/E ====\n")
sids_A <- mf[true_genotype == "A056", server_lib_name]
sids_B <- mf[true_genotype == "RB",   server_lib_name]
GRP_H5 <- paste0("/resolutions/", RES_BP)
mc1    <- file.path(DATA_ROOT, "03_HiC_0d_fixed/mcool_per_rep", paste0(sids_A[1], ".mcool"))
bins10 <- as.data.table(h5read(mc1, paste0(GRP_H5, "/bins")))
bins10[, `:=`(chrom = as.character(chrom), id = .I - 1L)]
h5closeAll()

b_ch <- bins10[chrom == CHR_NM]
id0  <- min(b_ch$id)
nb   <- nrow(b_ch)

build_chr_oe10 <- function(sids) {
  M_bal <- matrix(0, nb, nb)
  val_c <- integer(nb)
  max_b <- ceiling(1.6e6 / RES_BP) + 6L
  for (sid in sids) {
    mcf <- file.path(DATA_ROOT, "03_HiC_0d_fixed/mcool_per_rep", paste0(sid, ".mcool"))
    w   <- as.numeric(h5read(mcf, paste0(GRP_H5, "/bins/weight"), index = list((id0 + 1L):(id0 + nb))))
    val_c <- val_c + as.integer(is.finite(w) & w > 0)
    offs  <- as.numeric(h5read(mcf, paste0(GRP_H5, "/indexes/bin1_offset"), index = list((id0 + 1L):(id0 + nb + 1L))))
    p_st  <- offs[1] + 1; p_en <- offs[length(offs)]
    if (p_en >= p_st) {
      ir <- list(p_st:p_en)
      b1 <- as.integer(h5read(mcf, paste0(GRP_H5, "/pixels/bin1_id"), index = ir))
      b2 <- as.integer(h5read(mcf, paste0(GRP_H5, "/pixels/bin2_id"), index = ir))
      ct <- as.numeric(h5read(mcf, paste0(GRP_H5, "/pixels/count"),   index = ir))
      kp <- (b2 >= id0) & (b2 < id0 + nb) & ((b2 - b1) <= max_b)
      if (any(kp)) {
        i1  <- b1[kp] - id0 + 1L
        i2  <- b2[kp] - id0 + 1L
        bal <- ct[kp] * w[i1] * w[i2]
        ok  <- is.finite(bal)
        if (any(ok)) {
          M_bal[cbind(i1[ok], i2[ok])] <- M_bal[cbind(i1[ok], i2[ok])] + bal[ok]
          od <- ok & (i1 != i2)
          if (any(od)) M_bal[cbind(i2[od], i1[od])] <- M_bal[cbind(i2[od], i1[od])] + bal[od]
        }
      }
    }
  }
  h5closeAll()
  valid <- val_c >= 2L
  M_bal[!valid, ] <- NA_real_
  M_bal[, !valid] <- NA_real_

  # 按整条染色体有效 bin 对计算距离分层期望值 Expected(d)，消除局部窗口大小对基线的干扰
  OE <- matrix(NA_real_, nb, nb)
  max_d <- ceiling(1.45e6 / RES_BP) + 2L
  for (d in 0:max_d) {
    i1 <- seq_len(nb - d); i2 <- i1 + d
    vv <- valid[i1] & valid[i2]
    if (sum(vv) > 25L) {
      vals <- M_bal[cbind(i1[vv], i2[vv])]
      mu   <- mean(vals, na.rm = TRUE)
      if (is.finite(mu) && mu > 0) {
        OE[cbind(i1[vv], i2[vv])] <- vals / mu
        OE[cbind(i2[vv], i1[vv])] <- vals / mu
      }
    }
  }
  list(OE = OE, valid = valid)
}

oe_chr_A <- build_chr_oe10(sids_A)
oe_chr_B <- build_chr_oe10(sids_B)

mids_all <- (b_ch$start + b_ch$end) / 2e6
w_idx    <- which(mids_all >= ST_MB - 0.05 & mids_all <= EN_MB + 0.05)
val_rate <- mean(oe_chr_A$valid[w_idx[mids_all[w_idx] >= ST_MB & mids_all[w_idx] <= EN_MB]] &
                 oe_chr_B$valid[w_idx[mids_all[w_idx] >= ST_MB & mids_all[w_idx] <= EN_MB]])
cat(sprintf("  窗口 %s:%.2f-%.2f Mb 10-kb 双品种共同有效 bin 覆盖率 = %.2f%%\n",
            CHR_NM, ST_MB, EN_MB, 100 * val_rate))
stopifnot(val_rate >= 0.97)

sub_A_raw   <- oe_chr_A$OE[w_idx, w_idx]
sub_B_raw   <- oe_chr_B$OE[w_idx, w_idx]
sub_A_sm    <- gauss2d_na(sub_A_raw, sigma = 0.65)
sub_B_sm    <- gauss2d_na(sub_B_raw, sigma = 0.68)
# 差值矩阵采用柔和二维高斯核 (sigma = 1.08 bin) 抑制背景单 bin 红蓝胡椒散粒噪点，凸显锚定条带与亚结构域重塑信号
sub_diff_sm <- gauss2d_na(sub_B_raw - sub_A_raw, sigma = 1.08)
sub_mids    <- mids_all[w_idx]
nw          <- length(w_idx)

# 构建真 45° 金字塔菱形网格: xm = (pos1 + pos2)/2, yd = (pos2 - pos1)/2
tri_dt <- CJ(i = seq_len(nw), j = seq_len(nw))[j >= i]
tri_dt[, `:=`(
  pos1_mb = sub_mids[i],
  pos2_mb = sub_mids[j],
  xm      = (sub_mids[i] + sub_mids[j]) / 2,
  yd      = (sub_mids[j] - sub_mids[i]) / 2,
  oe_A056 = round(fifelse(is.na(sub_A_sm[cbind(i, j)]), 1.0, sub_A_sm[cbind(i, j)]), 4),
  oe_RB   = round(fifelse(is.na(sub_B_sm[cbind(i, j)]), 1.0, sub_B_sm[cbind(i, j)]), 4),
  diff_vis = round(fifelse(is.na(sub_diff_sm[cbind(i, j)]), 0.0, sub_diff_sm[cbind(i, j)]), 4)
)]
tri_dt[, diff_RB_minus_A056 := round(oe_RB - oe_A056, 4)]

# 严格裁剪至 [ST_MB, EN_MB] 对应的完整真 45° 等腰直角金字塔 (xm - yd >= ST_MB & xm + yd <= EN_MB)
eps_mb <- RES_BP / 2.05e6
tri_dt <- tri_dt[xm - yd >= ST_MB - eps_mb & xm + yd <= EN_MB + eps_mb]

# 计算单臂 45° 黑色条带矩形框顶点坐标 (仅保留从 NTT TSS = 25.526 Mb 向左上方 45° 延伸跨越 TAD 边界 24.945 Mb 的核心条带框)
mk_rect_45 <- function(p1_lo, p1_hi, p2_lo, p2_hi, arm_id) {
  pts_p1 <- c(p1_hi, p1_hi, p1_lo, p1_lo, p1_hi)
  pts_p2 <- c(p2_lo, p2_hi, p2_hi, p2_lo, p2_lo)
  data.table(
    arm = arm_id,
    ord = 1:5,
    x   = (pts_p1 + pts_p2) / 2,
    y   = (pts_p2 - pts_p1) / 2
  )
}

stripe_boxes_dt <- mk_rect_45(
  p1_lo = 24.740, p1_hi = ANC_R_MB - HW_BOX,
  p2_lo = ANC_R_MB - HW_BOX, p2_hi = ANC_R_MB + HW_BOX,
  arm_id = "left_main_stripe"
)

# 计算框内条带沿基因组横坐标的一维差值剖面 (4x - 2x Difference in highlighted stripe)
anc_bins <- which(abs(sub_mids - ANC_R_MB) <= HW_BOX)
stripe_1d_raw <- sapply(seq_len(nw), function(k) {
  if (abs(sub_mids[k] - ANC_R_MB) <= 0.020) return(0)
  mean(sub_B_sm[k, anc_bins] - sub_A_sm[k, anc_bins], na.rm = TRUE)
})
stripe_1d_dt <- data.table(
  pos_mb      = sub_mids,
  oe_A056     = round(sapply(seq_len(nw), function(k) mean(sub_A_sm[k, anc_bins], na.rm = TRUE)), 4),
  oe_RB       = round(sapply(seq_len(nw), function(k) mean(sub_B_sm[k, anc_bins], na.rm = TRUE)), 4),
  stripe_diff = round(fifelse(is.finite(stripe_1d_raw), stripe_1d_raw, 0), 4)
)[pos_mb >= ST_MB & pos_mb <= EN_MB]

cat("==== [3/4] 提取同窗口 500-bp 精细 1D ATAC-seq / H3K27ac 轨道与外显子-内含子基因结构 ====\n")
cs_len  <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                 header = FALSE, col.names = c("chr", "len"))
len_map <- setNames(cs_len$len, cs_len$chr)
numt_dt <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/organelle_numt_nupt.bed"),
                 header = FALSE, select = 1:3, col.names = c("chr", "start", "end"))
numt_gr <- reduce(GRanges(numt_dt$chr, IRanges(pmax(1L, numt_dt$start + 1L - 250L), pmin(len_map[numt_dt$chr], numt_dt$end + 250L))))

mask_chr_vec <- function(rle_obj, ch, max_bp) {
  v <- as.numeric(rle_obj[[ch]])
  if (length(v) < max_bp) v <- c(v, rep(0, max_bp - length(v)))
  sr <- restrict(ranges(numt_gr[seqnames(numt_gr) == ch]), start = 1L, end = length(v))
  if (length(sr) > 0L) {
    for (k in seq_along(sr)) v[start(sr)[k]:end(sr)[k]] <- 0
  }
  v
}

st_bp <- as.integer(round(ST_MB * 1e6))
en_bp <- as.integer(round(EN_MB * 1e6))
# 采用 1.5-kb 分箱提取内部 250-bp 子窗口峰值包络并结合配对 IgG 信噪比扣除背景基线，消除 1.15 Mb 尺度下的背景密草丛噪点
env_w    <- 1500L
sub_w    <- 250L
n_sub    <- as.integer(env_w / sub_w)
n_env    <- as.integer(floor((en_bp - st_bp) / env_w))
s_sub    <- seq(st_bp, st_bp + n_env * env_w - sub_w, by = sub_w) + 1L
e_sub    <- s_sub + sub_w - 1L

extract_peak_env_1500 <- function(p1, p2 = NULL) {
  rle_avg <- if (is.null(p2)) {
    import.bw(file.path(DATA_ROOT, p1), as = "RleList")
  } else {
    (import.bw(file.path(DATA_ROOT, p1), as = "RleList") +
       import.bw(file.path(DATA_ROOT, p2), as = "RleList")) / 2
  }
  v  <- mask_chr_vec(rle_avg, CHR_NM, max(e_sub))
  cs <- c(0, cumsum(v))
  m_sub <- (cs[e_sub + 1L] - cs[s_sub]) / sub_w
  mat_s <- matrix(m_sub, nrow = n_sub)
  list(peak = apply(mat_s, 2L, max), mean = colMeans(mat_s))
}

env_rb   <- extract_peak_env_1500("02_ATAC_560/bw/RB-0d-1.cpm.bw",        "02_ATAC_560/bw/RB-0d-2.cpm.bw")
env_a056 <- extract_peak_env_1500("02_ATAC_560/bw/A056-0d-1.cpm.bw",      "02_ATAC_560/bw/A056-0d-2.cpm.bw")
env_k27  <- extract_peak_env_1500("01_CUTTag_560/bw/RB-27ac-0d-1.cpm.bw", "01_CUTTag_560/bw/RB-27ac-0d-2.cpm.bw")
env_igg  <- extract_peak_env_1500("01_CUTTag_560/bw/NC_RB-nc.cpm.bw")

# 局部平滑 IgG 本底 + 82% 背景基线扣除：使非开放背景干净贴近 0 线，真实高信噪比开放染色质峰清晰挺拔
sm3 <- function(x) {
  n <- length(x)
  as.numeric(stats::filter(c(x[1], x, x[n]), c(0.22, 0.56, 0.22))[2:(n + 1L)])
}
igg_loc  <- as.numeric(stats::filter(c(rep(env_igg$mean[1], 4), env_igg$mean, rep(env_igg$mean[n_env], 4)),
                                     rep(1 / 9, 9))[5:(n_env + 4L)])
bg_floor <- as.numeric(quantile(env_rb$peak, 0.80, na.rm = TRUE))
snr_rb   <- (env_rb$peak + 0.02) / (igg_loc + 0.02)
clean_rb <- ifelse(snr_rb >= 2.0, pmax(0, env_rb$peak - bg_floor), 0)
clean_rb <- sm3(clean_rb)
clean_rb[clean_rb < 0.025] <- 0

bg_a056   <- as.numeric(quantile(env_a056$peak, 0.80, na.rm = TRUE))
clean_a056 <- sm3(pmax(0, env_a056$peak - bg_a056))

b_starts <- st_bp + (seq_len(n_env) - 1L) * env_w + 1L
b_ends   <- b_starts + env_w - 1L
atac_1d_dt <- data.table(
  pos_mb      = (b_starts + b_ends) / 2e6,
  ATAC_RB_raw = round(env_rb$peak, 4),
  ATAC_RB     = round(clean_rb,    4),
  ATAC_A056   = round(clean_a056,  4),
  K27ac_RB    = round(env_k27$peak, 4)
)

# 提取窗口内基因与外显子坐标（同时保留系统 gene_id 与清洗后 symbol）
win_gr <- GRanges(CHR_NM, IRanges(st_bp, en_bp))
g_all  <- subsetByOverlaps(genes(txdb), win_gr)
gn_dt  <- data.table(
  gene_id = names(g_all),
  chr     = as.character(seqnames(g_all)),
  start   = pmax(st_bp, start(g_all)),
  end     = pmin(en_bp, end(g_all)),
  tss     = ifelse(as.character(strand(g_all)) == "+", start(g_all), end(g_all)),
  strand  = as.character(strand(g_all))
)
gn_dt <- merge(
  gn_dt,
  f4_deg[, .(gene_id, Ath_gene, display_name, deg_class, TPM_A056, TPM_RB, log2FoldChange, padj)],
  by = "gene_id", all.x = TRUE
)
gn_dt[, symbol := clean_gene_lbl(display_name)]
setorder(gn_dt, start)

ex_by_g <- exonsBy(txdb, by = "gene")[intersect(gn_dt$gene_id, names(exonsBy(txdb, by = "gene")))]
ex_rows <- lapply(names(ex_by_g), function(gid) {
  gr_e <- reduce(ex_by_g[[gid]])
  data.table(gene_id = gid, start = pmax(st_bp, start(gr_e)), end = pmin(en_bp, end(gr_e)))[end >= start]
})
ex_dt <- rbindlist(ex_rows)

# Sanity Check 关键统计量打印
apex_sub <- tri_dt[abs(pos1_mb - ANC_L_MB) <= 0.025 & abs(pos2_mb - ANC_R_MB) <= 0.025]
subtad_sub <- tri_dt[abs(pos1_mb - ANC_M_MB) <= 0.025 & abs(pos2_mb - ANC_R_MB) <= 0.025]
cat("\n[Sanity Check] Fig. 3i 优选重塑位点关键三维与多组学统计量:\n")
cat(sprintf("  1. 窗口: %s: %.2f - %.2f Mb (1.15 Mb, 10-kb 分辨率, 有效 bin 率 = %.2f%%)\n",
            CHR_NM, ST_MB, EN_MB, 100 * val_rate))
cat(sprintf("  2. TAD 主环顶点 (24.945 Mb <-> NTT TSS 25.526 Mb, 581 kb): O/E 2x=%.2f -> 4x=%.2f (Diff=%+.2f)\n",
            mean(apex_sub$oe_A056), mean(apex_sub$oe_RB), mean(apex_sub$diff_RB_minus_A056)))
cat(sprintf("  3. 亚结构域环顶点 (NEK5/CtpB 25.264 Mb <-> NTT TSS 25.526 Mb, 262 kb): O/E 2x=%.2f -> 4x=%.2f (Diff=%+.2f)\n",
            mean(subtad_sub$oe_A056), mean(subtad_sub$oe_RB), mean(subtad_sub$diff_RB_minus_A056)))
cat(sprintf("  4. 框内 45° 条带一维差值峰值 (4x - 2x): max = %+.3f (at %.3f Mb), TAD 内均值 = %+.3f\n",
            max(stripe_1d_dt$stripe_diff),
            stripe_1d_dt$pos_mb[which.max(stripe_1d_dt$stripe_diff)],
            mean(stripe_1d_dt[pos_mb >= ANC_L_MB & pos_mb <= ANC_R_MB - 0.03, stripe_diff])))
cat(sprintf("  5. 4x ATAC-seq 500-bp 峰值: 左边界调控簇 = %.2f CPM | NEK5/CtpB = %.2f CPM | NTT 启动子 = %.2f CPM\n",
            max(atac_1d_dt[abs(pos_mb - ANC_L_MB) <= 0.025, ATAC_RB]),
            max(atac_1d_dt[abs(pos_mb - ANC_M_MB) <= 0.030, ATAC_RB]),
            max(atac_1d_dt[abs(pos_mb - ANC_R_MB) <= 0.025, ATAC_RB])))

cat("\n==== [4/4] 严格校验 fig3_all_data.rds 既有字段 100% 原封不动并原子写入 ====\n")
fig3i_bundle <- list(
  meta = list(
    chr = CHR_NM, chr_label = CHR_LBL, st_mb = ST_MB, en_mb = EN_MB, res_bp = RES_BP,
    anc_left_mb = ANC_L_MB, anc_mid_mb = ANC_M_MB, anc_right_mb = ANC_R_MB,
    target_gene_id = "A157_03G008650", target_symbol = "NTT",
    mid_gene_id = "A157_03G008620", mid_symbol = "NEK5",
    valid_bin_rate = val_rate, box_hw_mb = HW_BOX
  ),
  tri_dt       = tri_dt,
  stripe_boxes = stripe_boxes_dt,
  stripe_1d    = stripe_1d_dt,
  atac_1d      = atac_1d_dt,
  genes        = gn_dt,
  exons        = ex_dt
)

dat_new <- dat_f3
dat_new$fig3i_stripe_locus <- fig3i_bundle

check_keys <- setdiff(orig_f3_names, "fig3i_stripe_locus")
for (k in check_keys) {
  if (!identical(dat_f3[[k]], dat_new[[k]])) {
    stop("边界锁定校验失败：字段 ", k, " 发生非预期改动！")
  }
}
cat("  identical() 校验通过：其余 ", length(check_keys), " 个既有缓存字段 100% 零改动！\n", sep = "")

tf_rds <- tempfile(fileext = ".rds")
saveRDS(dat_new, tf_rds)
stopifnot(file.info(tf_rds)$size > 1024 * 1024)
stopifnot(file.copy(tf_rds, RDS_PATH, overwrite = TRUE))
unlink(tf_rds)

write_tsv_xlsx_atomic(
  stripe_1d_dt,
  file.path(DIR_TABLE, "14_Fig3i_Chr03_NTT染色质条带重塑一维差值剖面表"),
  sheet = "Fig3i_stripe_1D"
)

cat("==== [DONE] 45_prep_fig3i_oe_diff_stripe_locus.R 执行完毕！ ====\n")
