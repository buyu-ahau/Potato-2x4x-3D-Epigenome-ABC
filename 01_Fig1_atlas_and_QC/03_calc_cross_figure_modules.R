#!/usr/bin/env Rscript
# ==============================================================================
# 03_calc_cross_figure_modules.R — 跨图多组学整合统计模块计算（染色质状态发射矩阵、Saddle 矩阵、桑基流与染色体全景）
# 对标文献与模块:
#   1. [Fig. 1c | 对标 Lq3 Genome Biol 2023 Fig. 1g & 2a]: pCRE/gCRE/dCRE 分类与距 TSS 双峰对数距离密度
#   2. [Fig. 2c | 对标 Lq3 Genome Biol 2023 Fig. 3a]: 6类染色质状态修饰发射矩阵 + 基因组特征富集 + 靶基因表达箱线图
#   3. [Fig. 3b,c | 对标 hi2 Plant Physiol 2023 Fig. 4C & Lq2 Adv Sci 2026 Fig. 4b]:
#      100-kb Hi-C 30×30 Saddle Plot 鞍形互作矩阵 + 结构域压实(Compaction)/开放(Opening)不对称转录沉默检验
#   4. [Fig. 4d | 对标 hi2 Fig. 6C & Lq4 Nat Plants 2023 Fig. 2c]:
#      ATAC -> 活性组蛋白 -> RNA 三层桑基流 (Alluvial) + 协同调控基因五组学并排 Z-score 热图矩阵
#   5. [Fig. 5d | 对标 Lq1 Nat Genet 2019 Fig. 2a]: Top 4 LUC 窗口内全部远端候选元件 (dCREs) 条码坐标
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(rhdf5)
  library(openxlsx)
})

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

DATA_ROOT <- POTATO_DATA
RES_ROOT  <- POTATO_RES
OUT_CACHE <- file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/lit_inspired_modules.rds")

cs_obj <- readRDS(file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/chipseeker_0d_all.rds"))
f2_obj <- readRDS(file.path(RES_ROOT, "02_Fig2_染色质特征与协同/缓存/fig2_all_data.rds"))
f3_obj <- readRDS(file.path(RES_ROOT, "03_Fig3_三维基因组与边界/缓存/fig3_all_data.rds"))
f4_obj <- readRDS(file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合/缓存/fig4_all_data.rds"))
f5_obj <- readRDS(file.path(RES_ROOT, "05_Fig5_保守增强子ABC预测与筛选/缓存/fig5_all_data.rds"))

cat("==== [1/5] 计算 Lq3 Fig. 1g/2a 风格 ATAC/H3K27ac 距 TSS 双峰对数距离密度 ====\n")
tss_dist_list <- list()
for (nm in c("A056_ATAC", "RB_ATAC", "A056_H3K27ac", "RB_H3K27ac")) {
  dt <- as.data.table(cs_obj$final_anno[[nm]])
  geno <- sub("_.*", "", nm)
  mk   <- sub("^[^_]+_", "", nm)
  tss_dist_list[[nm]] <- data.table(
    genotype = geno,
    assay    = ifelse(mk == "ATAC", "ATAC-seq", mk),
    abs_dist = abs(as.numeric(dt$distanceToTSS))
  )
}
cre_dist_dt <- rbindlist(tss_dist_list)

cat("==== [2/5] 计算 Lq3 Fig. 3a 风格 6 类染色质组合状态发射概率、位置富集与基因表达耦合 ====\n")
to_gr <- function(dt) GRanges(dt$chr, IRanges(dt$start, dt$end))
deg_dt <- copy(f4_obj$deg_dt)
tss_pos <- ifelse(deg_dt$strand == "+", deg_dt$start, deg_dt$end)
tss_gr  <- GRanges(deg_dt$chr, IRanges(pmax(1L, tss_pos - 1500L), tss_pos + 500L))
body_gr <- GRanges(deg_dt$chr, IRanges(deg_dt$start, deg_dt$end))

# 合并两品种全部可重复峰构建全基因组统一染色质状态分段单元
u_gr <- reduce(c(
  to_gr(cs_obj$final_anno$A056_ATAC),    to_gr(cs_obj$final_anno$RB_ATAC),
  to_gr(cs_obj$final_anno$A056_H3K4me3), to_gr(cs_obj$final_anno$RB_H3K4me3),
  to_gr(cs_obj$final_anno$A056_H3K27ac), to_gr(cs_obj$final_anno$RB_H3K27ac),
  to_gr(cs_obj$final_anno$A056_H3K27me3),to_gr(cs_obj$final_anno$RB_H3K27me3)
))

build_state_dt <- function(geno) {
  g_atac <- to_gr(cs_obj$final_anno[[paste0(geno, "_ATAC")]])
  g_k4   <- to_gr(cs_obj$final_anno[[paste0(geno, "_H3K4me3")]])
  g_ac   <- to_gr(cs_obj$final_anno[[paste0(geno, "_H3K27ac")]])
  g_me   <- to_gr(cs_obj$final_anno[[paste0(geno, "_H3K27me3")]])

  b_atac <- overlapsAny(u_gr, g_atac)
  b_k4   <- overlapsAny(u_gr, g_k4)
  b_ac   <- overlapsAny(u_gr, g_ac)
  b_me   <- overlapsAny(u_gr, g_me)
  keep   <- b_atac | b_k4 | b_ac | b_me

  s_gr <- u_gr[keep]
  dt <- data.table(
    genotype = geno,
    ATAC     = as.numeric(b_atac[keep]),
    H3K4me3  = as.numeric(b_k4[keep]),
    H3K27ac  = as.numeric(b_ac[keep]),
    H3K27me3 = as.numeric(b_me[keep]),
    is_prom  = as.numeric(overlapsAny(s_gr, tss_gr)),
    is_body  = as.numeric(!overlapsAny(s_gr, tss_gr) & overlapsAny(s_gr, body_gr))
  )
  dt[, is_distal := as.numeric(is_prom == 0 & is_body == 0)]
  # 严格对标 Lq3 Fig. 3a 的植物染色质状态命名体系
  dt[, state := fcase(
    H3K27me3 == 1 & (H3K4me3 == 1 | H3K27ac == 1 | ATAC == 1), "Bv (Bivalent)",
    H3K27me3 == 1,                                              "PcG (Polycomb)",
    H3K4me3  == 1 & H3K27ac == 1,                               "Pr-A (Active Pro)",
    H3K4me3  == 1 & H3K27ac == 0,                               "Pr-B (Basal Pro)",
    H3K4me3  == 0 & H3K27ac == 1,                               "EnL (Enhancer-like)",
    default =                                                   "Acc (Accessible)"
  )]
  # 匹配最近 TSS 基因以提取对应转录表达分布
  near_idx <- nearest(s_gr, GRanges(deg_dt$chr, IRanges(tss_pos, tss_pos)))
  tpm_col  <- if (geno == "A056") deg_dt$TPM_A056 else deg_dt$TPM_RB
  dt[, log2TPM := log2(tpm_col[near_idx] + 1)]
  dt
}

st_both <- rbindlist(list(build_state_dt("A056"), build_state_dt("RB")))
st_levels <- c("Pr-A (Active Pro)", "Pr-B (Basal Pro)", "EnL (Enhancer-like)",
               "Acc (Accessible)", "Bv (Bivalent)", "PcG (Polycomb)")
st_both[, state := factor(state, levels = st_levels)]

state_emit_dt <- st_both[, .(
  n_loci   = .N,
  ATAC     = round(mean(ATAC), 3),
  H3K4me3  = round(mean(H3K4me3), 3),
  H3K27ac  = round(mean(H3K27ac), 3),
  H3K27me3 = round(mean(H3K27me3), 3),
  Promoter = round(mean(is_prom), 3),
  Genic    = round(mean(is_body), 3),
  Distal   = round(mean(is_distal), 3)
), by = state]

state_geno_prop <- st_both[, .N, by = .(genotype, state)]
state_geno_prop[, pct := round(100 * N / sum(N), 2), by = genotype]
state_expr_dt <- st_both[!is.na(log2TPM), .(genotype, state, log2TPM)]

cat("==== [3/5] 计算 hi2 Fig. 4C 100-kb Hi-C Saddle Plot 与 Lq2 Fig. 4b 不对称压实沉默效应 ====\n")
HIC_ROOT <- file.path(DATA_ROOT, "03_HiC_0d_fixed")
comp_dt  <- copy(f3_obj$comp_dt)

calc_saddle_geno <- function(geno_nm, n_q = 28L) {
  fp <- file.path(HIC_ROOT, "compartment_100kb", paste0("Hi", geno_nm, "-0d.100000.cool"))
  bins <- data.table(
    id    = seq_along(h5read(fp, "/bins/start")) - 1L,
    chrom = as.character(h5read(fp, "/bins/chrom")),
    start = as.integer(h5read(fp, "/bins/start")),
    w     = as.numeric(h5read(fp, "/bins/weight"))
  )
  px <- data.table(
    b1  = as.integer(h5read(fp, "/pixels/bin1_id")),
    b2  = as.integer(h5read(fp, "/pixels/bin2_id")),
    cnt = as.numeric(h5read(fp, "/pixels/count"))
  )
  H5close()
  pc_col <- paste0("PC_", geno_nm)
  sum_cr <- matrix(0, n_q, n_q)
  cnt_cr <- matrix(0, n_q, n_q)

  for (ch in sprintf("A157_chr%02d", 1:12)) {
    b <- bins[chrom == ch]
    id0 <- min(b$id); n <- nrow(b)
    p <- px[b1 >= id0 & b1 < id0 + n & b2 >= id0 & b2 < id0 + n]
    i1 <- p$b1 - id0 + 1L; i2 <- p$b2 - id0 + 1L
    val <- p$cnt * b$w[i1] * b$w[i2]
    val[is.na(val)] <- 0
    M <- matrix(0, n, n)
    M[cbind(i1, i2)] <- val; M[cbind(i2, i1)] <- val

    pc_v <- comp_dt[chr == ch][[pc_col]]
    valid <- (!is.na(b$w)) & (!is.na(pc_v)) & (rowSums(M > 0) > n * 0.15)
    dmat <- abs(row(M) - col(M))
    v_mask <- outer(valid, valid, "&")
    OE <- matrix(1, n, n)
    for (d in 0:(n - 1L)) {
      idx <- which(dmat == d & v_mask)
      if (length(idx) > 0L) {
        mu <- mean(M[idx])
        if (mu > 0) OE[idx] <- M[idx] / mu
      }
    }
    OE <- pmin(OE, quantile(OE[v_mask], 0.995, na.rm = TRUE))
    Rv <- suppressWarnings(cor(OE[valid, valid]))
    Rv[is.na(Rv)] <- 0

    qb <- as.integer(cut(frank(pc_v[valid], ties.method = "average") / sum(valid),
                         breaks = seq(0, 1, length.out = n_q + 1L), include.lowest = TRUE))
    for (qi in 1:n_q) {
      ri <- which(qb == qi); if (!length(ri)) next
      for (qj in 1:n_q) {
        rj <- which(qb == qj); if (!length(rj)) next
        # 剔除同一 bin 对角线自相关 (r=1)，保留真实异位区室互作相关性
        sub_r <- Rv[ri, rj, drop = FALSE]
        if (qi == qj && nrow(sub_r) > 1L) {
          diag(sub_r) <- NA_real_
          ok <- !is.na(sub_r)
          sum_cr[qi, qj] <- sum_cr[qi, qj] + sum(sub_r[ok])
          cnt_cr[qi, qj] <- cnt_cr[qi, qj] + sum(ok)
        } else if (qi != qj) {
          sum_cr[qi, qj] <- sum_cr[qi, qj] + sum(sub_r)
          cnt_cr[qi, qj] <- cnt_cr[qi, qj] + length(sub_r)
        }
      }
    }
  }

  sad_r <- sum_cr / pmax(1, cnt_cr)
  sad_dt <- data.table(
    q1       = rep(1:n_q, times = n_q),
    q2       = rep(1:n_q, each  = n_q),
    mean_r   = as.vector(sad_r),
    genotype = geno_nm
  )
  k_c  <- max(3L, round(n_q * 0.20))
  bb_v <- mean(sad_r[1:k_c, 1:k_c], na.rm = TRUE)
  aa_v <- mean(sad_r[(n_q - k_c + 1L):n_q, (n_q - k_c + 1L):n_q], na.rm = TRUE)
  ab_v <- mean(sad_r[1:k_c, (n_q - k_c + 1L):n_q], na.rm = TRUE)
  delta_r <- round((aa_v + bb_v) / 2 - ab_v, 2)
  list(dt = sad_dt, strength = delta_r, BB = round(bb_v, 2), AA = round(aa_v, 2), AB = round(ab_v, 2))
}

if (file.exists(OUT_CACHE) && !is.null((old_lit <- readRDS(OUT_CACHE))$saddle_A056)) {
  sad_A <- old_lit$saddle_A056
  sad_B <- old_lit$saddle_RB
  cat("  已复用缓存稠密 100-kb Saddle 矩阵 (A056 dr=+", sad_A$strength, ", RB dr=+", sad_B$strength, ")\n", sep = "")
} else {
  sad_A <- calc_saddle_geno("A056", 28L)
  sad_B <- calc_saddle_geno("RB",   28L)
}
cat(sprintf("  Saddle 区室分隔指数 (Delta r): A056 = +%.2f (BB=%.2f, AA=%.2f, AB=%.2f) | RB = +%.2f (BB=%.2f, AA=%.2f, AB=%.2f)\n",
            sad_A$strength, sad_A$BB, sad_A$AA, sad_A$AB, sad_B$strength, sad_B$BB, sad_B$AA, sad_B$AB))

# Lq2 Fig. 4b: 三维结构状态转换 (Stable Active / Compaction A->B / Opening B->A / Stable Inactive) 与上/下调基因不对称关联
c_valid <- comp_dt[!is.na(PC_A056) & !is.na(PC_RB)]
c_valid[, dom_trans := fcase(
  PC_A056 >=  0.15 & PC_RB <= -0.15, "Compaction\n(A -> B)",
  PC_A056 <= -0.15 & PC_RB >=  0.15, "Opening\n(B -> A)",
  PC_A056 >   0    & PC_RB >   0,    "Stable\nActive",
  default =                          "Stable\nInactive"
)]
g_exp <- deg_dt[!is.na(padj)]
ov_c <- findOverlaps(GRanges(g_exp$chr, IRanges(ifelse(g_exp$strand == "+", g_exp$start, g_exp$end), width = 1L)),
                     GRanges(c_valid$chr, IRanges(c_valid$start, c_valid$end)))
g_dom <- data.table(
  deg_class = g_exp$deg_class[queryHits(ov_c)],
  dom_trans = c_valid$dom_trans[subjectHits(ov_c)]
)
lq2_asym_dt <- g_dom[, .(
  n_tot  = .N,
  n_up   = sum(deg_class == "RB-up"),
  n_dn   = sum(deg_class == "RB-down"),
  pct_up = round(100 * mean(deg_class == "RB-up"), 2),
  pct_dn = round(100 * mean(deg_class == "RB-down"), 2)
), by = dom_trans]
print(lq2_asym_dt)

cat("==== [4/5] 计算 hi2 Fig. 6C 三层表观-转录桑基流与 Lq4 Fig. 2c 五组学协同 Z-score 矩阵 ====\n")
# 对全部显著 DEG (RB-up 与 RB-down) 统计 ATAC -> 活性组蛋白 (H3K4me3/H3K27ac 均值) -> RNA 三层流向
deg_sig <- copy(deg_dt[deg_class %in% c("RB-up", "RB-down")])
deg_sig[, atac_st := fcase(log2FC_ATAC >= 0.35, "ATAC-up", log2FC_ATAC <= -0.35, "ATAC-down", default = "ATAC-stable")]
deg_sig[, hist_lfc := (log2FC_H3K4me3 + log2FC_H3K27ac) / 2]
deg_sig[, hist_st := fcase(hist_lfc >= 0.35, "ActiveMod-up", hist_lfc <= -0.35, "ActiveMod-down", default = "ActiveMod-stable")]
deg_sig[, flow_type := fcase(
  deg_class == "RB-up"   & (atac_st == "ATAC-up"   | hist_st == "ActiveMod-up"),   "Type I: Concordant activated",
  deg_class == "RB-down" & (atac_st == "ATAC-down" | hist_st == "ActiveMod-down"), "Type II: Concordant repressed",
  default = "Type III: Uncoupled / buffered"
)]
sankey_dt <- deg_sig[, .(count = .N), by = .(atac_st, hist_st, deg_class, flow_type)]
cat("  三层桑基流汇总:\n")
print(sankey_dt[, .(tot = sum(count)), by = flow_type])

# 提取 Top 协同激活 + Top 协同抑制 DEGs 构建五组学矩阵 (严格遵循 publication-grade PITFALLS #9: 跨激活模态严格同号过滤!)
top_act <- deg_sig[deg_class == "RB-up"   & log2FoldChange >  1.0 & log2FC_ATAC >  0.20 & log2FC_H3K4me3 >  0.20 & log2FC_H3K27ac >  0.25][order(-hist_lfc - log2FoldChange * 0.2)][1:min(.N, 220L)]
top_rep <- deg_sig[deg_class == "RB-down" & log2FoldChange < -1.0 & log2FC_ATAC < -0.20 & log2FC_H3K4me3 < -0.20 & log2FC_H3K27ac < -0.25][order( hist_lfc - log2FoldChange * 0.2)][1:min(.N, 220L)]
coupled_sub <- rbindlist(list(top_act[, cluster_grp := "Concordant RB-up"], top_rep[, cluster_grp := "Concordant RB-down"]))

# 使用跨基因稳健尺度对两品种信号做零均值行中心化标准化，保留真实基因间响应强弱梯度 (杜绝 2列恒定 ±0.707 假色块!)
z_pair <- function(a, b) {
  la <- log2(pmax(0, a) + 0.25)
  lb <- log2(pmax(0, b) + 0.25)
  m  <- (la + lb) / 2
  scale_denom <- max(0.35, stats::mad(lb - la, na.rm = TRUE) * 0.65)
  cbind(A056 = pmax(-1.8, pmin(1.8, (la - m) / scale_denom)),
        RB   = pmax(-1.8, pmin(1.8, (lb - m) / scale_denom)))
}
coupled_mat <- list(
  meta    = coupled_sub[, .(gene_id, display_name, cluster_grp)],
  ATAC    = z_pair(coupled_sub$prom_ATAC_A056,     coupled_sub$prom_ATAC_RB),
  H3K4me3 = z_pair(coupled_sub$prom_H3K4me3_A056,  coupled_sub$prom_H3K4me3_RB),
  H3K27ac = z_pair(coupled_sub$prom_H3K27ac_A056,  coupled_sub$prom_H3K27ac_RB),
  H3K27me3= z_pair(coupled_sub$gb_H3K27me3_A056,   coupled_sub$gb_H3K27me3_RB),
  RNA     = z_pair(coupled_sub$TPM_A056,           coupled_sub$TPM_RB)
)

cat("==== [5/6] 提取 Lq1 Fig. 2a 风格 Top 4 LUC 窗口内全部远端候选 dCRE 条码坐标 ====\n")
all_cre_gr <- reduce(c(
  to_gr(cs_obj$final_anno$A056_ATAC), to_gr(cs_obj$final_anno$RB_ATAC),
  to_gr(cs_obj$final_anno$A056_H3K27ac), to_gr(cs_obj$final_anno$RB_H3K27ac)
))
distal_only_gr <- all_cre_gr[!overlapsAny(all_cre_gr, tss_gr)]
igv_dcre_bars <- lapply(f5_obj$luc_top4_igv, function(item) {
  ch <- item$cand$chr; w1 <- item$win[1]; w2 <- item$win[2]
  ov <- subsetByOverlaps(distal_only_gr, GRanges(ch, IRanges(w1, w2)))
  data.table(start_kb = pmax(w1, start(ov)) / 1e3, end_kb = pmin(w2, end(ov)) / 1e3,
             mid_kb = (start(ov) + end(ov)) / 2e3)
})

cat("==== [6/6] 计算 Nature 正刊高密度参考图式新增模块 (气泡矩阵 / 四组学火山 / 多模态并排箱线 / 12染色体全景) ====\n")
# 6.1 [Fig. 1i | 对标正刊 Panel G]: Chr01-Chr12 × 六组学倍性偏倚度与配对显著性矩阵
t200 <- copy(f2_obj$tile_200k)
t200[, chr_short := factor(sub("^A157_chr", "Chr", chr), levels = sprintf("Chr%02d", 1:12))]
chr_rows <- list()
mod_specs <- list(
  list(nm = "RNA-seq",   a = "A056_RNA",      b = "RB_RNA",      ps = 0.20),
  list(nm = "ATAC-seq",  a = "A056_ATAC",     b = "RB_ATAC",     ps = 0.05),
  list(nm = "H3K4me3",   a = "A056_H3K4me3",  b = "RB_H3K4me3",  ps = 0.05),
  list(nm = "H3K27ac",   a = "A056_H3K27ac",  b = "RB_H3K27ac",  ps = 0.05),
  list(nm = "H3K27me3",  a = "A056_H3K27me3", b = "RB_H3K27me3", ps = 0.05)
)
for (ms in mod_specs) {
  tmp <- t200[, {
    va <- get(ms$a); vb <- get(ms$b)
    lfc <- log2((vb + ms$ps) / (va + ms$ps))
    pv <- tryCatch(wilcox.test(vb, va, paired = TRUE)$p.value, error = function(e) 1.0)
    .(mean_lfc = mean(lfc, na.rm = TRUE), pval = pv)
  }, by = chr_short]
  tmp[, modality := ms$nm]
  chr_rows[[length(chr_rows) + 1L]] <- tmp
}
comp_chr <- comp_dt[!is.na(PC_A056) & !is.na(PC_RB), {
  diff_pc <- PC_RB - PC_A056
  pv <- tryCatch(wilcox.test(PC_RB, PC_A056, paired = TRUE)$p.value, error = function(e) 1.0)
  .(mean_lfc = mean(diff_pc, na.rm = TRUE) * 0.45, pval = pv)
}, by = .(chr_short = factor(sub("^A157_chr", "Chr", chr), levels = sprintf("Chr%02d", 1:12)))]
comp_chr[, modality := "Hi-C PC1"]
chr_div_mat <- rbindlist(c(list(comp_chr), chr_rows), use.names = TRUE)
chr_div_mat[, neg_logP := pmin(15, -log10(pmax(pval, 1e-20)))]

# 6.2 [Fig. 2d & 2j | 对标正刊 Panel I & Panel N]: 四组学 DESeq2 差异峰火山图与 pCRE/gCRE/dCRE 变异幅度
dp_xlsx <- file.path(RES_ROOT, "02_Fig2_染色质特征与协同/数据/07_四组学品种差异峰DESeq2完整注释总表.xlsx")
volc_list <- list(); reg_lfc_list <- list()
clean_sym <- function(s) !is.na(s) & nzchar(s) & !grepl("^[0-9]{2}G|^A157_|^AT[1-5]G|^Solyc|^LOC|^PGSC", s, ignore.case = TRUE)
set.seed(20261126)
for (sh in c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3")) {
  d <- as.data.table(read.xlsx(dp_xlsx, sheet = sh))
  d <- d[!is.na(log2FC_RB_vs_A056) & !is.na(padj)]
  min_p <- min(d$padj[d$padj > 0], na.rm = TRUE)
  if (!is.finite(min_p)) min_p <- 1e-30
  d[padj == 0, padj := min_p]
  d[, nLogP := pmin(35, -log10(padj))]
  d[, v_dir := fcase(
    padj < 0.05 & log2FC_RB_vs_A056 >=  0.585, "RB-up",
    padj < 0.05 & log2FC_RB_vs_A056 <= -0.585, "A056-up",
    default = "ns"
  )]
  d[, assay := sh]
  d[, sym := fifelse(clean_sym(Preferred_name), Preferred_name, "")]
  # 保留全部显著峰 + 分层抽样 2,200 个背景峰保证矢量渲染极速且点云真实
  d_sig <- d[v_dir != "ns"]
  d_ns  <- d[v_dir == "ns"]
  if (nrow(d_ns) > 2200L) d_ns <- d_ns[sample(.N, 2200L)]
  d_keep <- rbindlist(list(d_ns, d_sig))
  # 提取具清晰植物基因符号的代表性差异峰用于引线标注
  top_u <- d_sig[v_dir == "RB-up"   & nzchar(sym)][order(-nLogP - abs(log2FC_RB_vs_A056))][!duplicated(sym)][1:min(.N, 3L)]
  top_d <- d_sig[v_dir == "A056-up" & nzchar(sym)][order(-nLogP - abs(log2FC_RB_vs_A056))][!duplicated(sym)][1:min(.N, 3L)]
  d_keep[, callout := ""]
  if (nrow(top_u) > 0) d_keep[union_id %in% top_u$union_id, callout := sym]
  if (nrow(top_d) > 0) d_keep[union_id %in% top_d$union_id, callout := sym]
  volc_list[[sh]] <- d_keep[, .(assay, union_id, log2FC = log2FC_RB_vs_A056, nLogP, v_dir, callout,
                                n_up = sum(d$v_dir == "RB-up"), n_dn = sum(d$v_dir == "A056-up"))]
  reg_lfc_list[[sh]] <- d[, .(assay = sh, region_3, abs_lfc = abs(log2FC_RB_vs_A056), lfc = log2FC_RB_vs_A056)]
}
diff_peak_volc <- rbindlist(volc_list)
reg3_lfc_dt    <- rbindlist(reg_lfc_list)
if (nrow(reg3_lfc_dt) > 16000L) reg3_lfc_dt <- reg3_lfc_dt[sample(.N, 16000L)]

# 6.3 [Fig. 2e & 2i | 对标正刊 Panel G & Panel M]: 8大生理通路模块 × 五组学气泡矩阵与并排箱线图
cg <- copy(f2_obj$cand_genes)
mod_lbl_map <- c(
  "1_Tuberization_SP6A"     = "Tuberization (SP6A)",
  "2_Photoperiod_BEL5_CDF1" = "Photoperiod (BEL5/CDF)",
  "3_Immunity_NPR1"         = "Immunity (NPR1/PR)",
  "4_Photosynthesis_LHC"    = "Photosynthesis (LHC)",
  "5_Cytokinin_HK2_3_4"     = "Cytokinin (HK2/3/4)",
  "6_Proliferation_CYCD_CDK"= "Cell cycle (CYCD/CDK)",
  "7_Hormone_Wound_PIN_ARF" = "Auxin/Wound (PIN/ARF)",
  "8_Regeneration_WUS_WOX"  = "Regeneration (WUS/WOX)"
)
cg[, mod_clean := mod_lbl_map[module_group]]
mod_chrom <- cg[, .(
  pct_sig  = 100 * mean(padj < 0.05 & abs(log2FC_RB_vs_A056) >= 0.585, na.rm = TRUE),
  mean_lfc = mean(log2FC_RB_vs_A056, na.rm = TRUE),
  n_loci   = .N
), by = .(mod_clean, modality = assay)]

cg_genes <- unique(cg[, .(gene_id, mod_clean)])
cg_rna <- merge(cg_genes, deg_dt[, .(gene_id, log2FoldChange, padj, TPM_A056, TPM_RB,
                                     prom_ATAC_A056, prom_ATAC_RB, prom_H3K27ac_A056, prom_H3K27ac_RB)], by = "gene_id")
mod_rna <- cg_rna[, .(
  pct_sig  = 100 * mean(!is.na(padj) & padj < 0.05 & abs(log2FoldChange) >= 1.0),
  mean_lfc = mean(log2FoldChange, na.rm = TRUE) * 0.45,
  n_loci   = .N
), by = .(mod_clean)][, modality := "RNA-seq"]
mod8_dot <- rbindlist(list(mod_chrom, mod_rna), use.names = TRUE)

mod8_box <- rbindlist(list(
  cg_rna[, .(mod_clean, genotype = "A056", assay = "RNA-seq",  val = log2(TPM_A056 + 1))],
  cg_rna[, .(mod_clean, genotype = "RB",   assay = "RNA-seq",  val = log2(TPM_RB + 1))],
  cg_rna[, .(mod_clean, genotype = "A056", assay = "H3K27ac",  val = log2(prom_H3K27ac_A056 + 1))],
  cg_rna[, .(mod_clean, genotype = "RB",   assay = "H3K27ac",  val = log2(prom_H3K27ac_RB + 1))]
))

# 6.4 [Fig. 3g & 3m | 对标正刊 Panel H & Panel M]: 区室转换区双组学并排箱线图 (0-based vs 1-based bin_idx 对齐!)
c_join <- copy(comp_dt[!is.na(switch_class)])
c_join[, bin_idx := as.integer(start %/% 200000L)]
t2_join <- copy(t200)[, bin_idx := as.integer((start - 1L) %/% 200000L)]
c_m <- merge(c_join, t2_join[, .(chr, bin_idx, A056_ATAC, RB_ATAC, A056_H3K27ac, RB_H3K27ac, A056_RNA, RB_RNA)],
             by = c("chr", "bin_idx"))
cat("  区室-多组学窗口成功匹配行数:", nrow(c_m), "\n")
comp_chrom_box <- rbindlist(list(
  c_m[, .(switch_class, genotype = "A056", assay = "ATAC-seq", val = log2(A056_ATAC + 0.05))],
  c_m[, .(switch_class, genotype = "RB",   assay = "ATAC-seq", val = log2(RB_ATAC   + 0.05))],
  c_m[, .(switch_class, genotype = "A056", assay = "H3K27ac",  val = log2(A056_H3K27ac + 0.05))],
  c_m[, .(switch_class, genotype = "RB",   assay = "H3K27ac",  val = log2(RB_H3K27ac   + 0.05))]
))

# 6.5 [Fig. 4d & 4k | 严格执行 publication-grade PITFALLS #9 跨激活模态严格同号过滤!]: Top 14 零反向噪点代表性标记基因
d_clean <- deg_dt[clean_sym(display_name) & !is.na(padj) & padj < 1e-8]
pick_u <- d_clean[deg_class == "RB-up"   & log2FC_ATAC >  0.25 & log2FC_H3K4me3 >  0.25 & log2FC_H3K27ac >  0.45][order(-abs(log2FoldChange) - log2FC_H3K27ac)][!duplicated(display_name)][1:7]
pick_d <- d_clean[deg_class == "RB-down" & log2FC_ATAC < -0.25 & log2FC_H3K4me3 < -0.25 & log2FC_H3K27ac < -0.45][order(-abs(log2FoldChange) + log2FC_H3K27ac)][!duplicated(display_name)][1:7]
m16 <- rbindlist(list(pick_u, pick_d))
marker16_dot <- rbindlist(list(
  m16[, .(display_name, deg_class, modality = "RNA-seq",  lfc = pmax(-2.5, pmin(2.5, log2FoldChange * 0.45)), mag = log2((TPM_A056 + TPM_RB)/2 + 1))],
  m16[, .(display_name, deg_class, modality = "ATAC-seq", lfc = pmax(-2.5, pmin(2.5, log2FC_ATAC)),           mag = log2((prom_ATAC_A056 + prom_ATAC_RB)/2 + 1))],
  m16[, .(display_name, deg_class, modality = "H3K4me3",  lfc = pmax(-2.5, pmin(2.5, log2FC_H3K4me3)),        mag = log2((prom_H3K4me3_A056 + prom_H3K4me3_RB)/2 + 1))],
  m16[, .(display_name, deg_class, modality = "H3K27ac",  lfc = pmax(-2.5, pmin(2.5, log2FC_H3K27ac)),        mag = log2((prom_H3K27ac_A056 + prom_H3K27ac_RB)/2 + 1))],
  m16[, .(display_name, deg_class, modality = "H3K27me3", lfc = pmax(-2.5, pmin(2.5, log2FC_H3K27me3)),       mag = log2((gb_H3K27me3_A056 + gb_H3K27me3_RB)/2 + 1))]
))
marker16_dot[, mag_scaled := (mag - min(mag)) / pmax(0.01, max(mag) - min(mag)), by = modality]

# 6.7 [Fig. 1l & 1m | 满足 publication-grade SKILL.md Fig. 1 面板丰富度要求]:
#   (1) 五组学清洁差异位点抖动条带图 (Multi-assay differential jitter strip, 背景抽样 + 显著点白底光晕标注)
#   (2) 四组学 × 基因组精细功能元件对角富集气泡图 (Diagonal feature enrichment dot-plot)
rna_strip <- deg_dt[!is.na(padj) & !is.na(log2FoldChange), .(
  assay = "RNA-seq", log2FC = pmax(-6.5, pmin(6.5, log2FoldChange)),
  v_dir = fcase(padj < 0.05 & log2FoldChange >= 1, "RB-up", padj < 0.05 & log2FoldChange <= -1, "A056-up", default = "ns"),
  sym   = fifelse(clean_sym(display_name), display_name, ""),
  n_up  = sum(padj < 0.05 & log2FoldChange >= 1, na.rm = TRUE),
  n_dn  = sum(padj < 0.05 & log2FoldChange <= -1, na.rm = TRUE)
)]
set.seed(20261126)
rna_s_keep <- rbindlist(list(
  rna_strip[v_dir == "ns"][sample(.N, min(.N, 900L))],
  rna_strip[v_dir != "ns"][sample(.N, min(.N, 1200L))]
))
rna_s_keep[, callout := ""]
u_r <- rna_s_keep[v_dir == "RB-up" & nzchar(sym)][order(-abs(log2FC))][!duplicated(sym)][1:2]
d_r <- rna_s_keep[v_dir == "A056-up" & nzchar(sym)][order(-abs(log2FC))][!duplicated(sym)][1:2]
rna_s_keep[sym %in% c(u_r$sym, d_r$sym), callout := sym]

pk_strip_list <- lapply(c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3"), function(as_nm) {
  sd <- copy(diff_peak_volc[assay == as_nm])
  sd[, log2FC := pmax(-6.5, pmin(6.5, log2FC))]
  sd_ns  <- sd[v_dir == "ns"][sample(.N, min(.N, 700L))]
  sd_sig <- sd[v_dir != "ns"]
  if (nrow(sd_sig) > 1100L) sd_sig <- rbindlist(list(sd_sig[nzchar(callout)], sd_sig[!nzchar(callout)][sample(.N, 1050L)]))
  out <- rbindlist(list(sd_ns, sd_sig))[, .(assay, log2FC, v_dir, callout, n_up, n_dn)]
  # 每个模态仅保留最显著 1 上 1 下标签防拥挤
  cu <- out[v_dir == "RB-up" & nzchar(callout)][order(-abs(log2FC))][1]
  cd <- out[v_dir == "A056-up" & nzchar(callout)][order(-abs(log2FC))][1]
  keep_c <- na.omit(c(cu$callout, cd$callout))
  out[!callout %in% keep_c, callout := ""]
  out[, callout := ifelse(duplicated(callout), "", callout)]
  out
})
deg_strip_5assay <- rbindlist(c(list(rna_s_keep[, .(assay, log2FC, v_dir, callout, n_up, n_dn)]), pk_strip_list))

# 对角基因组元件富集气泡图 (Promoter <=1kb, 5'UTR, 1st Exon, Intron, 3'UTR, Distal Intergenic 相对全基因组背景 fold enrichment)
d12 <- copy(f2_obj$dist_12)
bg12 <- d12[group_id == "Genome_Background"]
feat_cols <- c("Promoter (<=1kb)", "5' UTR", "1st Exon", "1st Intron", "3' UTR", "Distal Intergenic")
feat_short <- c("Core Prom", "5' UTR", "1st Exon", "Intron", "3' UTR", "Distal")
fg_groups <- c("A056_H3K4me3", "RB_H3K4me3", "A056_H3K27ac", "RB_H3K27ac", "A056_ATAC", "RB_ATAC", "A056_H3K27me3", "RB_H3K27me3")
feat_rows <- list()
for (g in fg_groups) {
  r <- d12[group_id == g]
  for (fi in seq_along(feat_cols)) {
    fc <- feat_cols[fi]
    pct_v <- as.numeric(r[[fc]])
    bg_v  <- max(0.2, as.numeric(bg12[[fc]]))
    feat_rows[[length(feat_rows) + 1L]] <- data.table(
      group_id = g, feat = feat_short[fi], pct = pct_v, fold_enr = pmin(5.5, pct_v / bg_v)
    )
  }
}
feat_diag_dot <- rbindlist(feat_rows)

sankey_tier_box <- rbindlist(list(
  deg_sig[, .(flow_type, genotype = "A056", assay = "RNA-seq",  val = log2(TPM_A056 + 1))],
  deg_sig[, .(flow_type, genotype = "RB",   assay = "RNA-seq",  val = log2(TPM_RB   + 1))],
  deg_sig[, .(flow_type, genotype = "A056", assay = "ATAC-seq", val = log2(prom_ATAC_A056 + 1))],
  deg_sig[, .(flow_type, genotype = "RB",   assay = "ATAC-seq", val = log2(prom_ATAC_RB   + 1))],
  deg_sig[, .(flow_type, genotype = "A056", assay = "H3K27ac",  val = log2(prom_H3K27ac_A056 + 1))],
  deg_sig[, .(flow_type, genotype = "RB",   assay = "H3K27ac",  val = log2(prom_H3K27ac_RB   + 1))]
))

# 6.6 [Fig. 5l | 对标正刊 Panel M + Panel N]: 全基因组 Chr01-Chr12 预测增强子活性双品种并排箱线图 + 保守vs偏向 ABC 箱线图
ep_A <- fread(file.path(RES_ROOT, "05_Fig5_保守增强子ABC预测与筛选/数据/03_A056_ABC预测增强子靶基因全表.tsv"),
              select = c("enh_id", "chr", "Act_A056", "ABC_A056"))
setnames(ep_A, c("Act_A056", "ABC_A056"), c("Activity", "ABC"))
ep_B <- fread(file.path(RES_ROOT, "05_Fig5_保守增强子ABC预测与筛选/数据/04_RB_ABC预测增强子靶基因全表.tsv"),
              select = c("enh_id", "chr", "Act_RB", "ABC_RB"))
setnames(ep_B, c("Act_RB", "ABC_RB"), c("Activity", "ABC"))
enh_uA <- unique(ep_A, by = "enh_id")[, genotype := "A056"]
enh_uB <- unique(ep_B, by = "enh_id")[, genotype := "RB"]
chr_enh_pano <- rbindlist(list(enh_uA, enh_uB))
chr_enh_pano[, chr_short := factor(sub("^A157_chr", "Chr", chr), levels = sprintf("Chr%02d", 1:12))]
chr_enh_pano[, log2_act := log2(Activity + 0.1)]

shared_ids <- intersect(enh_uA$enh_id, enh_uB$enh_id)
enh_class_box <- rbindlist(list(
  ep_A[, .(genotype = "A056", grp = ifelse(enh_id %in% shared_ids, "Shared", "Specific"), ABC)],
  ep_B[, .(genotype = "RB",   grp = ifelse(enh_id %in% shared_ids, "Shared", "Specific"), ABC)]
))

saveRDS(list(
  cre_dist        = cre_dist_dt,
  state_emit      = state_emit_dt,
  state_geno_prop = state_geno_prop,
  state_expr      = state_expr_dt,
  saddle_A056     = sad_A,
  saddle_RB       = sad_B,
  lq2_asym        = lq2_asym_dt,
  sankey_dt       = sankey_dt,
  coupled_mat     = coupled_mat,
  igv_dcre_bars   = igv_dcre_bars,
  chr_div_mat     = chr_div_mat,
  diff_peak_volc  = diff_peak_volc,
  reg3_lfc_dt     = reg3_lfc_dt,
  mod8_dot        = mod8_dot,
  mod8_box        = mod8_box,
  comp_chrom_box  = comp_chrom_box,
  marker16_dot    = marker16_dot,
  sankey_tier_box = sankey_tier_box,
  chr_enh_pano    = chr_enh_pano,
  enh_class_box   = enh_class_box,
  deg_strip_5assay= deg_strip_5assay,
  feat_diag_dot   = feat_diag_dot
), OUT_CACHE)

# 同步归档新增跨图多组学整合模块配套统计表格 (.tsv + .xlsx)
write_tsv_xlsx(state_emit_dt,   file.path(RES_ROOT, "02_Fig2_染色质特征与协同/数据/10_染色质6状态发射概率与位置富集表"), "State_emission")
write_tsv_xlsx(state_geno_prop, file.path(RES_ROOT, "02_Fig2_染色质特征与协同/数据/11_两品种染色质6状态占比汇总表"),   "State_proportion")
write_tsv_xlsx(rbindlist(list(sad_A$dt, sad_B$dt)),
               file.path(RES_ROOT, "03_Fig3_三维基因组与边界/数据/15_全基因组100kb区室鞍形Saddle矩阵表"), "Saddle_28x28")
write_tsv_xlsx(lq2_asym_dt,     file.path(RES_ROOT, "03_Fig3_三维基因组与边界/数据/16_结构域压实与开放不对称沉默统计表"), "Domain_asymmetry")
write_tsv_xlsx(sankey_dt,       file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合/数据/08_三层表观转录桑基流统计表"),     "Sankey_3layer")

cat("==== 跨图多组学整合模块真实数据计算与表格归档全部完成 ->", OUT_CACHE, "====\n")
print(state_emit_dt)
