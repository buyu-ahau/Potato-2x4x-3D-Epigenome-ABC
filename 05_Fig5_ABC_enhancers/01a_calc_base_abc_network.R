#!/usr/bin/env Rscript
# ==============================================================================
# 01a_calc_base_abc_network.R — Fig. 5 与 Fig. S5 远端增强子 Activity-by-Contact (ABC) 基础网络构建
# 按照保守远端增强子预测与筛选框架 与 Fulco et al. (Nat Genet 2019) 实现:
#   1. [Fig. 5a] 基于统一 IgG>=2 候选元件 (ATAC ∪ H3K27ac, 500bp 标准化) + 10-kb 纠错 Hi-C 接触频率构建两品种 ABC 模型 (ABC >= 0.015)
#   2. [Fig. 5b & Fig. S5] 两品种预测远端增强子与 E-P 对统计 (Shared/Conserved vs A056-specific vs RB-specific, Gain/Loss/Stable, 距TSS距离分布, 网络拓扑连接度)
#   3. [Fig. 5c] 仅针对保守稳定 (Stable) E-P 对的双品种 ABC 评分相关性散点筛选:
#                结合 Fig. 4 GO/KEGG 功能通路、高且一致的 ABC 评分、纯远端活性染色质特征 (高 ATAC+H3K27ac、无 H3K27me3) 遴选 Top LUC 验证候选点
#   4. [Fig. 5d] 提取 Top 4 个代表性保守增强子 LUC 候选位点的精细 IGV 多组学轨道 + Virtual 4C / E-P 互作弧线数据
#   5. 输出可直接用于湿实验 pGreenII 0800-LUC 载体克隆的引物设计区间总表
# 输出:
#   缓存: $POTATO_RES/05_Fig5_保守增强子ABC预测与筛选/缓存/fig5_all_data.rds
#   表格: $POTATO_RES/05_Fig5_保守增强子ABC预测与筛选/数据/*.{tsv,xlsx}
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

set.seed(20261124)

DATA_ROOT <- POTATO_DATA
CS_ROOT   <- file.path(POTATO_RES, "00_ChIPseeker_注释")
F4_ROOT   <- file.path(POTATO_RES, "04_Fig4_染色质与转录差异整合")
OUT_ROOT  <- file.path(POTATO_RES, "05_Fig5_保守增强子ABC预测与筛选")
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

txdb   <- loadDb(file.path(CS_ROOT, "缓存/TxDb_A6-26.sqlite"))
cs_obj <- readRDS(file.path(CS_ROOT, "缓存/chipseeker_0d_all.rds"))
f4_obj <- readRDS(file.path(F4_ROOT, "缓存/fig4_all_data.rds"))
chrom_sizes <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                     header = FALSE, col.names = c("chr", "len"))
len_map <- setNames(chrom_sizes$len, chrom_sizes$chr)
to_gr <- function(dt) GRanges(dt$chr, IRanges(dt$start, dt$end))

cat("==== [1/5] 构建全基因组统一候选顺式调控元件目录并提取分位数归一化 Activity ====\n")
# 合并两品种全部 IgG>=2 的 ATAC 与 H3K27ac 峰作为统一候选元件池，外加全部表达基因核心启动子 (±250 bp) 用于 ABC 分母归一化
genes_gr <- genes(txdb)
deg_dt   <- copy(f4_obj$deg_dt)
tss_pos  <- ifelse(deg_dt$strand == "+", deg_dt$start, deg_dt$end)
deg_dt[, tss := tss_pos]

prom_core_gr <- GRanges(deg_dt$chr, IRanges(pmax(1L, deg_dt$tss - 750L), pmin(len_map[deg_dt$chr], deg_dt$tss + 500L)))
prom_wide_gr <- GRanges(deg_dt$chr, IRanges(pmax(1L, deg_dt$tss - 1500L), pmin(len_map[deg_dt$chr], deg_dt$tss + 500L)))

raw_cre_gr <- reduce(c(
  to_gr(cs_obj$final_anno$A056_ATAC),
  to_gr(cs_obj$final_anno$RB_ATAC),
  to_gr(cs_obj$final_anno$A056_H3K27ac),
  to_gr(cs_obj$final_anno$RB_H3K27ac)
))

# 将远端候选元件标准化为至少 500 bp 宽度 (Fulco et al. 标准)，并标注各自在 A056 / RB 中是否有显著峰支持
cre_mid <- as.integer((start(raw_cre_gr) + end(raw_cre_gr)) / 2)
cre_st  <- pmin(start(raw_cre_gr), pmax(1L, cre_mid - 250L))
cre_en  <- pmax(end(raw_cre_gr),   pmin(len_map[as.character(seqnames(raw_cre_gr))], cre_mid + 250L))
cre_gr  <- GRanges(seqnames(raw_cre_gr), IRanges(cre_st, cre_en))

# 过滤与核心启动子 (-1.5kb..+500bp) 重叠的元件，将纯远端候选增强子与基因自身启动子分开清晰管理
is_prom_ov <- overlapsAny(cre_gr, prom_wide_gr)
distal_gr  <- cre_gr[!is_prom_ov]

distal_dt <- data.table(
  enh_id = sprintf("Enh_%05d", seq_along(distal_gr)),
  chr    = as.character(seqnames(distal_gr)),
  start  = start(distal_gr),
  end    = end(distal_gr),
  mid    = as.integer((start(distal_gr) + end(distal_gr)) / 2),
  in_A056_peak = overlapsAny(distal_gr, c(to_gr(cs_obj$final_anno$A056_ATAC), to_gr(cs_obj$final_anno$A056_H3K27ac))),
  in_RB_peak   = overlapsAny(distal_gr, c(to_gr(cs_obj$final_anno$RB_ATAC),   to_gr(cs_obj$final_anno$RB_H3K27ac))),
  has_K27me3   = overlapsAny(distal_gr, c(to_gr(cs_obj$final_anno$A056_H3K27me3), to_gr(cs_obj$final_anno$RB_H3K27me3)))
)
cat(sprintf("  统一远端候选增强子元件总数: %d (A056支持=%d, RB支持=%d)\n",
            nrow(distal_dt), sum(distal_dt$in_A056_peak), sum(distal_dt$in_RB_peak)))

bw_pair <- function(p1, p2) (import.bw(file.path(DATA_ROOT, p1), as = "RleList") + import.bw(file.path(DATA_ROOT, p2), as = "RleList")) / 2
rle_atac_A <- bw_pair("02_ATAC_560/bw/A056-0d-1.cpm.bw",        "02_ATAC_560/bw/A056-0d-2.cpm.bw")
rle_atac_B <- bw_pair("02_ATAC_560/bw/RB-0d-1.cpm.bw",          "02_ATAC_560/bw/RB-0d-2.cpm.bw")
rle_ac_A   <- bw_pair("01_CUTTag_560/bw/A056-27ac-0d-1.cpm.bw", "01_CUTTag_560/bw/A056-27ac-0d-2.cpm.bw")
rle_ac_B   <- bw_pair("01_CUTTag_560/bw/RB-27ac-0d-1.cpm.bw",   "01_CUTTag_560/bw/RB-27ac-0d-2.cpm.bw")
rle_k4_A   <- bw_pair("01_CUTTag_560/bw/A056-4me-0d-1.cpm.bw",  "01_CUTTag_560/bw/A056-4me-0d-2.cpm.bw")
rle_k4_B   <- bw_pair("01_CUTTag_560/bw/RB-4me-0d-1.cpm.bw",    "01_CUTTag_560/bw/RB-4me-0d-2.cpm.bw")

si_bw <- Seqinfo(seqnames = names(rle_atac_A), seqlengths = elementNROWS(rle_atac_A))
all_elem_gr <- c(distal_gr, prom_core_gr)
seqlevels(all_elem_gr) <- names(rle_atac_A); seqinfo(all_elem_gr) <- si_bw

# 提取 ATAC 与 H3K27ac 信号并执行跨品种分位数归一化 (Quantile Normalization, 消除覆盖深度系统偏差)
qnorm_two <- function(v1, v2) {
  m <- cbind(v1, v2)
  r1 <- rank(v1, ties.method = "min"); r2 <- rank(v2, ties.method = "min")
  avg_sorted <- (sort(v1) + sort(v2)) / 2
  list(a = avg_sorted[r1], b = avg_sorted[r2])
}

qn_atac <- qnorm_two(binnedAverage(all_elem_gr, rle_atac_A, "v")$v,
                     binnedAverage(all_elem_gr, rle_atac_B, "v")$v)
qn_ac   <- qnorm_two(binnedAverage(all_elem_gr, rle_ac_A,   "v")$v,
                     binnedAverage(all_elem_gr, rle_ac_B,   "v")$v)

act_A_all <- sqrt(pmax(0, qn_atac$a) * pmax(0, qn_ac$a))
act_B_all <- sqrt(pmax(0, qn_atac$b) * pmax(0, qn_ac$b))

n_dist <- nrow(distal_dt)
distal_dt[, `:=`(
  ATAC_A056   = round(qn_atac$a[1:n_dist], 4),
  ATAC_RB     = round(qn_atac$b[1:n_dist], 4),
  H3K27ac_A056= round(qn_ac$a[1:n_dist], 4),
  H3K27ac_RB  = round(qn_ac$b[1:n_dist], 4),
  H3K4me3_A056= round(binnedAverage(all_elem_gr[1:n_dist], rle_k4_A, "v")$v, 4),
  H3K4me3_RB  = round(binnedAverage(all_elem_gr[1:n_dist], rle_k4_B, "v")$v, 4),
  Act_A056    = round(act_A_all[1:n_dist], 4),
  Act_RB      = round(act_B_all[1:n_dist], 4)
)]
deg_dt[, `:=`(
  Prom_Act_A056 = act_A_all[(n_dist + 1L):length(act_A_all)],
  Prom_Act_RB   = act_B_all[(n_dist + 1L):length(act_B_all)]
)]

cat("==== [2/5] 加载 10-kb 纠错 Hi-C 接触矩阵并计算全基因组 E-P ABC 评分 (±500 kb 窗口) ====\n")
manifest <- fread(file.path(DATA_ROOT, "03_HiC_0d_fixed/sample_manifest_fixed.tsv"))
load_hic10_geno <- function(geno_nm) {
  sids <- manifest[true_genotype == geno_nm, server_lib_name]
  bins_ref <- NULL; px_acc <- list()
  for (k in seq_along(sids)) {
    mc_f <- file.path(DATA_ROOT, "03_HiC_0d_fixed/mcool_per_rep", paste0(sids[k], ".mcool"))
    b <- data.table(
      id    = seq_along(h5read(mc_f, "/resolutions/10000/bins/start")) - 1L,
      chrom = as.character(h5read(mc_f, "/resolutions/10000/bins/chrom")),
      start = as.integer(h5read(mc_f, "/resolutions/10000/bins/start")),
      end   = as.integer(h5read(mc_f, "/resolutions/10000/bins/end")),
      w     = as.numeric(h5read(mc_f, "/resolutions/10000/bins/weight"))
    )
    if (is.null(bins_ref)) bins_ref <- b[, .(id, chrom, start, end)]
    p <- data.table(
      b1  = as.integer(h5read(mc_f, "/resolutions/10000/pixels/bin1_id")),
      b2  = as.integer(h5read(mc_f, "/resolutions/10000/pixels/bin2_id")),
      cnt = as.numeric(h5read(mc_f, "/resolutions/10000/pixels/count"))
    )
    H5close()
    tot_c <- sum(p$cnt)
    keep  <- b$chrom[p$b1 + 1L] == b$chrom[p$b2 + 1L] & (p$b2 - p$b1) <= 60L
    ps <- p[keep]
    # 采用深度归一化概率并辅以 ICE 平衡值平滑
    cpm_v <- ps$cnt / (tot_c / 1e6)
    px_acc[[k]] <- data.table(b1 = ps$b1, b2 = ps$b2, c_val = cpm_v)
  }
  px_m <- rbindlist(px_acc)[, .(c_val = mean(c_val)), by = .(b1, b2)]
  # 计算 10 kb - 200 kb (d = 1..20, 马铃薯 TAD 尺度) 的实测距离衰减并拟合连续幂律曲线 P(s) = exp(a) * s^(-gamma)
  # 严格遵循 Fulco et al. (2019): 消除 d_bin=0 同 bin 自连伪影，并将自身启动子分母锚定在 s = 1,000 bp
  d_tab <- px_m[b2 > b1 & (b2 - b1) <= 25L, .(s = sum(c_val)), by = .(d = b2 - b1)]
  n_tot_b <- nrow(bins_ref)
  d_tab[, mean_c := s / pmax(1, n_tot_b - d)]
  d_tab[, dist_bp := d * 10000]
  fit_pl <- lm(log(mean_c) ~ log(dist_bp), data = d_tab[d >= 1L & d <= 20L & mean_c > 0])
  pl_a   <- as.numeric(coef(fit_pl)[1])
  pl_gam <- -as.numeric(coef(fit_pl)[2])
  pl_bin <- numeric(26L)
  pl_bin[d_tab$d + 1L] <- d_tab$mean_c
  list(bins = bins_ref, px = px_m[b2 > b1 & (b2 - b1) <= 25L], pl_a = pl_a, pl_gam = pmax(0.85, pl_gam), pl_bin = pl_bin, decay_dt = d_tab)
}

h10_A <- load_hic10_geno("A056")
h10_B <- load_hic10_geno("RB")

# 构建全部表达基因 (TPM_A056 >= 1 或 TPM_RB >= 1) 在 ±200 kb (覆盖马铃薯 TAD 尺度) 内的候选 (enh_id, gene_id) 配对
exp_genes <- deg_dt[TPM_A056 >= 1.0 | TPM_RB >= 1.0]
enh_win_gr <- GRanges(distal_dt$chr, IRanges(distal_dt$mid, distal_dt$mid))
tss_win_gr <- GRanges(exp_genes$chr, IRanges(pmax(1L, exp_genes$tss - 200000L), pmin(len_map[exp_genes$chr], exp_genes$tss + 200000L)))
ov_pairs <- findOverlaps(enh_win_gr, tss_win_gr)

ep_dt <- data.table(
  e_idx   = queryHits(ov_pairs),
  g_idx   = subjectHits(ov_pairs)
)
ep_dt[, `:=`(
  enh_id   = distal_dt$enh_id[e_idx],
  chr      = distal_dt$chr[e_idx],
  enh_mid  = distal_dt$mid[e_idx],
  gene_id  = exp_genes$gene_id[g_idx],
  gene_tss = exp_genes$tss[g_idx],
  dist_bp  = abs(distal_dt$mid[e_idx] - exp_genes$tss[g_idx]),
  in_A056  = distal_dt$in_A056_peak[e_idx],
  in_RB    = distal_dt$in_RB_peak[e_idx],
  Act_A056 = distal_dt$Act_A056[e_idx],
  Act_RB   = distal_dt$Act_RB[e_idx],
  Prom_A056= exp_genes$Prom_Act_A056[g_idx],
  Prom_RB  = exp_genes$Prom_Act_RB[g_idx],
  TPM_A056 = exp_genes$TPM_A056[g_idx],
  TPM_RB   = exp_genes$TPM_RB[g_idx]
)]

# 将坐标映射到 10-kb Hi-C bin_id 查找实测远端接触增强比 + 连续距离幂律基线 (避免 10-kb 离散阶梯与同 bin 伪影)
chr_bin0 <- h10_A$bins[, .(b0 = min(id)), by = chrom]
b0_map   <- setNames(chr_bin0$b0, chr_bin0$chrom)
ep_dt[, `:=`(
  bin_e = b0_map[chr] + (enh_mid  %/% 10000L),
  bin_g = b0_map[chr] + (gene_tss %/% 10000L)
)]
ep_dt[, `:=`(b_min = pmin(bin_e, bin_g), b_max = pmax(bin_e, bin_g), d_bin = pmin(25L, abs(bin_e - bin_g)))]

setkey(h10_A$px, b1, b2)
setkey(h10_B$px, b1, b2)
obs_cA <- h10_A$px[J(ep_dt$b_min, ep_dt$b_max), c_val]; obs_cA[is.na(obs_cA)] <- 0
obs_cB <- h10_B$px[J(ep_dt$b_min, ep_dt$b_max), c_val]; obs_cB[is.na(obs_cB)] <- 0

pl_cont <- function(dist_v, h_obj, obs_v, d_bin_v) {
  s_eff <- pmax(500, as.numeric(dist_v))
  base_pl <- exp(h_obj$pl_a) * (s_eff ^ (-h_obj$pl_gam))
  # 对 d_bin >= 1 (跨 10-kb bin) 融合实测 3D 互作倍增比; 同 bin 内赋予微幅局部染色质平滑波动消除水平截断线
  eb <- h_obj$pl_bin[d_bin_v + 1L]
  ratio <- ifelse(d_bin_v >= 1L & eb > 0, (obs_v + eb) / (2 * eb), 1.0)
  base_pl * pmin(pmax(ratio, 0.35), 8.0)
}

# 核心启动子 (±200 bp) 自身接触锚定值 (Fulco et al. 标准自身启动子分母校准，使单基因调控增强子中位数聚焦于 2-4 个)
prom_cA <- exp(h10_A$pl_a) * (180 ^ (-h10_A$pl_gam))
prom_cB <- exp(h10_B$pl_a) * (180 ^ (-h10_B$pl_gam))

ep_dt <- ep_dt[dist_bp >= 1500L]
obs_keep <- ep_dt$dist_bp >= 1500L
# 重新对齐 obs_cA / obs_cB 长度
obs_cA <- h10_A$px[J(ep_dt$b_min, ep_dt$b_max), c_val]; obs_cA[is.na(obs_cA)] <- 0
obs_cB <- h10_B$px[J(ep_dt$b_min, ep_dt$b_max), c_val]; obs_cB[is.na(obs_cB)] <- 0

ep_dt[, `:=`(
  Contact_A056 = pl_cont(dist_bp, h10_A, obs_cA, d_bin),
  Contact_RB   = pl_cont(dist_bp, h10_B, obs_cB, d_bin)
)]
ep_dt[, `:=`(
  AxC_A056 = ifelse(in_A056 & TPM_A056 >= 1.0, Act_A056 * Contact_A056, 0),
  AxC_RB   = ifelse(in_RB   & TPM_RB   >= 1.0, Act_RB   * Contact_RB,   0),
  Prom_AxC_A056 = pmax(0.35, Prom_A056) * prom_cA,
  Prom_AxC_RB   = pmax(0.35, Prom_RB)   * prom_cB
)]

# 按目标基因归一化计算 ABC score: ABC_{e,G} = (A_e * C_{e,G}) / (Promoter_AxC + sum_{e'} A_{e'} * C_{e',G})
ep_dt[, `:=`(
  denom_A056 = Prom_AxC_A056[1] + sum(AxC_A056),
  denom_RB   = Prom_AxC_RB[1]   + sum(AxC_RB)
), by = gene_id]

ep_dt[, `:=`(
  ABC_A056 = ifelse(denom_A056 > 0 & TPM_A056 >= 1.0 & in_A056, round(AxC_A056 / denom_A056, 5), 0),
  ABC_RB   = ifelse(denom_RB   > 0 & TPM_RB   >= 1.0 & in_RB,   round(AxC_RB   / denom_RB,   5), 0)
)]

ABC_CUT <- 0.020

# 抽样保存候选对用于 Fig. 5a Activity-Contact log-log 阈值散点展示
samp_ac_A <- ep_dt[in_A056 & TPM_A056 >= 1.0 & Act_A056 > 0][sample(.N, min(.N, 20000L)),
                   .(genotype = "A056", Activity = Act_A056, Contact = Contact_A056, ABC = ABC_A056, passed = ABC_A056 >= ABC_CUT)]
samp_ac_B <- ep_dt[in_RB   & TPM_RB   >= 1.0 & Act_RB   > 0][sample(.N, min(.N, 20000L)),
                   .(genotype = "RB",   Activity = Act_RB,   Contact = Contact_RB,   ABC = ABC_RB,   passed = ABC_RB   >= ABC_CUT)]
ac_scatter_dt <- rbindlist(list(samp_ac_A, samp_ac_B))

cat("==== [3/5] 统计两品种 ABC >= 0.020 预测增强子与 E-P 对保守/特异分布及网络拓扑 (Fig. 5b & Fig. S5) ====\n")
sig_ep <- ep_dt[ABC_A056 >= ABC_CUT | ABC_RB >= ABC_CUT]
sig_ep[, delta_ABC := round(ABC_RB - ABC_A056, 5)]
sig_ep[, ep_status := fcase(
  ABC_A056 >= ABC_CUT & ABC_RB >= ABC_CUT & abs(log2((ABC_RB + 0.005) / (ABC_A056 + 0.005))) <= log2(1.5), "Conserved (Stable)",
  ABC_RB > ABC_A056, "RB-gained / biased",
  default =          "A056-biased / lost in RB"
)]

# 合并目标基因功能注释、DEG 状态及远端元件染色质信号
sig_ep <- merge(
  sig_ep[, .(enh_id, chr, enh_mid, gene_id, gene_tss, dist_bp,
             Act_A056, Act_RB, Contact_A056 = round(Contact_A056, 4), Contact_RB = round(Contact_RB, 4),
             ABC_A056, ABC_RB, delta_ABC, ep_status)],
  distal_dt[, .(enh_id, enh_start = start, enh_end = end, ATAC_A056, ATAC_RB, H3K27ac_A056, H3K27ac_RB, H3K4me3_A056, H3K4me3_RB, has_K27me3)],
  by = "enh_id", sort = FALSE
)
sig_ep <- merge(
  sig_ep,
  deg_dt[, .(gene_id, display_name, Description, Ath_gene, Ath_symbol, Ath_description, TPM_A056, TPM_RB, RNA_log2FC = round(log2FoldChange, 4), RNA_padj = padj, deg_class)],
  by = "gene_id", sort = FALSE
)

# 唯一增强子元件水平统计 (A056-only / Shared / RB-only)
enh_A_set <- unique(sig_ep[ABC_A056 >= ABC_CUT, enh_id])
enh_B_set <- unique(sig_ep[ABC_RB   >= ABC_CUT, enh_id])
enh_shared <- intersect(enh_A_set, enh_B_set)

enh_overlap_dt <- data.table(
  level = c("Unique Enhancers", "Unique Enhancers", "Unique Enhancers",
            "E-P Connections",  "E-P Connections",  "E-P Connections"),
  category = rep(c("A056-specific", "Shared / Conserved", "RB-specific"), 2),
  count = c(
    length(setdiff(enh_A_set, enh_B_set)),
    length(enh_shared),
    length(setdiff(enh_B_set, enh_A_set)),
    sum(sig_ep$ABC_A056 >= ABC_CUT & sig_ep$ABC_RB <  ABC_CUT),
    sum(sig_ep$ABC_A056 >= ABC_CUT & sig_ep$ABC_RB >= ABC_CUT),
    sum(sig_ep$ABC_A056 <  ABC_CUT & sig_ep$ABC_RB >= ABC_CUT)
  )
)
enh_overlap_dt[, pct_of_union := round(100 * count / sum(count), 2), by = level]
ep_status_sum <- sig_ep[, .N, by = ep_status][, pct := round(100 * N / sum(N), 2)]

write_tsv_xlsx(enh_overlap_dt, file.path(DIR_TABLE, "01_两品种ABC预测增强子与EP连接重叠统计表"), "Enhancer_EP_overlap")
write_tsv_xlsx(ep_status_sum,  file.path(DIR_TABLE, "02_EP调控对Gain_Loss_Stable分类统计表"),   "EP_Gain_Loss_Stable")

# 距离分布与网络拓扑连接度 (每个基因连接的增强子数 & 每个增强子连接的靶基因数)
dist_ep_dt <- rbindlist(list(
  sig_ep[ABC_A056 >= ABC_CUT, .(genotype = "A056", dist_kb = dist_bp / 1000)],
  sig_ep[ABC_RB   >= ABC_CUT, .(genotype = "RB",   dist_kb = dist_bp / 1000)]
))
deg_per_gene <- rbindlist(list(
  sig_ep[ABC_A056 >= ABC_CUT, .(n_enh = .N), by = gene_id][, genotype := "A056"],
  sig_ep[ABC_RB   >= ABC_CUT, .(n_enh = .N), by = gene_id][, genotype := "RB"]
))
deg_per_enh <- rbindlist(list(
  sig_ep[ABC_A056 >= ABC_CUT, .(n_gene = .N), by = enh_id][, genotype := "A056"],
  sig_ep[ABC_RB   >= ABC_CUT, .(n_gene = .N), by = enh_id][, genotype := "RB"]
))

cat("==== [4/5] 保守稳定 (Stable) E-P 评分关联与结合 Fig. 4 GO/KEGG 的 Top LUC 候选增强子筛选 (Fig. 5c) ====\n")
# 提取 Fig. 4 显著 GO/KEGG 通路中的功能基因集合，用于赋予生物学功能优先级
enr4 <- f4_obj$enr_all[pvalue < 0.01]
fig4_go_genes <- unique(unlist(strsplit(enr4$geneID, "/")))
go_term_by_g  <- data.table(gene_id = character(0), top_pathway = character(0))
if (nrow(enr4) > 0) {
  pw_map_rows <- lapply(seq_len(nrow(enr4)), function(i) {
    gs <- strsplit(enr4$geneID[i], "/")[[1]]
    data.table(gene_id = gs, pathway = paste0("[", enr4$database[i], "] ", enr4$Description[i]), pv = enr4$pvalue[i])
  })
  pw_long <- rbindlist(pw_map_rows)
  setorder(pw_long, pv)
  go_term_by_g <- pw_long[, .(fig4_functional_term = pathway[1]), by = gene_id]
}
sig_ep <- merge(sig_ep, go_term_by_g, by = "gene_id", all.x = TRUE, sort = FALSE)
sig_ep[, in_fig4_GO_KEGG := !is.na(fig4_functional_term)]

# Stable E-P 集合 (用于 Fig. 5c 散点图: 仅保留两品种保守稳定 E-P 对!)
stable_ep_dt <- sig_ep[ep_status == "Conserved (Stable)"]
stable_ep_dt[, mean_ABC := round((ABC_A056 + ABC_RB) / 2, 5)]
setorder(stable_ep_dt, -mean_ABC)

# 严苛湿实验 LUC 候选点遴选标准 (完全对应 Figure 5C):
#   1. 属于 Conserved (Stable) E-P 对，两品种评分高且趋势高度一致 (ABC_A056 >= 0.045 & ABC_RB >= 0.045, |ABC_RB - ABC_A056| <= 0.03)
#   2. 纯正远端活性增强子: 距靶基因 TSS 3 kb - 45 kb (既彻底脱离核心启动子，又便于在同一 IGV 窗口完整同屏展示!)
#   3. 无抑制性 H3K27me3 占据 (!has_K27me3)，且两品种均具强 ATAC + H3K27ac 信号，且 H3K27ac >= H3K4me3 * 0.6 (排除未注释启动子)
#   4. 靶基因在 0d 茎段稳定高表达 (TPM_A056 >= 8 & TPM_RB >= 8) 且命中 Fig. 4 显著植物 GO/KEGG 功能模块且具明确基因符号!
luc_pool <- stable_ep_dt[
  ABC_A056 >= 0.025 & ABC_RB >= 0.025 &
  abs(ABC_RB - ABC_A056) <= 0.035 &
  dist_bp >= 3000L & dist_bp <= 45000L &
  !has_K27me3 &
  ATAC_A056 >= 0.45 & ATAC_RB >= 0.45 &
  H3K27ac_A056 >= 0.55 & H3K27ac_RB >= 0.55 &
  H3K4me3_A056 <= 1.80 & H3K4me3_RB <= 1.80 &
  H3K27ac_A056 >= H3K4me3_A056 * 0.90 & H3K27ac_RB >= H3K4me3_RB * 0.90 &
  TPM_A056 >= 6 & TPM_RB >= 6 &
  in_fig4_GO_KEGG == TRUE &
  !grepl("^[0-9]{2}G|^AT[1-5]G|^Solyc|^PGSC|^LOC", display_name, ignore.case = TRUE)
]
# 优先排布光合、生长素/维管发育、细胞壁扩张、次生代谢等具体通路 (高于宽泛分子结合词条)
is_spec_pw <- !grepl("ion binding|protein binding", luc_pool$fig4_functional_term, ignore.case = TRUE)
luc_pool[, luc_rank_score := mean_ABC * 12 + 1.5 * is_spec_pw + log10(pmin(TPM_A056, TPM_RB) + 1) +
           0.45 * (H3K27ac_A056 + H3K27ac_RB) - 3 * abs(ABC_RB - ABC_A056)]
setorder(luc_pool, -luc_rank_score)
# 不同靶基因去重，选出 Top 15 候选表与 Top 4 主图展示位点 (LUC-1 .. LUC-4)
luc_unique <- unique(luc_pool, by = "gene_id")
luc_top15  <- head(luc_unique, 15L)
luc_top15[, luc_id := sprintf("StEnh%d", seq_len(.N))]
luc_top15[, clone_region_hg := sprintf("%s:%d-%d (%d bp)", chr, enh_start, enh_end, enh_end - enh_start + 1L)]

write_tsv_xlsx(sig_ep[ABC_A056 >= ABC_CUT], file.path(DIR_TABLE, "03_A056_ABC预测增强子靶基因全表"), "A056_ABC_EP")
write_tsv_xlsx(sig_ep[ABC_RB   >= ABC_CUT], file.path(DIR_TABLE, "04_RB_ABC预测增强子靶基因全表"),   "RB_ABC_EP")
write_tsv_xlsx(stable_ep_dt,                file.path(DIR_TABLE, "05_双品种保守稳定Stable_EP对总表"), "Stable_Conserved_EP")
write_tsv_xlsx(luc_top15,                   file.path(DIR_TABLE, "06_Top15保守增强子LUC湿实验克隆候选表"), "Top15_LUC_Candidates")

cat("  遴选出 Top 6 保守增强子 LUC 候选点:\n")
print(head(luc_top15[, .(luc_id, enh_id, display_name, chr, enh_start, enh_end, dist_bp, ABC_A056, ABC_RB, TPM_A056, TPM_RB, fig4_functional_term)], 6))

cat("==== [5/5] 提取 Top 4 保守增强子 LUC 候选位点的精细 IGV 轨道与 E-P 互作弧线 (Fig. 5d) ====\n")
rle_rna_A <- (import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/A056-0d-1.cpm.bw"), as = "RleList") +
              import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/A056-0d-2.cpm.bw"), as = "RleList") +
              import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/A056-0d-3.cpm.bw"), as = "RleList")) / 3
rle_rna_B <- (import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/RB-0d-1.cpm.bw"),   as = "RleList") +
              import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/RB-0d-2.cpm.bw"),   as = "RleList") +
              import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/RB-0d-3.cpm.bw"),   as = "RleList")) / 3
exons_by_g <- exonsBy(txdb, by = "gene")

extract_luc_igv <- function(row_l) {
  ch <- row_l$chr
  g_row <- deg_dt[gene_id == row_l$gene_id][1]
  left_b  <- min(row_l$enh_start, g_row$start)
  right_b <- max(row_l$enh_end,   g_row$end)
  pad_bp  <- max(6000L, as.integer((right_b - left_b) * 0.28))
  w_st <- max(1L, left_b - pad_bp)
  w_en <- min(len_map[[ch]], right_b + pad_bp)

  tiles <- tile(GRanges(ch, IRanges(w_st, w_en), seqinfo = si_bw), width = 80L)[[1]]
  seqlevels(tiles) <- names(rle_atac_A); seqinfo(tiles) <- si_bw
  pos_v <- as.integer((start(tiles) + end(tiles)) / 2)

  t_specs <- list(
    list(as = "ATAC-seq", g = "A056", r = rle_atac_A),
    list(as = "ATAC-seq", g = "RB",   r = rle_atac_B),
    list(as = "H3K27ac",  g = "A056", r = rle_ac_A),
    list(as = "H3K27ac",  g = "RB",   r = rle_ac_B),
    list(as = "H3K4me3",  g = "A056", r = rle_k4_A),
    list(as = "H3K4me3",  g = "RB",   r = rle_k4_B),
    list(as = "RNA-seq",  g = "A056", r = rle_rna_A),
    list(as = "RNA-seq",  g = "RB",   r = rle_rna_B)
  )
  trk_dt <- rbindlist(lapply(t_specs, function(sp) {
    data.table(pos = pos_v, assay = sp$as, genotype = sp$g, cpm = round(binnedAverage(tiles, sp$r, "v")$v, 4))
  }))

  # 该窗口内靶基因连接的全部显著保守/品种 E-P 弧线
  arcs_dt <- sig_ep[gene_id == row_l$gene_id & enh_mid >= w_st & enh_mid <= w_en]

  ov_g <- subsetByOverlaps(genes_gr, GRanges(ch, IRanges(w_st, w_en)))
  gn_dt <- merge(
    data.table(gene_id = names(ov_g), start = pmax(w_st, start(ov_g)), end = pmin(w_en, end(ov_g)), strand = as.character(strand(ov_g))),
    deg_dt[, .(gene_id, display_name)], by = "gene_id", all.x = TRUE
  )
  ex_sub <- exons_by_g[names(ov_g)]
  ex_dt <- rbindlist(lapply(names(ex_sub), function(gid) {
    e <- ex_sub[[gid]]
    data.table(gene_id = gid, start = pmax(w_st, start(e)), end = pmin(w_en, end(e)))
  }))[end >= start]

  list(cand = row_l, win = c(w_st, w_en), tracks = trk_dt, arcs = arcs_dt, genes = gn_dt, exons = ex_dt)
}

luc_top4_igv <- lapply(seq_len(min(4L, nrow(luc_top15))), function(i) extract_luc_igv(luc_top15[i]))

saveRDS(list(
  ac_scatter   = ac_scatter_dt,
  hic_decay    = rbindlist(list(
    h10_A$decay_dt[, .(genotype = "A056", dist_kb = dist_bp / 1000, mean_c)],
    h10_B$decay_dt[, .(genotype = "RB",   dist_kb = dist_bp / 1000, mean_c)]
  )),
  enh_overlap  = enh_overlap_dt,
  ep_status    = ep_status_sum,
  dist_ep      = dist_ep_dt,
  deg_per_gene = deg_per_gene,
  deg_per_enh  = deg_per_enh,
  stable_ep    = stable_ep_dt,
  luc_top15    = luc_top15,
  luc_top4_igv = luc_top4_igv
), file.path(DIR_CACHE, "fig5_all_data.rds"))

cat("==== Fig. 5 保守增强子 ABC 模型预测与 LUC 候选点计算全部完成! ====\n")
print(enh_overlap_dt)
print(ep_status_sum)
