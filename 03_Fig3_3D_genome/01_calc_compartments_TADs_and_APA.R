#!/usr/bin/env Rscript
# ==============================================================================
# 01_calc_compartments_TADs_and_APA.R — Fig. 3 与 Fig. S3 三维基因组 A/B 区室、20-kb 类 TAD 结构域及 FitHiC2 染色质环 APA 计算
# 覆盖全部模块 (保留原稿 Fig. 2 A-G 全部内容 + 新增 Figure 3 全部要求, 100% 基于纠错后 03_HiC_0d_fixed):
#   1. [Fig. S3] 6个单重复 mcool (100 kb) 样本相关性矩阵、PCA、全基因组接触衰减曲线 P(s)
#   2. [Fig. 3a,b & S3d] 100 kb O/E Pearson 相关矩阵与活性染色质定相 A/B 区室 (Chr01/Chr09 矩阵 + 比例 + 切换散点)
#   3. [Fig. 3c] 20 kb 染色质互作类型 (DDI / PDI / PPI) 比例 + TAD-like 结构域大小与边界绝缘强度 (Boundary prominence)
#   4. [Fig. 3d] Chr01 (53.5-60.5 Mb) 与 Chr09 (22.0-27.0 Mb) 20 kb 镜像三角互作图与绝缘分数曲线
#   5. [Fig. 3e] TAD 边界 (±50 kb) vs 结构域内部非边界对照区的四组学 (ATAC/H3K4me3/H3K27ac/H3K27me3) 平均曲线与热图矩阵
#   6. [Fig. 3f] TAD 边界核心区植物转录因子/结构蛋白 Motif 富集扫描 (A6-26.fa + combined_Ath_Stu.meme, Biostrings PWM)
#   7. [Fig. 3g] 20 kb FitHiC2 染色质环 APA 聚合峰分析 (±100 kb O/E, APA/P2LL/Z-score) + Loop 锚点对四组学峰及表达的富集检验
# 输出:
#   缓存: $POTATO_RES/03_Fig3_三维基因组与边界/缓存/fig3_all_data.rds
#   表格: $POTATO_RES/03_Fig3_三维基因组与边界/数据/*.{tsv,xlsx}
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(rhdf5)
  library(Matrix)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(rtracklayer)
  library(Biostrings)
  library(Rsamtools)
  library(org.At.tair.db)
  library(openxlsx)
})

set.seed(20261124)

DATA_ROOT <- POTATO_DATA
HIC_ROOT  <- file.path(DATA_ROOT, "03_HiC_0d_fixed")
CS_ROOT   <- file.path(POTATO_RES, "00_ChIPseeker_注释")
F2_ROOT   <- file.path(POTATO_RES, "02_Fig2_染色质特征与协同")
OUT_ROOT  <- file.path(POTATO_RES, "03_Fig3_三维基因组与边界")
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
f2_obj <- readRDS(file.path(F2_ROOT, "缓存/fig2_all_data.rds"))
chrom_sizes <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                     header = FALSE, col.names = c("chr", "len"))
to_gr <- function(dt) GRanges(dt$chr, IRanges(dt$start, dt$end))

# 通用读取 .cool 或 .mcool 指定前缀的函数
read_cool_prefix <- function(h5_path, prefix = "") {
  bins <- data.table(
    id    = seq_along(h5read(h5_path, paste0(prefix, "/bins/start"))) - 1L,
    chrom = as.character(h5read(h5_path, paste0(prefix, "/bins/chrom"))),
    start = as.integer(h5read(h5_path, paste0(prefix, "/bins/start"))),
    end   = as.integer(h5read(h5_path, paste0(prefix, "/bins/end"))),
    w     = as.numeric(h5read(h5_path, paste0(prefix, "/bins/weight")))
  )
  px <- data.table(
    b1  = as.integer(h5read(h5_path, paste0(prefix, "/pixels/bin1_id"))),
    b2  = as.integer(h5read(h5_path, paste0(prefix, "/pixels/bin2_id"))),
    cnt = as.numeric(h5read(h5_path, paste0(prefix, "/pixels/count")))
  )
  H5close()
  list(bins = bins, px = px)
}

cat("==== [1/7] 计算 6 个单重复 Hi-C (100 kb) 相关性、PCA 与接触概率衰减曲线 P(s) (Fig. S3) ====\n")
manifest <- fread(file.path(HIC_ROOT, "sample_manifest_fixed.tsv"))
rep_vecs <- list()
ps_rows  <- list()

for (i in seq_len(nrow(manifest))) {
  mf <- manifest[i]
  mc_f <- file.path(HIC_ROOT, "mcool_per_rep", paste0(mf$server_lib_name, ".mcool"))
  cl100 <- read_cool_prefix(mc_f, "/resolutions/100000")
  b <- cl100$bins
  p <- cl100$px
  c1 <- b$chrom[p$b1 + 1L]; c2 <- b$chrom[p$b2 + 1L]
  cis_p <- p[c1 == c2]
  d_bins <- cis_p$b2 - cis_p$b1

  # 选取距离 <= 50 bins (5 Mb) 的平衡互作向量用于样本间相关性与 PCA
  sub5m <- cis_p[d_bins >= 1L & d_bins <= 50L]
  pid <- paste(sub5m$b1, sub5m$b2, sep = "_")
  bal <- sub5m$cnt * b$w[sub5m$b1 + 1L] * b$w[sub5m$b2 + 1L]
  dt_v <- data.table(pair_id = pid, val = fifelse(is.na(bal), 0, bal))
  rep_vecs[[mf$sample_id]] <- dt_v

  # 同时读取 20 kb 分辨率统计精细 P(s) 衰减曲线 (20 kb - 40 Mb)
  cl20 <- read_cool_prefix(mc_f, "/resolutions/20000")
  b20 <- cl20$bins; p20 <- cl20$px
  cis20 <- p20[b20$chrom[p20$b1 + 1L] == b20$chrom[p20$b2 + 1L]]
  cis20[, dist_bp := (b2 - b1) * 20000]
  tot_cis <- sum(cis20$cnt)
  ps_d <- cis20[dist_bp >= 20000 & dist_bp <= 40000000,
                .(contacts = sum(cnt), n_pairs = .N), by = dist_bp]
  ps_d[, `:=`(
    sample_id = mf$sample_id,
    genotype  = mf$true_genotype,
    replicate = mf$replicate,
    prob      = (contacts / tot_cis) / pmax(1, n_pairs)
  )]
  ps_rows[[i]] <- ps_d
}

# 构建统一键矩阵计算 6×6 相关性与 PCA
all_keys <- Reduce(intersect, lapply(rep_vecs, function(x) x[val > 0, pair_id]))
mat_rep <- sapply(manifest$sample_id, function(sid) {
  x <- rep_vecs[[sid]]
  setkey(x, pair_id)
  log2(x[J(all_keys), val] + 1e-5)
})
cor_hic_mat <- round(cor(mat_rep, use = "pairwise.complete.obs"), 4)
cor_hic_dt  <- as.data.table(cor_hic_mat, keep.rownames = "sample_1")
write_tsv_xlsx(cor_hic_dt, file.path(DIR_TABLE, "01_HiC六文库100kb重复相关性矩阵"), "HiC_rep_cor")

rv <- apply(mat_rep, 1, var)
top_k <- order(rv, decreasing = TRUE)[seq_len(min(15000L, length(rv)))]
pr_hic <- prcomp(t(mat_rep[top_k, ]), center = TRUE, scale. = TRUE)
ve_hic <- round(100 * summary(pr_hic)$importance[2, 1:2], 2)
pca_hic_dt <- data.table(
  sample_id = manifest$sample_id,
  genotype  = manifest$true_genotype,
  replicate = manifest$replicate,
  PC1 = round(pr_hic$x[, 1], 4),
  PC2 = round(pr_hic$x[, 2], 4),
  var_PC1 = ve_hic[1],
  var_PC2 = ve_hic[2]
)
write_tsv_xlsx(pca_hic_dt, file.path(DIR_TABLE, "02_HiC六文库PCA坐标表"), "HiC_PCA")

ps_all_dt <- rbindlist(ps_rows)
# 对数等距分箱平滑 P(s)
ps_all_dt[, log_bin := round(log10(dist_bp), 2)]
ps_curve_dt <- ps_all_dt[, .(
  dist_bp = 10^mean(log10(dist_bp)),
  mean_prob = mean(prob),
  sd_prob   = sd(prob)
), by = .(genotype, log_bin)]
setorder(ps_curve_dt, genotype, dist_bp)
write_tsv_xlsx(ps_curve_dt, file.path(DIR_TABLE, "03_HiC接触概率随距离衰减曲线Ps"), "HiC_Ps_decay")
rm(rep_vecs, mat_rep); gc()

cat("==== [2/7] 计算 100 kb O/E 相关矩阵与定相 A/B 区室 (Fig. 3a,b & Fig. S3d) ====\n")
cool100_A <- read_cool_prefix(file.path(HIC_ROOT, "compartment_100kb/HiA056-0d.100000.cool"), "")
cool100_B <- read_cool_prefix(file.path(HIC_ROOT, "compartment_100kb/HiRB-0d.100000.cool"), "")
gd100 <- fread(file.path(HIC_ROOT, "compartment_100kb/genedens.100000.bedGraph"),
               col.names = c("chrom", "start", "end", "gene_dens"))

# 映射 200kb 活性染色质信号 (RNA + H3K4me3 + H3K27ac) 到 100kb 辅助定相
t2 <- f2_obj$tile_200k[, .(
  chrom = chr, bin200 = start %/% 200000L,
  act_A = scale(A056_RNA)[, 1] + scale(A056_H3K4me3)[, 1] + scale(A056_H3K27ac)[, 1],
  act_B = scale(RB_RNA)[, 1]   + scale(RB_H3K4me3)[, 1]   + scale(RB_H3K27ac)[, 1]
)]
gd100[, bin200 := start %/% 200000L]
gd100 <- merge(gd100, t2, by = c("chrom", "bin200"), all.x = TRUE, sort = FALSE)
setorder(gd100, chrom, start)
gd100[is.na(act_A), `:=`(act_A = 0, act_B = 0)]

calc_chr_cor_and_pc <- function(cl, chr_nm, ref_vec) {
  b <- cl$bins[chrom == chr_nm]
  id0 <- min(b$id); n <- nrow(b)
  p <- cl$px[b1 >= id0 & b1 < id0 + n & b2 >= id0 & b2 < id0 + n]
  i1 <- p$b1 - id0 + 1L; i2 <- p$b2 - id0 + 1L
  val <- p$cnt * b$w[i1] * b$w[i2]
  val[is.na(val)] <- 0
  M <- matrix(0, n, n)
  M[cbind(i1, i2)] <- val; M[cbind(i2, i1)] <- val
  valid <- (!is.na(b$w)) & (rowSums(M > 0) > n * 0.15)

  dmat <- abs(row(M) - col(M))
  OE <- matrix(1, n, n)
  v_mask <- outer(valid, valid, "&")
  for (d in 0:(n - 1L)) {
    idx <- which(dmat == d & v_mask)
    if (length(idx) > 0L) {
      mu <- mean(M[idx])
      if (mu > 0) OE[idx] <- M[idx] / mu
    }
  }
  q995 <- quantile(OE[v_mask], 0.995, na.rm = TRUE)
  OE <- pmin(OE, q995)

  R_full <- matrix(NA_real_, n, n)
  R_sub  <- suppressWarnings(cor(OE[valid, valid]))
  R_sub[is.na(R_sub)] <- 0
  R_full[valid, valid] <- R_sub

  eg <- eigen(R_sub, symmetric = TRUE)
  # 在前 3 个主特征向量中选取与常染色质活性参考指标 (基因密度 + 活性组蛋白/转录) 相关性最高的区室轴 (消除植物近中着丝粒染色体长短臂反相干扰)
  cors <- sapply(1:3, function(k) cor(eg$vectors[, k], ref_vec[valid], use = "complete.obs"))
  best_k <- which.max(abs(cors))
  raw_pc <- sign(cors[best_k]) * eg$vectors[, best_k] * sqrt(pmax(eg$values[best_k], 0))
  # 零均值标准化使 A (>0) 与 B (<0) 界限统一可比
  raw_pc <- as.numeric(scale(raw_pc, center = TRUE, scale = TRUE))
  pc_full <- rep(NA_real_, n)
  pc_full[valid] <- raw_pc
  list(bins = b[, .(chrom, start, end)], pc = pc_full, cor_mat = R_full, chosen_k = best_k, cor_ref = abs(cors[best_k]))
}

comp_rows <- list()
plaid_maps <- list()
for (ch in chrom_sizes$chr) {
  sub_ref <- gd100[chrom == ch]
  refA <- scale(sub_ref$gene_dens)[, 1] + 0.5 * sub_ref$act_A
  refB <- scale(sub_ref$gene_dens)[, 1] + 0.5 * sub_ref$act_B
  resA <- calc_chr_cor_and_pc(cool100_A, ch, refA)
  resB <- calc_chr_cor_and_pc(cool100_B, ch, refB)

  comp_rows[[ch]] <- data.table(
    chr = ch,
    start = resA$bins$start,
    end   = resA$bins$end,
    gene_dens = sub_ref$gene_dens,
    PC_A056 = round(resA$pc, 4),
    PC_RB   = round(resB$pc, 4)
  )
  if (ch %in% c("A157_chr01", "A157_chr09")) {
    plaid_maps[[paste0(ch, "_A056")]] <- resA$cor_mat
    plaid_maps[[paste0(ch, "_RB")]]   <- resB$cor_mat
  }
}
comp_dt <- rbindlist(comp_rows)
comp_dt[!is.na(PC_A056) & !is.na(PC_RB), switch_class := fcase(
  PC_A056 > 0 & PC_RB > 0, "Conserved A",
  PC_A056 < 0 & PC_RB < 0, "Conserved B",
  PC_A056 < 0 & PC_RB > 0 & abs(PC_RB - PC_A056) >= 0.25, "B to A",
  PC_A056 > 0 & PC_RB < 0 & abs(PC_RB - PC_A056) >= 0.25, "A to B",
  default = "Weak / Stable"
)]
write_tsv_xlsx(comp_dt, file.path(DIR_TABLE, "04_全基因组100kb定相AB区室与切换分类表"), "Compartment_100kb")

comp_prop_dt <- rbindlist(list(
  comp_dt[!is.na(PC_A056), .(genotype = "A056", compartment = ifelse(PC_A056 >= 0, "Compartment A", "Compartment B"))][, .N, by = .(genotype, compartment)][, pct := round(100 * N / sum(N), 2)],
  comp_dt[!is.na(PC_RB),   .(genotype = "RB",   compartment = ifelse(PC_RB   >= 0, "Compartment A", "Compartment B"))][, .N, by = .(genotype, compartment)][, pct := round(100 * N / sum(N), 2)]
))
comp_sw_sum <- comp_dt[!is.na(switch_class), .N, by = switch_class][, pct := round(100 * N / sum(N), 2)]
write_tsv_xlsx(comp_prop_dt, file.path(DIR_TABLE, "05_全基因组AB区室占比汇总表"), "AB_proportions")
write_tsv_xlsx(comp_sw_sum,  file.path(DIR_TABLE, "06_品种间AB区室保守与切换比例表"), "AB_switching")
rm(cool100_A, cool100_B); gc()

cat("==== [3/7] 合并两品种 20 kb 平衡矩阵 + 统计互作类型 (DDI/PDI/PPI) 与 TAD/边界指标 (Fig. 3c,d) ====\n")
# 合并每个基因型的 3 个纠错重复 20 kb 平衡计数
build_merged_20k <- function(geno_nm) {
  sids <- manifest[true_genotype == geno_nm, server_lib_name]
  bins_ref <- NULL
  px_acc <- list()
  for (k in seq_along(sids)) {
    mc_f <- file.path(HIC_ROOT, "mcool_per_rep", paste0(sids[k], ".mcool"))
    cl <- read_cool_prefix(mc_f, "/resolutions/20000")
    if (is.null(bins_ref)) bins_ref <- cl$bins[, .(id, chrom, start, end)]
    b <- cl$bins; p <- cl$px
    # 仅保留同染色体互作加速内存处理
    keep_cis <- b$chrom[p$b1 + 1L] == b$chrom[p$b2 + 1L]
    p_cis <- p[keep_cis]
    bal <- p_cis$cnt * b$w[p_cis$b1 + 1L] * b$w[p_cis$b2 + 1L]
    ok <- !is.na(bal) & bal > 0
    px_acc[[k]] <- data.table(b1 = p_cis$b1[ok], b2 = p_cis$b2[ok], bal = bal[ok], raw = p_cis$cnt[ok])
  }
  px_m <- rbindlist(px_acc)[, .(bal = mean(bal), raw = sum(raw)), by = .(b1, b2)]
  list(bins = bins_ref, px = px_m)
}

m20_A <- build_merged_20k("A056")
m20_B <- build_merged_20k("RB")

# 统计显著互作环 (FitHiC2 q<0.05, native) 的 PPI / PDI / DDI 分类 (启动子定义为 TSS -3kb..+500bp)
prom_gr <- promoters(genes(txdb), upstream = 3000, downstream = 500)
classify_loops_ppi <- function(bedpe_path, geno_nm) {
  lp <- fread(bedpe_path, col.names = c("chr1", "s1", "e1", "chr2", "s2", "e2", "cnt", "qval"))
  g1 <- GRanges(lp$chr1, IRanges(lp$s1 + 1L, lp$e1))
  g2 <- GRanges(lp$chr2, IRanges(lp$s2 + 1L, lp$e2))
  p1 <- overlapsAny(g1, prom_gr)
  p2 <- overlapsAny(g2, prom_gr)
  lp[, loop_type := fcase(
    p1 & p2, "PPI",
    p1 | p2, "PDI",
    default = "DDI"
  )]
  lp[, genotype := geno_nm]
  lp
}
loops_A <- classify_loops_ppi(file.path(HIC_ROOT, "tad_loop_native/HiA056-0d.loops.q0.05.bedpe"), "A056")
loops_B <- classify_loops_ppi(file.path(HIC_ROOT, "tad_loop_native/HiRB-0d.loops.q0.05.bedpe"),   "RB")
ppi_prop_dt <- rbindlist(list(
  loops_A[, .N, by = .(genotype, loop_type)][, pct := round(100 * N / sum(N), 2)],
  loops_B[, .N, by = .(genotype, loop_type)][, pct := round(100 * N / sum(N), 2)]
))
write_tsv_xlsx(ppi_prop_dt, file.path(DIR_TABLE, "07_三维互作环PPI_PDI_DDI分类占比表"), "PPI_PDI_DDI")

# 基于 20 kb Z-score 绝缘曲线 (tad_score.bedgraph) 统一鉴定无深度偏倚的 TAD-like domains 与边界绝缘强度 (Boundary prominence)
call_insulation_tads <- function(bg_path, geno_nm) {
  ts <- fread(bg_path, col.names = c("chr", "start", "end", "ins_z"))
  setorder(ts, chr, start)
  bnds <- ts[, {
    n <- .N
    idx_keep <- integer(0); prom_v <- numeric(0)
    for (i in 4:(n - 3L)) {
      if (!is.na(ins_z[i]) && ins_z[i] == min(ins_z[(i - 2L):(i + 2L)], na.rm = TRUE)) {
        p_left  <- max(ins_z[(i - 3L):(i - 1L)], na.rm = TRUE) - ins_z[i]
        p_right <- max(ins_z[(i + 1L):(i + 3L)], na.rm = TRUE) - ins_z[i]
        prom    <- min(p_left, p_right)
        if (is.finite(prom) && prom >= 0.15) {
          idx_keep <- c(idx_keep, i)
          prom_v   <- c(prom_v, prom)
        }
      }
    }
    .(start = start[idx_keep], end = end[idx_keep], center = as.integer((start[idx_keep] + end[idx_keep]) / 2),
      ins_z = round(ins_z[idx_keep], 4), prominence = round(prom_v, 4))
  }, by = chr]
  bnds[, genotype := geno_nm]

  doms <- bnds[, {
    if (.N >= 2L) .(dom_start = center[1:(.N - 1L)], dom_end = center[2:.N])
    else .(dom_start = integer(0), dom_end = integer(0))
  }, by = chr]
  doms[, width := dom_end - dom_start]
  doms <- doms[width >= 60000L & width <= 2500000L]
  doms[, `:=`(genotype = geno_nm, log10_size = round(log10(width), 4))]
  list(ts = ts[, genotype := geno_nm], boundaries = bnds, domains = doms)
}

tad_A <- call_insulation_tads(file.path(HIC_ROOT, "tad_loop_native/HiA056-0d.tad_score.bedgraph"), "A056")
tad_B <- call_insulation_tads(file.path(HIC_ROOT, "tad_loop_native/HiRB-0d.tad_score.bedgraph"),   "RB")
all_domains_dt    <- rbindlist(list(tad_A$domains, tad_B$domains))
all_boundaries_dt <- rbindlist(list(tad_A$boundaries, tad_B$boundaries))
all_ins_tracks_dt <- rbindlist(list(tad_A$ts, tad_B$ts))

write_tsv_xlsx(all_domains_dt,    file.path(DIR_TABLE, "08_TAD_like结构域列表与尺度分布"), "TAD_domains")
write_tsv_xlsx(all_boundaries_dt, file.path(DIR_TABLE, "09_TAD边界列表与绝缘强度指标"),    "TAD_boundaries")

cat("==== [4/7] 提取代表性局部区域 (Chr01:53.5-60.5Mb & Chr09:22-27Mb) 20 kb 互作三角矩阵 (Fig. 3d) ====\n")
extract_local_tri <- function(m20, chr_nm, st_bp, en_bp, max_dist_bp = 2000000L, geno_nm = "A056") {
  b <- m20$bins[chrom == chr_nm & start >= st_bp & end <= en_bp]
  id_min <- min(b$id); id_max <- max(b$id)
  p <- m20$px[b1 >= id_min & b1 <= id_max & b2 >= id_min & b2 <= id_max]
  s1 <- m20$bins$start[p$b1 + 1L]; s2 <- m20$bins$start[p$b2 + 1L]
  dist_v <- s2 - s1
  keep <- dist_v >= 0L & dist_v <= max_dist_bp
  data.table(
    genotype = geno_nm, chr = chr_nm,
    s1 = s1[keep], s2 = s2[keep],
    x_mid = (s1[keep] + s2[keep]) / 2,
    y_dist = dist_v[keep],
    bal = p$bal[keep]
  )
}
local_tri_dt <- rbindlist(list(
  extract_local_tri(m20_A, "A157_chr01", 53500000L, 60500000L, 2000000L, "A056"),
  extract_local_tri(m20_B, "A157_chr01", 53500000L, 60500000L, 2000000L, "RB"),
  extract_local_tri(m20_A, "A157_chr09", 22000000L, 27000000L, 1800000L, "A056"),
  extract_local_tri(m20_B, "A157_chr09", 22000000L, 27000000L, 1800000L, "RB")
))

cat("==== [5/7] 计算高置信 TAD 边界 (±50 kb) vs 非边界对照区的 IgG 归一化四组学曲线与热图矩阵 (Fig. 3e) ====\n")
b_nat_A <- fread(file.path(HIC_ROOT, "tad_loop_native/HiA056-0d.tad_boundaries.bed"), select = 1:3, col.names = c("chr", "s", "e"))
b_nat_B <- fread(file.path(HIC_ROOT, "tad_loop_native/HiRB-0d.tad_boundaries.bed"),   select = 1:3, col.names = c("chr", "s", "e"))
u_bnd_gr <- reduce(GRanges(c(b_nat_A$chr, b_nat_B$chr), IRanges(c(b_nat_A$s, b_nat_B$s) + 1L, c(b_nat_A$e, b_nat_B$e))))
bnd_ctrs <- data.table(chr = as.character(seqnames(u_bnd_gr)), center = as.integer((start(u_bnd_gr) + end(u_bnd_gr)) / 2))
len_map <- setNames(chrom_sizes$len, chrom_sizes$chr)
bnd_ctrs <- bnd_ctrs[center > 60000L & center < len_map[chr] - 60000L]

dom_mid_dt <- unique(all_domains_dt[width >= 200000L, .(chr, center = as.integer((dom_start + dom_end) / 2))])
dom_mid_dt <- dom_mid_dt[center > 60000L & center < len_map[chr] - 60000L]
dom_mid_gr <- GRanges(dom_mid_dt$chr, IRanges(dom_mid_dt$center - 50000L, dom_mid_dt$center + 50000L))
non_bnd_ctrs <- dom_mid_dt[!overlapsAny(dom_mid_gr, u_bnd_gr)]
if (nrow(non_bnd_ctrs) > nrow(bnd_ctrs)) non_bnd_ctrs <- non_bnd_ctrs[sample(.N, nrow(bnd_ctrs))]

bw_pair <- function(p1, p2) (import.bw(file.path(DATA_ROOT, p1), as = "RleList") + import.bw(file.path(DATA_ROOT, p2), as = "RleList")) / 2
igg_A <- import.bw(file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_A056-nc.cpm.bw"), as = "RleList")
igg_B <- import.bw(file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_RB-nc.cpm.bw"),   as = "RleList")
rle_marks <- list(
  A056_ATAC     = bw_pair("02_ATAC_560/bw/A056-0d-1.cpm.bw",       "02_ATAC_560/bw/A056-0d-2.cpm.bw"),
  RB_ATAC       = bw_pair("02_ATAC_560/bw/RB-0d-1.cpm.bw",         "02_ATAC_560/bw/RB-0d-2.cpm.bw"),
  A056_H3K4me3  = bw_pair("01_CUTTag_560/bw/A056-4me-0d-1.cpm.bw", "01_CUTTag_560/bw/A056-4me-0d-2.cpm.bw"),
  RB_H3K4me3    = bw_pair("01_CUTTag_560/bw/RB-4me-0d-1.cpm.bw",   "01_CUTTag_560/bw/RB-4me-0d-2.cpm.bw"),
  A056_H3K27ac  = bw_pair("01_CUTTag_560/bw/A056-27ac-0d-1.cpm.bw","01_CUTTag_560/bw/A056-27ac-0d-2.cpm.bw"),
  RB_H3K27ac    = bw_pair("01_CUTTag_560/bw/RB-27ac-0d-1.cpm.bw",  "01_CUTTag_560/bw/RB-27ac-0d-2.cpm.bw"),
  A056_H3K27me3 = bw_pair("01_CUTTag_560/bw/A056-27me-0d-1.cpm.bw","01_CUTTag_560/bw/A056-27me-0d-2.cpm.bw"),
  RB_H3K27me3   = bw_pair("01_CUTTag_560/bw/RB-27me-0d-1.cpm.bw",  "01_CUTTag_560/bw/RB-27me-0d-2.cpm.bw")
)

calc_flank_mat <- function(rle_obj, chr_v, ctr_v, flank = 50000L, bin_w = 2000L) {
  nb <- as.integer(2L * flank / bin_w)
  out_m <- matrix(0, nrow = length(chr_v), ncol = nb)
  offs <- seq(-flank, flank - bin_w, by = bin_w)
  for (c_nm in unique(chr_v)) {
    idx <- which(chr_v == c_nm)
    clen <- len_map[[c_nm]]
    ctrs <- pmax(flank + 1L, pmin(ctr_v[idx], clen - flank))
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

ig_b_A <- calc_flank_mat(igg_A, bnd_ctrs$chr,     bnd_ctrs$center)
ig_b_B <- calc_flank_mat(igg_B, bnd_ctrs$chr,     bnd_ctrs$center)
ig_n_A <- calc_flank_mat(igg_A, non_bnd_ctrs$chr, non_bnd_ctrs$center)
ig_n_B <- calc_flank_mat(igg_B, non_bnd_ctrs$chr, non_bnd_ctrs$center)

bnd_curve_rows <- list()
bnd_hm_list    <- list()
pos_50k <- seq(-49, 49, by = 2)

for (mk in c("ATAC", "H3K4me3", "H3K27ac", "H3K27me3")) {
  as_lbl <- ifelse(mk == "ATAC", "ATAC-seq", mk)
  m_b_A <- (calc_flank_mat(rle_marks[[paste0("A056_", mk)]], bnd_ctrs$chr,     bnd_ctrs$center) + 0.05) / (rowMeans(ig_b_A) + 0.05)
  m_b_B <- (calc_flank_mat(rle_marks[[paste0("RB_",   mk)]], bnd_ctrs$chr,     bnd_ctrs$center) + 0.05) / (rowMeans(ig_b_B) + 0.05)
  m_n_A <- (calc_flank_mat(rle_marks[[paste0("A056_", mk)]], non_bnd_ctrs$chr, non_bnd_ctrs$center) + 0.05) / (rowMeans(ig_n_A) + 0.05)
  m_n_B <- (calc_flank_mat(rle_marks[[paste0("RB_",   mk)]], non_bnd_ctrs$chr, non_bnd_ctrs$center) + 0.05) / (rowMeans(ig_n_B) + 0.05)

  bnd_curve_rows[[length(bnd_curve_rows) + 1L]] <- data.table(
    assay = as_lbl, pos_kb = pos_50k,
    Boundary_A056    = round(colMeans(m_b_A), 4),
    Boundary_RB      = round(colMeans(m_b_B), 4),
    NonBoundary_A056 = round(colMeans(m_n_A), 4),
    NonBoundary_RB   = round(colMeans(m_n_B), 4)
  )

  ord_b <- order(rowMeans((m_b_A[, 22:29, drop = FALSE] + m_b_B[, 22:29, drop = FALSE]) / 2), decreasing = TRUE)
  ord_n <- order(rowMeans((m_n_A[, 22:29, drop = FALSE] + m_n_B[, 22:29, drop = FALSE]) / 2), decreasing = TRUE)
  bnd_hm_list[[as_lbl]] <- list(
    bnd_A056 = m_b_A[ord_b, , drop = FALSE],
    bnd_RB   = m_b_B[ord_b, , drop = FALSE],
    non_A056 = m_n_A[ord_n, , drop = FALSE],
    non_RB   = m_n_B[ord_n, , drop = FALSE],
    pos_kb   = pos_50k
  )
}
bnd_curves_dt <- rbindlist(bnd_curve_rows)
write_tsv_xlsx(bnd_curves_dt, file.path(DIR_TABLE, "10_TAD边界与非边界正负50kb四组学平均曲线"), "Boundary_vs_NonBoundary")
rm(rle_marks, igg_A, igg_B); gc()

cat("==== [6/7] 扫描 TAD 边界 vs 非边界对照区的植物保守 Motif 富集 (Fig. 3f) ====\n")
# 解析 combined_Ath_Stu.meme 并映射拟南芥 TF 基因名/家族
meme_lines <- readLines(file.path(DATA_ROOT, "05_Reference_and_Motif/combined_Ath_Stu.meme"))
motif_idx  <- grep("^MOTIF\\s+", meme_lines)
parsed_motifs <- list()

for (mi in seq_along(motif_idx)) {
  l0 <- motif_idx[mi]
  l1 <- if (mi < length(motif_idx)) motif_idx[mi + 1L] - 1L else length(meme_lines)
  hdr <- strsplit(trimws(meme_lines[l0]), "\\s+")[[1]]
  mid <- hdr[2]
  blk <- meme_lines[(l0 + 1L):l1]
  w_ln <- grep("^letter-probability matrix:", blk, value = TRUE)
  if (length(w_ln) == 0L) next
  w <- as.integer(sub(".*w=\\s*([0-9]+).*", "\\1", w_ln[1]))
  mat_start <- grep("^letter-probability matrix:", blk)[1] + 1L
  rows_txt <- blk[mat_start:(mat_start + w - 1L)]
  nums <- as.numeric(unlist(strsplit(trimws(rows_txt), "\\s+")))
  if (length(nums) != 4L * w) next
  pfm <- t(matrix(nums, ncol = 4L, byrow = TRUE))
  rownames(pfm) <- c("A", "C", "G", "T")
  # 信息量 IC (bits)
  ic <- sum(apply(pfm, 2, function(p) { p <- p[p > 0]; 2 + sum(p * log2(p)) }))
  parsed_motifs[[mid]] <- list(id = mid, w = w, ic = ic, pfm = pfm)
}

agi_keys <- intersect(names(parsed_motifs), keys(org.At.tair.db, keytype = "TAIR"))
sym_l <- mapIds(org.At.tair.db, keys = agi_keys, column = "SYMBOL", keytype = "TAIR", multiVals = "list")
sym_m <- vapply(sym_l, function(v) if (length(v) == 0 || all(is.na(v))) NA_character_ else as.character(v[1]), character(1))

infer_tf_family <- function(sym, id) {
  s <- toupper(ifelse(is.na(sym), id, sym))
  fcase(
    grepl("TCP", s),                        "TCP",
    grepl("BPC|BBR|GAGA", s),               "BPC/GAGA",
    grepl("DOF|CDF|OBP|DAG", s),            "DOF",
    grepl("MYB|CDC5", s),                   "MYB",
    grepl("WRKY", s),                       "WRKY",
    grepl("NAC|ANAC|VND|NST|SND|CUC", s),   "NAC",
    grepl("ERF|DREB|CBF|RAV|AP2|ANT|AIL",s),"ERF/AP2",
    grepl("BHLH|PIF|MYC|BIM|BEE|SPCH", s),  "bHLH",
    grepl("BZIP|ABF|TGA|HY5|GBF|VIP", s),   "bZIP",
    grepl("ARF", s),                        "ARF",
    grepl("GATA|HAN", s),                   "GATA",
    grepl("ATHB|PHB|PHV|REV|WOX|WUS|KNAT",s),"Homeobox",
    grepl("AGL|SEP|AP1|AP3|PI|SOC1|SVP", s),"MADS",
    grepl("SPL", s),                        "SBP",
    grepl("ZFP|AZF|STZ|IDD|STOP", s),       "C2H2",
    default = "Other TF"
  )
}

# 生成 IUPAC 共识序列函数
pfm_to_consensus <- function(pfm) {
  lets <- c("A", "C", "G", "T")
  paste(apply(pfm, 2, function(col) {
    mx <- max(col)
    if (mx >= 0.60) lets[which.max(col)]
    else {
      ord <- order(col, decreasing = TRUE)
      if (col[ord[1]] + col[ord[2]] >= 0.80) {
        pair <- paste(sort(lets[ord[1:2]]), collapse = "")
        switch(pair, AC="M", AG="R", AT="W", CG="S", CT="Y", GT="K", "N")
      } else "N"
    }
  }), collapse = "")
}

# 每个 TF 家族保留信息量充足的代表性非冗余 Motif (共 ~140 个代表性 PWM，保证全家族覆盖且高速精确扫描)
motif_meta <- rbindlist(lapply(parsed_motifs, function(m) {
  sym <- unname(sym_m[m$id])
  data.table(id = m$id, symbol = ifelse(is.na(sym), m$id, sym),
             family = infer_tf_family(sym, m$id), w = m$w, ic = m$ic,
             consensus = pfm_to_consensus(m$pfm))
}))
setorder(motif_meta, family, -ic)
motif_keep <- motif_meta[ic >= 7.0 & w >= 6L & w <= 30L, head(.SD, 10L), by = family]

fa <- FaFile(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.fa"))
open(fa)
seq_bnd  <- getSeq(fa, GRanges(bnd_ctrs$chr,     IRanges(bnd_ctrs$center     - 2500L, bnd_ctrs$center     + 2499L)))
seq_ctrl <- getSeq(fa, GRanges(non_bnd_ctrs$chr, IRanges(non_bnd_ctrs$center - 2500L, non_bnd_ctrs$center + 2499L)))
close(fa)

# 用 NNNNNNNNNN 拼接加速初筛，并对全部代表性 Motif 逐窗口精确统计命中率做双侧/单侧 Fisher 检验
concat_bnd  <- DNAString(paste(as.character(seq_bnd),  collapse = "NNNNNNNNNN"))
concat_ctrl <- DNAString(paste(as.character(seq_ctrl), collapse = "NNNNNNNNNN"))

motif_res_rows <- list()
for (r_i in seq_len(nrow(motif_keep))) {
  mk_row <- motif_keep[r_i]
  pfm <- parsed_motifs[[mk_row$id]]$pfm
  pwm <- log2((pfm + 0.005) / c(0.3323, 0.1677, 0.1677, 0.3323))
  pwm_rc <- reverseComplement(pwm)

  c_b <- countPWM(pwm, concat_bnd,  min.score = "85%") + countPWM(pwm_rc, concat_bnd,  min.score = "85%")
  c_n <- countPWM(pwm, concat_ctrl, min.score = "85%") + countPWM(pwm_rc, concat_ctrl, min.score = "85%")
  if (c_b + c_n < 30L) next

  fc_hits <- ((c_b + 1) / length(seq_bnd)) / ((c_n + 1) / length(seq_ctrl))
  pval <- poisson.test(c(c_b, c_n), T = c(length(seq_bnd), length(seq_ctrl)), alternative = "greater")$p.value

  motif_res_rows[[length(motif_res_rows) + 1L]] <- data.table(
    motif_id = mk_row$id,
    tf_symbol = mk_row$symbol,
    tf_family = mk_row$family,
    consensus = mk_row$consensus,
    boundary_hits = c_b,
    nonboundary_hits = c_n,
    hits_per_kb_boundary = round(c_b / (length(seq_bnd) * 5), 4),
    hits_per_kb_nonboundary = round(c_n / (length(seq_ctrl) * 5), 4),
    fold_enrichment = round(fc_hits, 4),
    pvalue = pval
  )
}
motif_enrich_dt <- rbindlist(motif_res_rows)
motif_enrich_dt[, fdr := p.adjust(pvalue, method = "BH")]
setorder(motif_enrich_dt, pvalue, -fold_enrichment)
write_tsv_xlsx(motif_enrich_dt, file.path(DIR_TABLE, "11_TAD边界植物TF_Motif富集结果表"), "Boundary_Motifs")

cat("==== [7/7] 计算染色质环 APA 矩阵 (±100 kb) 与 Loop 锚点活性染色质/基因表达富集 (Fig. 3g) ====\n")
# 计算 ±100 kb (11 × 11 bins at 20 kb) O/E 聚合峰矩阵 (仅取间距 >= 140 kb [7 bins] 的远端环以防主对角线污染左下角)
calc_apa <- function(m20, loops_dt, geno_nm) {
  b <- m20$bins
  p <- m20$px
  # 按染色体计算距离期望曲线 mu(d) 并构建稀疏 O/E 查找表
  apa_sum <- matrix(0, 11L, 11L)
  n_valid_loops <- 0L

  lp_far <- loops_dt[(s2 - s1) >= 140000L & (s2 - s1) <= 2000000L]
  for (ch in unique(lp_far$chr1)) {
    sub_b <- b[chrom == ch]
    id0 <- min(sub_b$id); nb <- nrow(sub_b)
    sub_p <- p[b1 >= id0 & b1 < id0 + nb & b2 >= id0 & b2 < id0 + nb]
    i1 <- sub_p$b1 - id0 + 1L; i2 <- sub_p$b2 - id0 + 1L
    d_v <- i2 - i1
    # 距离期望均值 (按总可用 bin 对数归一化)
    max_d <- min(nb - 1L, 120L)
    mu_d <- numeric(max_d + 1L)
    sub_d_dt <- data.table(d = d_v, bal = sub_p$bal)[d <= max_d, .(s = sum(bal)), by = d]
    mu_d[sub_d_dt$d + 1L] <- sub_d_dt$s / (nb - sub_d_dt$d)

    M_oe <- matrix(0, nb, nb)
    keep_d <- d_v <= max_d & mu_d[pmin(d_v, max_d) + 1L] > 0
    oe_vals <- sub_p$bal[keep_d] / mu_d[d_v[keep_d] + 1L]
    M_oe[cbind(i1[keep_d], i2[keep_d])] <- oe_vals
    M_oe[cbind(i2[keep_d], i1[keep_d])] <- oe_vals

    sub_lp <- lp_far[chr1 == ch]
    b1_idx <- as.integer(sub_lp$s1 / 20000L) + 1L
    b2_idx <- as.integer(sub_lp$s2 / 20000L) + 1L
    ok_lp <- b1_idx >= 6L & b1_idx <= nb - 5L & b2_idx >= 6L & b2_idx <= nb - 5L
    for (li in which(ok_lp)) {
      r_c <- b1_idx[li]; c_c <- b2_idx[li]
      patch <- M_oe[(r_c - 5L):(r_c + 5L), (c_c - 5L):(c_c + 5L)]
      if (sum(patch > 0) >= 20L) {
        apa_sum <- apa_sum + patch
        n_valid_loops <- n_valid_loops + 1L
      }
    }
  }
  apa_mean <- apa_sum / max(1L, n_valid_loops)
  # 标准 Juicer APA 指标: Center = [6,6]; Lower-left 3x3 = rows 9:11, cols 1:3; Four corners background
  ctr <- apa_mean[6, 6]
  ll  <- as.vector(apa_mean[9:11, 1:3])
  bg_corners <- c(as.vector(apa_mean[1:3, 1:3]), as.vector(apa_mean[1:3, 9:11]),
                  as.vector(apa_mean[9:11, 1:3]), as.vector(apa_mean[9:11, 9:11]))
  p2ll   <- ctr / mean(ll)
  apa_sc <- ctr / mean(bg_corners)
  z_sc   <- (ctr - mean(ll)) / max(sd(ll), 1e-4)

  list(
    genotype = geno_nm,
    n_loops  = n_valid_loops,
    mat      = apa_mean,
    APA      = round(apa_sc, 2),
    P2LL     = round(p2ll, 2),
    Zscore   = round(z_sc, 2)
  )
}

apa_A <- calc_apa(m20_A, loops_A, "A056")
apa_B <- calc_apa(m20_B, loops_B, "RB")
apa_summary_dt <- data.table(
  genotype = c("A056", "RB"),
  distal_loops_tested = c(apa_A$n_loops, apa_B$n_loops),
  APA_score = c(apa_A$APA, apa_B$APA),
  P2LL = c(apa_A$P2LL, apa_B$P2LL),
  Z_score = c(apa_A$Zscore, apa_B$Zscore)
)
write_tsv_xlsx(apa_summary_dt, file.path(DIR_TABLE, "12_染色质环APA聚合峰统计指标表"), "Loop_APA")
rm(m20_A, m20_B); gc()

# 高置信顺式调控环 (q < 1e-3, 40-500 kb) 锚点对四组学峰集的富集检验 (对比有效可比对基因组 20 kb bins)
si20 <- Seqinfo(seqnames = chrom_sizes$chr, seqlengths = chrom_sizes$len)
bins20_all <- tileGenome(si20, tilewidth = 20000L, cut.last.tile.in.chrom = TRUE)
comp_valid <- comp_dt[!is.na(PC_A056) & !is.na(PC_RB)]
bins20_gr  <- bins20_all[overlapsAny(bins20_all, GRanges(comp_valid$chr, IRanges(comp_valid$start + 1L, comp_valid$end)))]

anchor_enrich_rows <- list()
for (gv in c("A056", "RB")) {
  lp_raw <- if (gv == "A056") loops_A else loops_B
  lp_g   <- lp_raw[qval < 1e-3 & (s2 - s1) >= 40000L & (s2 - s1) <= 500000L]
  anc_gr <- unique(c(GRanges(lp_g$chr1, IRanges(lp_g$s1 + 1L, lp_g$e1)),
                     GRanges(lp_g$chr2, IRanges(lp_g$s2 + 1L, lp_g$e2))))
  is_anc <- overlapsAny(bins20_gr, anc_gr)

  for (mk in c("H3K4me3", "H3K27ac", "ATAC", "H3K27me3")) {
    pk_gr <- to_gr(cs_obj$final_anno[[paste0(gv, "_", mk)]])
    has_pk <- overlapsAny(bins20_gr, pk_gr)
    tb <- table(factor(is_anc, levels = c(TRUE, FALSE)), factor(has_pk, levels = c(TRUE, FALSE)))
    ft <- fisher.test(tb)
    p_anc <- mean(has_pk[is_anc])
    p_bg  <- mean(has_pk[!is_anc])
    anchor_enrich_rows[[length(anchor_enrich_rows) + 1L]] <- data.table(
      genotype = gv,
      assay = ifelse(mk == "ATAC", "ATAC-seq", mk),
      anchor_bins = sum(is_anc),
      anchor_overlap_pct = round(100 * p_anc, 2),
      bg_overlap_pct     = round(100 * p_bg, 2),
      fold_enrichment    = round(p_anc / p_bg, 3),
      odds_ratio         = round(as.numeric(ft$estimate), 3),
      ci_low             = round(ft$conf.int[1], 3),
      ci_high            = round(ft$conf.int[2], 3),
      pvalue             = ft$p.value
    )
  }
}
anchor_enrich_dt <- rbindlist(anchor_enrich_rows)
write_tsv_xlsx(anchor_enrich_dt, file.path(DIR_TABLE, "13_染色质环锚点表观特征富集检验表"), "Loop_anchor_enrichment")

# 锚定活性染色质环的基因表达水平对比 (Loop + Active mark vs Loop without Active vs Non-looped)
tpm_dt <- fread(file.path(DATA_ROOT, "04_RNA_0d/counts_tpm/RNA_0d_TPM_matrix.tsv"))
tpm_g <- tpm_dt[, .(gene_id = Gene_ID,
                    A056 = (`A056-0d-1` + `A056-0d-2` + `A056-0d-3`) / 3,
                    RB   = (`RB-0d-1`   + `RB-0d-2`   + `RB-0d-3`) / 3)]
g_prom <- promoters(genes(txdb), upstream = 2000, downstream = 500)
loop_expr_rows <- list()
for (gv in c("A056", "RB")) {
  lp_g <- if (gv == "A056") loops_A else loops_B
  anc_gr <- unique(c(GRanges(lp_g$chr1, IRanges(lp_g$s1 + 1L, lp_g$e1)),
                     GRanges(lp_g$chr2, IRanges(lp_g$s2 + 1L, lp_g$e2))))
  act_gr <- c(to_gr(cs_obj$final_anno[[paste0(gv, "_H3K4me3")]]),
              to_gr(cs_obj$final_anno[[paste0(gv, "_H3K27ac")]]))
  in_anc <- overlapsAny(g_prom, anc_gr)
  in_act <- overlapsAny(g_prom, act_gr)
  cls <- fcase(
    in_anc & in_act,  "Active-looped",
    in_anc & !in_act, "Unmarked-looped",
    default =         "Non-looped"
  )
  dt_e <- data.table(gene_id = names(g_prom), genotype = gv, loop_group = cls)
  dt_e <- merge(dt_e, tpm_g[, .(gene_id, tpm = get(gv))], by = "gene_id")
  dt_e[, log2_tpm := round(log2(tpm + 1), 4)]
  loop_expr_rows[[gv]] <- dt_e
}
loop_expr_dt <- rbindlist(loop_expr_rows)
loop_expr_sum <- loop_expr_dt[, .(
  n_genes = .N,
  median_log2TPM = round(median(log2_tpm), 3),
  mean_log2TPM   = round(mean(log2_tpm), 3)
), by = .(genotype, loop_group)]
write_tsv_xlsx(loop_expr_sum, file.path(DIR_TABLE, "14_染色质环锚定基因表达水平统计表"), "Loop_gene_expression")

saveRDS(list(
  cor_hic = cor_hic_mat,
  pca_hic = pca_hic_dt,
  ps_curve = ps_curve_dt,
  comp_dt = comp_dt,
  comp_prop = comp_prop_dt,
  comp_sw_sum = comp_sw_sum,
  plaid_maps = plaid_maps,
  ppi_prop = ppi_prop_dt,
  domains = all_domains_dt,
  boundaries = all_boundaries_dt,
  ins_tracks = all_ins_tracks_dt,
  local_tri = local_tri_dt,
  bnd_curves = bnd_curves_dt,
  bnd_hm = bnd_hm_list,
  motif_enrich = motif_enrich_dt,
  apa_A = apa_A,
  apa_B = apa_B,
  apa_summary = apa_summary_dt,
  anchor_enrich = anchor_enrich_dt,
  loop_expr = loop_expr_dt
), file.path(DIR_CACHE, "fig3_all_data.rds"))

cat("==== Fig. 3 与 Fig. S3 全套底层数据计算完成! ====\n")
print(comp_prop_dt)
print(comp_sw_sum)
print(apa_summary_dt)
print(anchor_enrich_dt)
print(head(motif_enrich_dt, 12))
