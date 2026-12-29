#!/usr/bin/env Rscript
# ==============================================================================
# 02_calc_clean_noncoding_abc_catalog.R — 零启动子与零外显子污染的纯净非编码远端活性增强子 ABC 全分母建模与剂量效应检验
# 多组学定量校准模块 M1：重构纯净非编码远端活性增强子 ABC 目录（含二次复审 5 项修补）
#
# 核心方法学与二次复审闭环设计:
#   1. [零重叠几何构建]:
#      - 区分“近端/外显子竞争元件 (comp_clean)”与“非编码远端候选元件 (dist_clean)”：
#        对原始不重叠外显子及有向启动子 TSS [-2,000 bp, +1,000 bp] 的非编码窄峰扩展 ±250 bp，
#        利用 GenomicRanges::setdiff 在相邻外显子/启动子边界处安全裁剪侧翼 (保留 >=250 bp 且含
#        原始峰的区间) 并二次 reduce() 合并，确保候选池内部 0 自重叠、跨池 0 重叠、不误杀邻近窄峰、
#        不拆散 1-250 bp 微偏移同源共享峰。
#   2. [完整无偏 ABC 分母]:
#      - 严格遵循 EngreitzLab 官方 ABC 模型 (Fulco et al. 2019; predictor.py)，靶基因 (±200 kb)
#        ABC 分母同时包含自身核心启动子、comp_clean 近端/外显子竞争元件与 dist_clean 远端元件。
#   3. [分类独立分位数归一化 (separate_promoters = TRUE)]:
#      - 严格遵循官方 neighborhoods.py (L404)，对“核心启动子池”、“近端/外显子竞争池”与
#        “非编码远端候选池”分别独立执行跨品种对称分位数归一化，彻底消除 RB 外显子峰数量不对称
#        对远端增强子分位排名的压制。
#   4. [分品种自身表观准入 + 定量去残余污染]:
#      - 各品种独立判定活性增强子准入 (不因对方品种的修饰变化而连坐抹杀状态转换增强子)：
#        要求该品种有 ATAC/H3K27ac 定稿峰、零该品种 H3K4me3 定稿峰、零该品种 H3K27me3 定稿域、
#        局部低残余甲基化 (H3K4me3 <= 0.55 CPM 或 H3K27ac > H3K4me3)，且对 Intronic 内含子元件
#        额外要求低转录通读渗漏 (局部 RNA-seq <= 0.25 CPM)，彻底清除宿主基因 5' 延伸残余。
#   5. [无分母对撞偏倚的累积远端输入剂量 & 缓存编号 100% 同步]:
#      - 07 表主指标直接统计表达基因 ±200 kb 内无分母阈值截断的纯净远端增强子累积输入
#        Sum(A_e * C_{e,G}) 五档梯度 (0, Q1-Q4)，消除 ABC>=0.020 分母含启动子导致的对撞凹陷偏倚，
#        同时在附表保留 ABC>=0.020 阳性子集 Q1-Q4 梯度；同步刷新 shared_ep 等槽位杜绝新旧编号混血。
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
RES_ROOT  <- POTATO_RES
CS_ROOT   <- file.path(RES_ROOT, "00_ChIPseeker_注释")
F4_ROOT   <- file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合")
OUT_ROOT  <- file.path(RES_ROOT, "05_Fig5_保守增强子ABC预测与筛选")
DIR_CACHE <- file.path(OUT_ROOT, "缓存")
DIR_TABLE <- file.path(OUT_ROOT, "数据")
DIR_BAK   <- file.path(OUT_ROOT, "_archive_pre_M1_audit")

write_tsv_xlsx <- function(dt, prefix_path, sheet = "data", extra_sheets = NULL) {
  dir.create(dirname(prefix_path), recursive = TRUE, showWarnings = FALSE)
  tmp_tsv  <- tempfile(fileext = ".tsv")
  tmp_xlsx <- tempfile(fileext = ".xlsx")
  fwrite(dt, tmp_tsv, sep = "\t", quote = FALSE, na = "")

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
  file.copy(tmp_tsv,  paste0(prefix_path, ".tsv"),  overwrite = TRUE)
  file.copy(tmp_xlsx, paste0(prefix_path, ".xlsx"), overwrite = TRUE)
  unlink(c(tmp_tsv, tmp_xlsx))
}

save_rds_atomic <- function(obj, target_path) {
  dir.create(dirname(target_path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = "rds_m1v2_", fileext = ".rds")
  saveRDS(obj, tmp)
  ok <- file.copy(tmp, target_path, overwrite = TRUE)
  unlink(tmp)
  if (!ok) stop("写入 RDS 失败: ", target_path)
}

cat("==== [0/6] 校验原始备份目录 _archive_pre_M1_audit/ ====\n")
if (!dir.exists(DIR_BAK)) {
  dir.create(file.path(DIR_BAK, "缓存"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(DIR_BAK, "数据"), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(file.path(DIR_CACHE, "fig5_all_data.rds"))) {
    file.copy(file.path(DIR_CACHE, "fig5_all_data.rds"),
              file.path(DIR_BAK, "缓存/fig5_all_data.rds"), overwrite = FALSE)
  }
  old_tabs <- list.files(DIR_TABLE, full.names = TRUE)
  if (length(old_tabs) > 0L) file.copy(old_tabs, file.path(DIR_BAK, "数据"), overwrite = FALSE)
  if (file.exists(file.path(CS_ROOT, "缓存/lit_inspired_modules.rds"))) {
    file.copy(file.path(CS_ROOT, "缓存/lit_inspired_modules.rds"),
              file.path(DIR_BAK, "缓存/lit_inspired_modules_pre_M1.rds"), overwrite = FALSE)
  }
}
# 始终从最早原始备份读取未改动前的基准槽位，保证脚本可幂等重跑
f5_orig <- readRDS(file.path(DIR_BAK, "缓存/fig5_all_data.rds"))
txdb    <- loadDb(file.path(CS_ROOT, "缓存/TxDb_A6-26.sqlite"))
cs_obj  <- readRDS(file.path(CS_ROOT, "缓存/chipseeker_0d_all.rds"))
f4_obj  <- readRDS(file.path(F4_ROOT, "缓存/fig4_all_data.rds"))

chrom_sizes <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                     header = FALSE, col.names = c("chr", "len"))
len_map <- setNames(chrom_sizes$len, chrom_sizes$chr)
si_ref  <- Seqinfo(seqnames = chrom_sizes$chr, seqlengths = chrom_sizes$len)
to_gr   <- function(dt) GRanges(as.character(dt$chr), IRanges(as.integer(dt$start), as.integer(dt$end)), seqinfo = si_ref)

cat("\n==== [1/6] 构建零重叠双池体系：近端/外显子竞争池 (分母) + 边界裁剪非编码远端池 ====\n")
genes_gr <- suppressWarnings(genes(txdb))
seqlevels(genes_gr) <- chrom_sizes$chr
seqinfo(genes_gr)   <- si_ref
genes_unstr <- genes_gr; strand(genes_unstr) <- "*"

exons_gr <- reduce(suppressWarnings(exons(txdb)))
strand(exons_gr) <- "*"; exons_gr <- reduce(exons_gr)

deg_dt <- copy(as.data.table(f4_obj$deg_dt))
deg_dt[, tss := ifelse(strand == "+", start, end)]

# 1. 靶基因自身核心启动子 (有向 [-750 bp, +500 bp])
prom_self_gr <- trim(suppressWarnings(GRanges(
  deg_dt$chr,
  IRanges(ifelse(deg_dt$strand == "+", pmax(1L, deg_dt$start - 750L),  pmax(1L, deg_dt$end - 500L)),
          ifelse(deg_dt$strand == "+", pmin(len_map[deg_dt$chr], deg_dt$start + 500L), pmin(len_map[deg_dt$chr], deg_dt$end + 750L))),
  strand = "*", seqinfo = si_ref
)))

# 2. 全基因组有向宽启动子禁区 (有向 TSS [-2,000 bp, +1,000 bp]) + 全部外显子禁区
prom_excl_2k1k <- trim(suppressWarnings(promoters(genes_gr, upstream = 2000L, downstream = 1000L)))
strand(prom_excl_2k1k) <- "*"; prom_excl_2k1k <- reduce(prom_excl_2k1k)
forbid_gr <- reduce(c(exons_gr, prom_excl_2k1k))

pA_gr <- reduce(c(to_gr(cs_obj$final_anno$A056_ATAC), to_gr(cs_obj$final_anno$A056_H3K27ac)))
pB_gr <- reduce(c(to_gr(cs_obj$final_anno$RB_ATAC),   to_gr(cs_obj$final_anno$RB_H3K27ac)))
raw_cre_gr <- reduce(c(pA_gr, pB_gr))

is_raw_forbid <- overlapsAny(raw_cre_gr, forbid_gr)

# 池 A (非编码远端候选池 dist_clean): 原始窄峰不碰外显子/启动子 -> 扩展 ±250 bp -> setdiff 安全裁剪侧翼 -> 二次 reduce 合并
dist_raw <- raw_cre_gr[!is_raw_forbid]
dmid     <- as.integer((start(dist_raw) + end(dist_raw)) / 2)
dist_exp <- reduce(GRanges(
  seqnames(dist_raw),
  IRanges(pmin(start(dist_raw), pmax(1L, dmid - 250L)),
          pmax(end(dist_raw),   pmin(len_map[as.character(seqnames(dist_raw))], dmid + 250L))),
  seqinfo = si_ref
))
dist_clean <- GenomicRanges::setdiff(dist_exp, forbid_gr, ignore.strand = TRUE)
dist_clean <- dist_clean[width(dist_clean) >= 250L & overlapsAny(dist_clean, dist_raw)]
dist_clean <- reduce(dist_clean)

# 池 B (近端/外显子竞争池 comp_clean): 仅用于完整 ABC 分母，减去 dist_clean 确保全基因组 0 重叠
comp_raw <- raw_cre_gr[is_raw_forbid]
cmid     <- as.integer((start(comp_raw) + end(comp_raw)) / 2)
comp_exp <- reduce(GRanges(
  seqnames(comp_raw),
  IRanges(pmin(start(comp_raw), pmax(1L, cmid - 250L)),
          pmax(end(comp_raw),   pmin(len_map[as.character(seqnames(comp_raw))], cmid + 250L))),
  seqinfo = si_ref
))
comp_clean <- GenomicRanges::setdiff(comp_exp, dist_clean, ignore.strand = TRUE)
comp_clean <- comp_clean[width(comp_clean) >= 150L]

# 严格几何不重叠硬断言
ov_dc_self <- findOverlaps(dist_clean, dist_clean)
stopifnot(
  sum(queryHits(ov_dc_self) < subjectHits(ov_dc_self)) == 0L,
  sum(overlapsAny(dist_clean, comp_clean)) == 0L,
  sum(overlapsAny(dist_clean, exons_gr)) == 0L,
  sum(overlapsAny(dist_clean, prom_excl_2k1k)) == 0L
)

cat("\n==== [2/6] 提取信号并按官方规范执行分类独立分位数归一化 (separate_promoters = TRUE) ====\n")
bw_pair <- function(p1, p2) {
  (import.bw(file.path(DATA_ROOT, p1), as = "RleList") +
   import.bw(file.path(DATA_ROOT, p2), as = "RleList")) / 2
}
rle_atac_A <- bw_pair("02_ATAC_560/bw/A056-0d-1.cpm.bw",        "02_ATAC_560/bw/A056-0d-2.cpm.bw")
rle_atac_B <- bw_pair("02_ATAC_560/bw/RB-0d-1.cpm.bw",          "02_ATAC_560/bw/RB-0d-2.cpm.bw")
rle_ac_A   <- bw_pair("01_CUTTag_560/bw/A056-27ac-0d-1.cpm.bw", "01_CUTTag_560/bw/A056-27ac-0d-2.cpm.bw")
rle_ac_B   <- bw_pair("01_CUTTag_560/bw/RB-27ac-0d-1.cpm.bw",   "01_CUTTag_560/bw/RB-27ac-0d-2.cpm.bw")
rle_k4_A   <- bw_pair("01_CUTTag_560/bw/A056-4me-0d-1.cpm.bw",  "01_CUTTag_560/bw/A056-4me-0d-2.cpm.bw")
rle_k4_B   <- bw_pair("01_CUTTag_560/bw/RB-4me-0d-1.cpm.bw",    "01_CUTTag_560/bw/RB-4me-0d-2.cpm.bw")
rle_rna_A  <- (import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/A056-0d-1.cpm.bw"), as = "RleList") +
               import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/A056-0d-2.cpm.bw"), as = "RleList") +
               import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/A056-0d-3.cpm.bw"), as = "RleList")) / 3
rle_rna_B  <- (import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/RB-0d-1.cpm.bw"),   as = "RleList") +
               import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/RB-0d-2.cpm.bw"),   as = "RleList") +
               import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/RB-0d-3.cpm.bw"),   as = "RleList")) / 3

si_bw <- Seqinfo(seqnames = names(rle_atac_A), seqlengths = elementNROWS(rle_atac_A))
prep_bw_gr <- function(g) { strand(g) <- "*"; seqlevels(g) <- names(rle_atac_A); seqinfo(g) <- si_bw; g }
dc_bw <- prep_bw_gr(dist_clean)
cc_bw <- prep_bw_gr(comp_clean)
pr_bw <- prep_bw_gr(prom_self_gr)

qnorm_two <- function(v1, v2) {
  r1 <- rank(v1, ties.method = "min")
  r2 <- rank(v2, ties.method = "min")
  avg_sorted <- (sort(v1) + sort(v2)) / 2
  list(a = avg_sorted[r1], b = avg_sorted[r2])
}

# 三类功能池分别独立做对称分位数归一化，互不扭曲分位数分布
qn_at_dc <- qnorm_two(binnedAverage(dc_bw, rle_atac_A, "v")$v, binnedAverage(dc_bw, rle_atac_B, "v")$v)
qn_ac_dc <- qnorm_two(binnedAverage(dc_bw, rle_ac_A,   "v")$v, binnedAverage(dc_bw, rle_ac_B,   "v")$v)

qn_at_cc <- qnorm_two(binnedAverage(cc_bw, rle_atac_A, "v")$v, binnedAverage(cc_bw, rle_atac_B, "v")$v)
qn_ac_cc <- qnorm_two(binnedAverage(cc_bw, rle_ac_A,   "v")$v, binnedAverage(cc_bw, rle_ac_B,   "v")$v)

qn_at_pr <- qnorm_two(binnedAverage(pr_bw, rle_atac_A, "v")$v, binnedAverage(pr_bw, rle_atac_B, "v")$v)
qn_ac_pr <- qnorm_two(binnedAverage(pr_bw, rle_ac_A,   "v")$v, binnedAverage(pr_bw, rle_ac_B,   "v")$v)

deg_dt[, `:=`(
  Prom_Act_A056 = sqrt(pmax(0, qn_at_pr$a) * pmax(0, qn_ac_pr$a)),
  Prom_Act_RB   = sqrt(pmax(0, qn_at_pr$b) * pmax(0, qn_ac_pr$b))
)]

# 构建非编码远端候选表 (Enh_00001 .. Enh_N) 与分品种自身表观准入标记
k4_A_gr <- to_gr(cs_obj$final_anno$A056_H3K4me3)
k4_B_gr <- to_gr(cs_obj$final_anno$RB_H3K4me3)
me_A_gr <- to_gr(cs_obj$final_anno$A056_H3K27me3)
me_B_gr <- to_gr(cs_obj$final_anno$RB_H3K27me3)

is_intro_dc <- overlapsAny(dist_clean, genes_unstr)
k4_cpm_A    <- binnedAverage(dc_bw, rle_k4_A,  "v")$v
k4_cpm_B    <- binnedAverage(dc_bw, rle_k4_B,  "v")$v
rna_cpm_A   <- binnedAverage(dc_bw, rle_rna_A, "v")$v
rna_cpm_B   <- binnedAverage(dc_bw, rle_rna_B, "v")$v
ov_k4_A     <- overlapsAny(dist_clean, k4_A_gr)
ov_k4_B     <- overlapsAny(dist_clean, k4_B_gr)
ov_me_A     <- overlapsAny(dist_clean, me_A_gr)
ov_me_B     <- overlapsAny(dist_clean, me_B_gr)
has_pk_A    <- overlapsAny(dist_clean, pA_gr)
has_pk_B    <- overlapsAny(dist_clean, pB_gr)

# 分品种自身准入条件：有该品种开放/乙酰化峰 + 无该品种K4me3峰 + 无该品种K27me3域 + 低残余K4me3 + 内含子低RNA通读
valid_enh_A <- has_pk_A & (!ov_k4_A) & (!ov_me_A) & (k4_cpm_A <= 0.55 | qn_ac_dc$a > k4_cpm_A) & (!is_intro_dc | rna_cpm_A <= 0.25)
valid_enh_B <- has_pk_B & (!ov_k4_B) & (!ov_me_B) & (k4_cpm_B <= 0.55 | qn_ac_dc$b > k4_cpm_B) & (!is_intro_dc | rna_cpm_B <= 0.25)

distal_dt <- data.table(
  enh_id         = sprintf("Enh_%05d", seq_along(dist_clean)),
  pool_type      = "Clean_Distal",
  enhancer_class = ifelse(is_intro_dc, "Intronic", "Intergenic"),
  chr            = as.character(seqnames(dist_clean)),
  start          = start(dist_clean),
  end            = end(dist_clean),
  mid            = as.integer((start(dist_clean) + end(dist_clean)) / 2),
  in_A056_peak   = has_pk_A,
  in_RB_peak     = has_pk_B,
  valid_enh_A056 = valid_enh_A,
  valid_enh_RB   = valid_enh_B,
  ov_K4me3_A056  = ov_k4_A,
  ov_K4me3_RB    = ov_k4_B,
  ov_K27me3_A056 = ov_me_A,
  ov_K27me3_RB   = ov_me_B,
  ATAC_A056      = round(qn_at_dc$a, 4),
  ATAC_RB        = round(qn_at_dc$b, 4),
  H3K27ac_A056   = round(qn_ac_dc$a, 4),
  H3K27ac_RB     = round(qn_ac_dc$b, 4),
  H3K4me3_A056   = round(k4_cpm_A, 4),
  H3K4me3_RB     = round(k4_cpm_B, 4),
  RNA_bleed_A056 = round(rna_cpm_A, 4),
  RNA_bleed_RB   = round(rna_cpm_B, 4),
  Act_A056       = round(sqrt(pmax(0, qn_at_dc$a) * pmax(0, qn_ac_dc$a)), 4),
  Act_RB         = round(sqrt(pmax(0, qn_at_dc$b) * pmax(0, qn_ac_dc$b)), 4)
)

comp_dt <- data.table(
  enh_id         = sprintf("Comp_%05d", seq_along(comp_clean)),
  pool_type      = "Proximal_Exonic_Competitor",
  enhancer_class = "Excluded_Competitor",
  chr            = as.character(seqnames(comp_clean)),
  start          = start(comp_clean),
  end            = end(comp_clean),
  mid            = as.integer((start(comp_clean) + end(comp_clean)) / 2),
  in_A056_peak   = overlapsAny(comp_clean, pA_gr),
  in_RB_peak     = overlapsAny(comp_clean, pB_gr),
  valid_enh_A056 = FALSE,
  valid_enh_RB   = FALSE,
  Act_A056       = round(sqrt(pmax(0, qn_at_cc$a) * pmax(0, qn_ac_cc$a)), 4),
  Act_RB         = round(sqrt(pmax(0, qn_at_cc$b) * pmax(0, qn_ac_cc$b)), 4)
)

elem_all_dt <- rbindlist(list(distal_dt, comp_dt), fill = TRUE)
cat(sprintf("  纯净远端候选池: %d 个 | 分品种有效准入: A056=%d (中位Act=%.3f), RB=%d (中位Act=%.3f), 双品种共同准入=%d\n",
            nrow(distal_dt), sum(distal_dt$valid_enh_A056), median(distal_dt[valid_enh_A056 == TRUE]$Act_A056),
            sum(distal_dt$valid_enh_RB), median(distal_dt[valid_enh_RB == TRUE]$Act_RB),
            sum(distal_dt$valid_enh_A056 & distal_dt$valid_enh_RB)))

cat("\n==== [3/6] 加载 10-kb 纠错 Hi-C 矩阵并在完整分母下计算 ABC 分数 (±200 kb) ====\n")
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
  pl_a   <- as.numeric(coef(fit_pl)[1])
  pl_gam <- -as.numeric(coef(fit_pl)[2])
  pl_bin <- numeric(26L)
  pl_bin[d_tab$d + 1L] <- d_tab$mean_c
  list(bins = bins_ref, px = px_m[b2 > b1 & (b2 - b1) <= 25L],
       pl_a = pl_a, pl_gam = pmax(0.85, pl_gam), pl_bin = pl_bin, decay_dt = d_tab)
}

h10_A <- load_hic10_geno("A056")
h10_B <- load_hic10_geno("RB")

exp_genes  <- deg_dt[TPM_A056 >= 1.0 | TPM_RB >= 1.0]
enh_mid_gr <- GRanges(elem_all_dt$chr, IRanges(elem_all_dt$mid, elem_all_dt$mid))
tss_win_gr <- GRanges(exp_genes$chr, IRanges(pmax(1L, exp_genes$tss - 200000L),
                                             pmin(len_map[exp_genes$chr], exp_genes$tss + 200000L)))
ov_pairs <- findOverlaps(enh_mid_gr, tss_win_gr)

ep_dt <- data.table(
  e_idx = queryHits(ov_pairs),
  g_idx = subjectHits(ov_pairs)
)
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

# 剔除与靶基因自身核心启动子 (< 1.5 kb) 重叠项，其余所有近端竞争峰与远端峰均保留入分母
ep_dt <- ep_dt[dist_bp >= 1500L]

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
  s_eff   <- pmax(500, as.numeric(dist_v))
  base_pl <- exp(h_obj$pl_a) * (s_eff ^ (-h_obj$pl_gam))
  eb      <- h_obj$pl_bin[d_bin_v + 1L]
  ratio   <- ifelse(d_bin_v >= 1L & eb > 0, (obs_v + eb) / (2 * eb), 1.0)
  base_pl * pmin(pmax(ratio, 0.35), 8.0)
}

prom_cA <- exp(h10_A$pl_a) * (180 ^ (-h10_A$pl_gam))
prom_cB <- exp(h10_B$pl_a) * (180 ^ (-h10_B$pl_gam))

ep_dt[, `:=`(
  Contact_A056 = pl_cont(dist_bp, h10_A, obs_cA, d_bin),
  Contact_RB   = pl_cont(dist_bp, h10_B, obs_cB, d_bin)
)]
ep_dt[, `:=`(
  AxC_A056      = ifelse(in_A056 & TPM_A056 >= 1.0, Act_A056 * Contact_A056, 0),
  AxC_RB        = ifelse(in_RB   & TPM_RB   >= 1.0, Act_RB   * Contact_RB,   0),
  Prom_AxC_A056 = pmax(0.35, Prom_A056) * prom_cA,
  Prom_AxC_RB   = pmax(0.35, Prom_RB)   * prom_cB
)]

ep_dt[, `:=`(
  denom_A056 = Prom_AxC_A056[1] + sum(AxC_A056),
  denom_RB   = Prom_AxC_RB[1]   + sum(AxC_RB)
), by = gene_id]

# 仅对各品种自身有效准入的纯净非编码远端元件赋予阳性 ABC 评分
ep_dt[, `:=`(
  ABC_A056 = ifelse(pool_type == "Clean_Distal" & valid_A056 & denom_A056 > 0 & TPM_A056 >= 1.0,
                    round(AxC_A056 / denom_A056, 5), 0),
  ABC_RB   = ifelse(pool_type == "Clean_Distal" & valid_RB   & denom_RB   > 0 & TPM_RB   >= 1.0,
                    round(AxC_RB   / denom_RB,   5), 0)
)]

ABC_CUT <- 0.020
ep_clean_all <- ep_dt[pool_type == "Clean_Distal"]

samp_ac_A <- ep_clean_all[valid_A056 & TPM_A056 >= 1.0 & Act_A056 > 0][
  sample(.N, min(.N, 20000L)),
  .(genotype = "A056", Activity = Act_A056, Contact = Contact_A056, ABC = ABC_A056, passed = ABC_A056 >= ABC_CUT)
]
samp_ac_B <- ep_clean_all[valid_RB & TPM_RB >= 1.0 & Act_RB > 0][
  sample(.N, min(.N, 20000L)),
  .(genotype = "RB",   Activity = Act_RB,   Contact = Contact_RB,   ABC = ABC_RB,   passed = ABC_RB   >= ABC_CUT)
]
ac_scatter_dt <- rbindlist(list(samp_ac_A, samp_ac_B))

cat("\n==== [4/6] 汇总纯净远端活性增强子目录、跨种质重叠与网络拓扑 ====\n")
sig_ep <- ep_clean_all[ABC_A056 >= ABC_CUT | ABC_RB >= ABC_CUT]
sig_ep[, delta_ABC := round(ABC_RB - ABC_A056, 5)]
sig_ep[, ep_status := fcase(
  ABC_A056 >= ABC_CUT & ABC_RB >= ABC_CUT & abs(log2((ABC_RB + 0.005) / (ABC_A056 + 0.005))) <= log2(1.5), "Conserved (Stable)",
  ABC_RB > ABC_A056, "RB-gained / biased",
  default =          "A056-biased / lost in RB"
)]

deg_anno_sub <- deg_dt[, .(
  gene_id,
  gene_symbol     = Preferred_name,
  Ath_gene_id     = toupper(sub("\\.[0-9]+$", "", ifelse(is.na(Ath_gene), "", Ath_gene))),
  Ath_symbol,
  display_name,
  Description,
  Ath_description,
  TPM_A056,
  TPM_RB,
  RNA_log2FC      = round(log2FoldChange, 4),
  RNA_padj        = padj,
  deg_class
)]
deg_anno_sub[Ath_gene_id == "", Ath_gene_id := NA_character_]

sig_ep <- merge(
  sig_ep[, .(enh_id, enhancer_class, chr, enh_mid, gene_id, gene_tss, dist_bp, d_bin,
             Act_A056, Act_RB, Contact_A056 = round(Contact_A056, 4), Contact_RB = round(Contact_RB, 4),
             ABC_A056, ABC_RB, delta_ABC, ep_status)],
  distal_dt[, .(enh_id, enh_start = start, enh_end = end,
                ATAC_A056, ATAC_RB, H3K27ac_A056, H3K27ac_RB,
                H3K4me3_A056, H3K4me3_RB, RNA_bleed_A056, RNA_bleed_RB,
                ov_K4me3_A056, ov_K4me3_RB, ov_K27me3_A056, ov_K27me3_RB)],
  by = "enh_id", sort = FALSE
)
sig_ep <- merge(sig_ep, deg_anno_sub, by = "gene_id", sort = FALSE)

enr4_sig <- as.data.table(f4_obj$enr_all)[p.adjust < 0.05]
go_term_by_g <- data.table(gene_id = character(0), fig4_functional_term = character(0))
if (nrow(enr4_sig) > 0L) {
  pw_long <- rbindlist(lapply(seq_len(nrow(enr4_sig)), function(i) {
    gs <- strsplit(enr4_sig$geneID[i], "/")[[1]]
    data.table(gene_id = gs,
               pathway = paste0("[", enr4_sig$database[i], "] ", enr4_sig$Description[i]),
               padj    = enr4_sig$p.adjust[i])
  }))
  setorder(pw_long, padj)
  go_term_by_g <- pw_long[, .(fig4_functional_term = pathway[1]), by = gene_id]
}
sig_ep <- merge(sig_ep, go_term_by_g, by = "gene_id", all.x = TRUE, sort = FALSE)
sig_ep[, in_fig4_GO_KEGG := !is.na(fig4_functional_term)]

epA_out <- sig_ep[ABC_A056 >= ABC_CUT][order(-ABC_A056)]
epB_out <- sig_ep[ABC_RB   >= ABC_CUT][order(-ABC_RB)]

# 严苛零污染断言校验 (包含分品种零 K4me3 峰、零 K27me3 域、零外显子、零启动子、零区间重叠!)
gr_epA <- GRanges(epA_out$chr, IRanges(epA_out$enh_start, epA_out$enh_end))
gr_epB <- GRanges(epB_out$chr, IRanges(epB_out$enh_start, epB_out$enh_end))
stopifnot(
  sum(overlapsAny(gr_epA, exons_gr)) == 0L,
  sum(overlapsAny(gr_epB, exons_gr)) == 0L,
  sum(overlapsAny(gr_epA, prom_excl_2k1k)) == 0L,
  sum(overlapsAny(gr_epB, prom_excl_2k1k)) == 0L,
  sum(epA_out$ov_K4me3_A056)  == 0L,
  sum(epA_out$ov_K27me3_A056) == 0L,
  sum(epB_out$ov_K4me3_RB)    == 0L,
  sum(epB_out$ov_K27me3_RB)   == 0L,
  all(epA_out$enhancer_class != "Intronic" | epA_out$RNA_bleed_A056 <= 0.25),
  all(epB_out$enhancer_class != "Intronic" | epB_out$RNA_bleed_RB   <= 0.25)
)

enh_A_set  <- unique(epA_out$enh_id)
enh_B_set  <- unique(epB_out$enh_id)
enh_shared <- intersect(enh_A_set, enh_B_set)

enh_overlap_dt <- data.table(
  level    = c(rep("Unique Enhancers", 3), rep("E-P Connections", 3)),
  category = rep(c("A056-specific", "Shared / Conserved", "RB-specific"), 2),
  count    = c(
    length(setdiff(enh_A_set, enh_B_set)),
    length(enh_shared),
    length(setdiff(enh_B_set, enh_A_set)),
    sum(sig_ep$ABC_A056 >= ABC_CUT & sig_ep$ABC_RB <  ABC_CUT),
    sum(sig_ep$ABC_A056 >= ABC_CUT & sig_ep$ABC_RB >= ABC_CUT),
    sum(sig_ep$ABC_A056 <  ABC_CUT & sig_ep$ABC_RB >= ABC_CUT)
  )
)
enh_overlap_dt[, pct_of_union := round(100 * count / sum(count), 2), by = level]

enh_u_A <- unique(epA_out[, .(enh_id, enhancer_class)])
enh_u_B <- unique(epB_out[, .(enh_id, enhancer_class)])
enh_u_U <- unique(sig_ep[,  .(enh_id, enhancer_class)])
enh_class_breakdown <- rbindlist(list(
  enh_u_A[, .N, by = enhancer_class][, `:=`(repertoire = "A056_active_enhancers", pct = round(100 * N / sum(N), 2))],
  enh_u_B[, .N, by = enhancer_class][, `:=`(repertoire = "RB_active_enhancers",   pct = round(100 * N / sum(N), 2))],
  enh_u_U[, .N, by = enhancer_class][, `:=`(repertoire = "Union_active_enhancers",pct = round(100 * N / sum(N), 2))]
))[, .(repertoire, enhancer_class, N, pct)]

ep_status_sum <- sig_ep[, .N, by = ep_status][, pct := round(100 * N / sum(N), 2)]

dist_ep_dt <- rbindlist(list(
  epA_out[, .(genotype = "A056", dist_kb = dist_bp / 1000, enhancer_class)],
  epB_out[, .(genotype = "RB",   dist_kb = dist_bp / 1000, enhancer_class)]
))
deg_per_gene <- rbindlist(list(
  epA_out[, .(n_enh = .N), by = gene_id][, genotype := "A056"],
  epB_out[, .(n_enh = .N), by = gene_id][, genotype := "RB"]
))
deg_per_enh <- rbindlist(list(
  epA_out[, .(n_gene = .N), by = enh_id][, genotype := "A056"],
  epB_out[, .(n_gene = .N), by = enh_id][, genotype := "RB"]
))

shared_ep_dt <- copy(sig_ep[ABC_A056 >= ABC_CUT & ABC_RB >= ABC_CUT])
shared_ep_dt[, is_stable := ep_status == "Conserved (Stable)"]

stable_ep_dt <- copy(sig_ep[ep_status == "Conserved (Stable)"])
stable_ep_dt[, `:=`(
  mean_ABC         = round((ABC_A056 + ABC_RB) / 2, 5),
  is_expr_buffered = !is.na(RNA_log2FC) & abs(RNA_log2FC) < 1.0
)]
setorder(stable_ep_dt, -mean_ABC)

cat("\n==== [5/6] 计算无分母对撞偏倚的纯净远端增强子累积输入剂量 Sum(A_e * C_{e,G}) ====\n")
q_cut5 <- function(v) {
  out <- rep("0", length(v))
  pos <- which(v > 0)
  br  <- quantile(v[pos], probs = seq(0, 1, 0.25), na.rm = TRUE)
  out[pos] <- as.character(cut(v[pos], breaks = br, labels = c("Q1", "Q2", "Q3", "Q4"), include.lowest = TRUE))
  factor(out, levels = c("0", "Q1", "Q2", "Q3", "Q4"))
}

# 主指标：对 ±200 kb 窗口内该品种所有有效准入纯净远端候选元件直接累加未归一化输入 (消除 ABC>=0.020 分母含启动子导致的对撞偏倚)
sumA_unbiased <- ep_clean_all[valid_A056 & TPM_A056 >= 1.0, .(sum_AxC = sum(Act_A056 * Contact_A056), n_enh = .N), by = gene_id]
sumB_unbiased <- ep_clean_all[valid_RB   & TPM_RB   >= 1.0, .(sum_AxC = sum(Act_RB   * Contact_RB),   n_enh = .N), by = gene_id]

gA <- merge(deg_dt[TPM_A056 >= 1.0, .(gene_id, tpm = TPM_A056)], sumA_unbiased, by = "gene_id", all.x = TRUE)
gB <- merge(deg_dt[TPM_RB   >= 1.0, .(gene_id, tpm = TPM_RB)],   sumB_unbiased, by = "gene_id", all.x = TRUE)
gA[is.na(sum_AxC), `:=`(sum_AxC = 0, n_enh = 0L)][, `:=`(genotype = "A056", dosage_tier = q_cut5(sum_AxC), log2_tpm = log2(tpm + 1))]
gB[is.na(sum_AxC), `:=`(sum_AxC = 0, n_enh = 0L)][, `:=`(genotype = "RB",   dosage_tier = q_cut5(sum_AxC), log2_tpm = log2(tpm + 1))]

enh_dosage_dt <- rbindlist(list(gA, gB), use.names = TRUE)
enh_dosage_sum <- enh_dosage_dt[, .(
  n_genes      = .N,
  median_l2tpm = round(median(log2_tpm), 4),
  mean_l2tpm   = round(mean(log2_tpm), 4),
  iqr_l2tpm    = round(IQR(log2_tpm), 4),
  median_AxC   = round(median(sum_AxC), 4)
), by = .(genotype, dosage_tier)][order(genotype, dosage_tier)]

# 同时归档 ABC >= 0.020 阳性子集内 Q1-Q4 的剂量梯度作为交叉验证附表
sumA_abc02 <- epA_out[, .(sum_AxC_abc02 = sum(Act_A056 * Contact_A056), n_abc02 = .N), by = gene_id]
sumB_abc02 <- epB_out[, .(sum_AxC_abc02 = sum(Act_RB   * Contact_RB),   n_abc02 = .N), by = gene_id]
gA_pos <- merge(deg_dt[TPM_A056 >= 1.0, .(gene_id, l2tpm = log2(TPM_A056 + 1))], sumA_abc02, by = "gene_id")
gB_pos <- merge(deg_dt[TPM_RB   >= 1.0, .(gene_id, l2tpm = log2(TPM_RB   + 1))], sumB_abc02, by = "gene_id")
gA_pos[, `:=`(genotype = "A056", tier_abc02 = cut(sum_AxC_abc02, quantile(sum_AxC_abc02, seq(0, 1, 0.25)), labels = paste0("Q", 1:4), include.lowest = TRUE))]
gB_pos[, `:=`(genotype = "RB",   tier_abc02 = cut(sum_AxC_abc02, quantile(sum_AxC_abc02, seq(0, 1, 0.25)), labels = paste0("Q", 1:4), include.lowest = TRUE))]
dosage_abc02_sub <- rbindlist(list(gA_pos, gB_pos))[, .(
  n_genes = .N, median_l2tpm = round(median(l2tpm), 4), mean_l2tpm = round(mean(l2tpm), 4), median_AxC = round(median(sum_AxC_abc02), 4)
), by = .(genotype, tier_abc02)][order(genotype, tier_abc02)]

kw_A      <- kruskal.test(log2_tpm ~ dosage_tier, data = gA)$p.value
kw_B      <- kruskal.test(log2_tpm ~ dosage_tier, data = gB)$p.value
rho_A     <- cor.test(gA$sum_AxC, gA$log2_tpm, method = "spearman", exact = FALSE)
rho_B     <- cor.test(gB$sum_AxC, gB$log2_tpm, method = "spearman", exact = FALSE)
kw_A_pos  <- kruskal.test(l2tpm ~ tier_abc02, data = gA_pos)$p.value
kw_B_pos  <- kruskal.test(l2tpm ~ tier_abc02, data = gB_pos)$p.value
rho_A_pos <- cor.test(gA_pos$sum_AxC_abc02, gA_pos$l2tpm, method = "spearman", exact = FALSE)
rho_B_pos <- cor.test(gB_pos$sum_AxC_abc02, gB_pos$l2tpm, method = "spearman", exact = FALSE)

enh_dosage_stats <- data.table(
  genotype              = c("A056", "RB"),
  n_expressed           = c(nrow(gA), nrow(gB)),
  n_with_clean_cand_200k= c(sum(gA$sum_AxC > 0), sum(gB$sum_AxC > 0)),
  spearman_rho_unbiased = round(c(as.numeric(rho_A$estimate), as.numeric(rho_B$estimate)), 4),
  spearman_p_unbiased   = c(rho_A$p.value, rho_B$p.value),
  kruskal_p_unbiased    = c(kw_A, kw_B),
  n_with_ABC02_link     = c(nrow(gA_pos), nrow(gB_pos)),
  spearman_rho_ABC02_Q14= round(c(as.numeric(rho_A_pos$estimate), as.numeric(rho_B_pos$estimate)), 4),
  spearman_p_ABC02_Q14  = c(rho_A_pos$p.value, rho_B_pos$p.value),
  kruskal_p_ABC02_Q14   = c(kw_A_pos, kw_B_pos)
)

cat("\n==== [6/6] 写出 M1 v2 数据表并同步刷新缓存关联 enh_id ====\n")
write_tsv_xlsx(
  enh_overlap_dt,
  file.path(DIR_TABLE, "01_两品种ABC预测增强子与EP连接重叠统计表"),
  sheet = "Enhancer_EP_overlap",
  extra_sheets = list("Intergenic_vs_Intronic" = enh_class_breakdown)
)
write_tsv_xlsx(ep_status_sum, file.path(DIR_TABLE, "02_EP调控对Gain_Loss_Stable分类统计表"), "EP_Gain_Loss_Stable")
write_tsv_xlsx(epA_out,       file.path(DIR_TABLE, "03_A056_ABC预测增强子靶基因全表"),       "A056_ABC_EP")
write_tsv_xlsx(epB_out,       file.path(DIR_TABLE, "04_RB_ABC预测增强子靶基因全表"),         "RB_ABC_EP")
write_tsv_xlsx(stable_ep_dt,  file.path(DIR_TABLE, "05_双品种保守稳定Stable_EP对总表"),       "Stable_Conserved_EP")
write_tsv_xlsx(
  enh_dosage_sum,
  file.path(DIR_TABLE, "07_增强子累积输入剂量与靶基因表达统计表"),
  sheet = "Unbiased_Cumulative_Dosage",
  extra_sheets = list("ABC02_Positive_Q1_Q4" = dosage_abc02_sub, "Dosage_Test_Stats" = enh_dosage_stats)
)

# 将旧 luc_top15 按基因组坐标对齐到新 enh_id 体系 (消除新旧编号混血，后续 M11 将正式结合 Fig. 4 GO/KEGG 重选)
t15_sync <- copy(as.data.table(f5_orig$luc_top15))
ov_t15 <- findOverlaps(GRanges(t15_sync$chr, IRanges(t15_sync$enh_start, t15_sync$enh_end)), dist_clean)
map_t15 <- data.table(q = queryHits(ov_t15), new_id = distal_dt$enh_id[subjectHits(ov_t15)])[!duplicated(q)]
t15_sync[map_t15$q, enh_id := map_t15$new_id]

f5_new <- f5_orig
f5_new$distal_catalog      <- distal_dt
f5_new$elem_catalog        <- elem_all_dt
f5_new$ac_scatter          <- ac_scatter_dt
f5_new$hic_decay           <- rbindlist(list(
  h10_A$decay_dt[, .(genotype = "A056", dist_kb = dist_bp / 1000, mean_c)],
  h10_B$decay_dt[, .(genotype = "RB",   dist_kb = dist_bp / 1000, mean_c)]
))
f5_new$enh_overlap         <- enh_overlap_dt
f5_new$enh_class_breakdown <- enh_class_breakdown
f5_new$ep_status           <- ep_status_sum
f5_new$dist_ep             <- dist_ep_dt
f5_new$deg_per_gene        <- deg_per_gene
f5_new$deg_per_enh         <- deg_per_enh
f5_new$shared_ep           <- shared_ep_dt[, .(enh_id, enhancer_class, gene_id, chr, enh_start, enh_end, enh_mid, gene_tss,
                                               dist_bp, d_bin, is_stable, Act_A056, Act_RB, ABC_A056, ABC_RB)]
f5_new$stable_ep           <- stable_ep_dt
f5_new$luc_top15           <- t15_sync
f5_new$enh_dosage_dt       <- enh_dosage_dt
f5_new$enh_dosage_sum      <- enh_dosage_sum
f5_new$dosage_abc02_sub    <- dosage_abc02_sub
f5_new$enh_dosage_stats    <- enh_dosage_stats
save_rds_atomic(f5_new, file.path(DIR_CACHE, "fig5_all_data.rds"))

lit_path <- file.path(CS_ROOT, "缓存/lit_inspired_modules.rds")
if (file.exists(lit_path)) {
  lit_obj <- readRDS(lit_path)
  enh_uA <- unique(epA_out[, .(enh_id, chr, Activity = Act_A056, ABC = ABC_A056)], by = "enh_id")[, genotype := "A056"]
  enh_uB <- unique(epB_out[, .(enh_id, chr, Activity = Act_RB,   ABC = ABC_RB)],   by = "enh_id")[, genotype := "RB"]
  chr_enh_pano <- rbindlist(list(enh_uA, enh_uB))
  chr_enh_pano[, chr_short := factor(sub("^A157_chr", "Chr", chr), levels = sprintf("Chr%02d", 1:12))]
  chr_enh_pano[, log2_act := log2(Activity + 0.1)]
  lit_obj$chr_enh_pano <- chr_enh_pano
  lit_obj$enh_class_box <- rbindlist(list(
    epA_out[, .(genotype = "A056", grp = ifelse(enh_id %in% enh_shared, "Shared", "Specific"), ABC = ABC_A056)],
    epB_out[, .(genotype = "RB",   grp = ifelse(enh_id %in% enh_shared, "Shared", "Specific"), ABC = ABC_RB)]
  ))
  save_rds_atomic(lit_obj, lit_path)
}

cat("\n==================== M1 v2 终极闭环自检摘要 ====================\n")
cat(sprintf("1. A056 纯净活性增强子: %d 个 | E-P 连接: %d 条 | 靶基因: %d 个\n",
            uniqueN(epA_out$enh_id), nrow(epA_out), uniqueN(epA_out$gene_id)))
cat(sprintf("2. RB   纯净活性增强子: %d 个 | E-P 连接: %d 条 | 靶基因: %d 个\n",
            uniqueN(epB_out$enh_id), nrow(epB_out), uniqueN(epB_out$gene_id)))
cat("3. 增强子 Intergenic vs Intronic 构成:\n")
print(enh_class_breakdown)
cat("4. 跨品种重叠统计 (01表):\n")
print(enh_overlap_dt)
cat("5. 定量分化分类 (02表):\n")
print(ep_status_sum)
cat("6. 增强子-TSS 距离中位数与 IQR (kb):\n")
print(dist_ep_dt[, .(median_kb = round(median(dist_kb), 2), iqr_kb = round(IQR(dist_kb), 2)), by = genotype])
cat("7. 网络拓扑连接度 (多重度 & 多效性):\n")
print(deg_per_gene[, .(mean_enh_per_gene = round(mean(n_enh), 2), pct_ge2 = round(100 * mean(n_enh >= 2), 2)), by = genotype])
print(deg_per_enh[,  .(mean_gene_per_enh = round(mean(n_gene), 2), pct_ge2 = round(100 * mean(n_gene >= 2), 2)), by = genotype])
cat("8. 无分母对撞偏倚累积输入剂量 (07表主表 0 -> Q1..Q4):\n")
print(enh_dosage_sum)
cat("9. ABC>=0.020 阳性子集内累积剂量 (07表附表 Q1..Q4):\n")
print(dosage_abc02_sub)
print(enh_dosage_stats)
cat("10. 硬断言全通过: 自重叠=0, 跨池重叠=0, Exon=0, Prom[-2k,+1k]=0, 品种内K4me3=0, 品种内K27me3=0, 内含子RNA<=0.25 (ALL PASS)\n")
cat("================================================================\n")
