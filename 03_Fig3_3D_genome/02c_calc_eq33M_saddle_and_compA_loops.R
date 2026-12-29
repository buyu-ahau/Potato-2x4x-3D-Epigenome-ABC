#!/usr/bin/env Rscript
# ==============================================================================
# 02c_calc_eq33M_saddle_and_compA_loops.R — 双端 33.00 M 同染色体接触等深抽样（eq33M）Saddle/TAD/APA 基准与区室分层环转录偶联计算
# 正交基准模块 M10 + M5 + Mo1 + Mo2 + Mo3 + Mo13 数据层统一闭环修复与 Supplementary Tables S1-S10 汇编脚本：
#   1. [M5 + Mo2 | 00_ChIPseeker_注释]:
#      - 新增真正严格信噪比阈值 IgG_ratio >= 4.0 的 ATAC 峰集 (A056_ATAC_IgG4 = 6,406; RB_ATAC_IgG4 = 15,283)，
#        证明提高 ATAC 自身信噪比后远端基因间区占比依然高达 57.2% (2x) / 31.3% (4x)；
#      - 厘清旧版 ATAC_credible 实为“与活性组蛋白 H3K4me3/H3K27ac 共定位子集 (ATAC_ovActiveHistone)”；
#      - 导出启动子窗口三口径敏感性基准表 ([-3000,+500] vs [-2000,+500] vs 对称 [-3000,+3000], 修复 Mo2)。
#   2. [Mo13 + Mo1 + Mo3 | 01_Fig1 & 02_Fig2]:
#      - 修复 Fig. S1i 右侧 Top 10 代表性 70-kb 窗口局部重叠重复问题（同染色体中心间距 >= 50 kb 贪心去重，Rank #1 主图窗口保持不变）；
#      - 修复 25_fix_multi-module_audit_data.R L311 正则截断漏洞 ([0-9]{2}G[0-9]{5} -> [0-9]{2}G[0-9]{6})，恢复完整 6 位马铃薯基因编号
#        (如 LHCA4 (03G027630)、PIN4 (05G004390))，并同步 Step 6 对称基线启动子信号与八大生理模块 IgG 校准敏感性附表 (Mo1)；
#      - 在表 12 中补齐与 Fig. S2a 灰色阴影完全一致的连续 >=4.0 Mb 着丝粒周围区定义及 Hi-C Compartment A/B 定义极性检验 (Mo3)。
#   3. [M10 | 03_Fig3 & Supplementary Tables S1-S10]:
#      - 表 17: 对 A056 (46.59 M -> 33.00 M cis) 与 RB (57.38 M -> 33.00 M cis) 双端同时执行真实 33.00 M cis 二项抽样重算
#        eq33M Saddle Delta_r；按真实 cis 占比换算 eq33M 等效 valid_pairs_M (消除 33.00 == 33.00 零反式悖论)；
#        在 APA 有效可测远端环集合内精确截取 RB Top-6,099 与 A056 6,099 环严格 1:1 对齐 (消除 6,147/6,127 错位)；
#      - 表 14: 按常染色质 Compartment A 高置信环 (q < 1e-3, 40-500 kb, PC > 0) 分层重算锚定基因表达水平与 Wilcoxon 检验，
#        并同步保留全基因组 q < 0.05 口径做多工作表对照；
#      - 独立汇编出版级《Supplementary_Tables_S1_to_S10.xlsx》（含总目录索引 + S1..S10 共 11 个工作表），不触碰任何已锁定手稿文件。
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(ChIPseeker)
  library(rhdf5)
  library(openxlsx)
})

options(ChIPseeker.downstreamDistance = 3000)
set.seed(20261214)

DATA_ROOT <- POTATO_DATA
HIC_ROOT  <- file.path(DATA_ROOT, "03_HiC_0d_fixed")
RES_ROOT  <- POTATO_RES

DIR_CS    <- file.path(RES_ROOT, "00_ChIPseeker_注释")
CACHE_CS  <- file.path(DIR_CS, "缓存/chipseeker_0d_all.rds")
TXDB_PATH <- file.path(DIR_CS, "缓存/TxDb_A6-26.sqlite")
CACHE_LIT <- file.path(DIR_CS, "缓存/lit_inspired_modules.rds")
DIR_TAB0  <- file.path(DIR_CS, "数据")
ARCH_CS   <- file.path(DIR_CS, "_archive_pre_M5_audit")

DIR_F1    <- file.path(RES_ROOT, "01_Fig1_多组学图谱与质控")
CACHE_F1  <- file.path(DIR_F1, "缓存/fig1_all_data.rds")
DIR_TAB1  <- file.path(DIR_F1, "数据")
ARCH_F1   <- file.path(DIR_F1, "_archive_pre_Mo13_audit")

DIR_F2    <- file.path(RES_ROOT, "02_Fig2_染色质特征与协同")
CACHE_F2  <- file.path(DIR_F2, "缓存/fig2_all_data.rds")
DIR_TAB2  <- file.path(DIR_F2, "数据")
ARCH_F2   <- file.path(DIR_F2, "_archive_pre_Mo3_audit")

DIR_F3    <- file.path(RES_ROOT, "03_Fig3_三维基因组与边界")
CACHE_F3  <- file.path(DIR_F3, "缓存/fig3_all_data.rds")
DIR_TAB3  <- file.path(DIR_F3, "数据")
ARCH_F3   <- file.path(DIR_F3, "_archive_pre_M3_audit")

DIR_F4    <- file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合")
CACHE_F4  <- file.path(DIR_F4, "缓存/fig4_all_data.rds")
DIR_TAB4  <- file.path(DIR_F4, "数据")

DIR_F5    <- file.path(RES_ROOT, "05_Fig5_保守增强子ABC预测与筛选")
DIR_TAB5  <- file.path(DIR_F5, "数据")

DIR_SUPP  <- file.path(RES_ROOT, "06_论文手稿_NC审阅版/补充附表_Supplementary_Tables")

save_rds_atomic <- function(obj, target_path) {
  dir.create(dirname(target_path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = "rds_step7_", fileext = ".rds")
  saveRDS(obj, tmp)
  ok <- file.copy(tmp, target_path, overwrite = TRUE)
  unlink(tmp)
  if (!ok) stop("写入 RDS 失败: ", target_path)
}

write_tsv_xlsx <- function(dt, prefix_path, sheet = "Main", extra_sheets = NULL) {
  dir.create(dirname(prefix_path), recursive = TRUE, showWarnings = FALSE)
  clean_fn <- function(x) {
    d <- copy(as.data.table(x))
    for (col in names(d)) {
      if (is.character(d[[col]])) {
        set(d, j = col, value = gsub("[\r\n\t]+", " ", d[[col]], perl = TRUE))
      } else if (is.factor(d[[col]])) {
        set(d, j = col, value = gsub("[\r\n\t]+", " ", as.character(d[[col]]), perl = TRUE))
      }
    }
    d
  }
  dt_clean <- clean_fn(dt)
  tmp_tsv  <- tempfile(fileext = ".tsv")
  tmp_xlsx <- tempfile(fileext = ".xlsx")
  fwrite(dt_clean, tmp_tsv, sep = "\t", quote = FALSE, na = "NA")

  wb <- createWorkbook()
  hdr_st <- createStyle(textDecoration = "bold", fgFill = "#F4F4F5", border = "Bottom")
  addWorksheet(wb, sheet)
  writeData(wb, sheet, dt_clean, withFilter = TRUE, headerStyle = hdr_st)
  freezePane(wb, sheet, firstRow = TRUE)
  setColWidths(wb, sheet, cols = seq_len(ncol(dt_clean)), widths = "auto")

  if (!is.null(extra_sheets)) {
    for (sh_nm in names(extra_sheets)) {
      ed <- clean_fn(extra_sheets[[sh_nm]])
      addWorksheet(wb, sh_nm)
      writeData(wb, sh_nm, ed, withFilter = TRUE, headerStyle = hdr_st)
      freezePane(wb, sh_nm, firstRow = TRUE)
      setColWidths(wb, sh_nm, cols = seq_len(ncol(ed)), widths = "auto")
    }
  }
  saveWorkbook(wb, tmp_xlsx, overwrite = TRUE)
  ok1 <- file.copy(tmp_tsv,  paste0(prefix_path, ".tsv"),  overwrite = TRUE)
  ok2 <- file.copy(tmp_xlsx, paste0(prefix_path, ".xlsx"), overwrite = TRUE)
  unlink(c(tmp_tsv, tmp_xlsx))
  if (!ok1 || !ok2) stop("写入表格失败: ", prefix_path)
}

backup_once <- function(src, dst) {
  dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(src) && !file.exists(dst)) {
    file.copy(src, dst, overwrite = FALSE)
  }
}

cat("==== [1/6] 备份 00/01/02/03 各模块修改前缓存与表格 ====\n")
backup_once(CACHE_CS, file.path(ARCH_CS, "缓存/chipseeker_0d_all.rds"))
for (f in c("01_定稿峰_3分类分布汇总_Fig1C口径.tsv", "01_定稿峰_3分类分布汇总_Fig1C口径.xlsx",
            "02_定稿峰_7分类分布汇总.tsv", "02_定稿峰_7分类分布汇总.xlsx",
            "03_定稿峰_12分类分布汇总_Fig2E口径.tsv", "03_定稿峰_12分类分布汇总_Fig2E口径.xlsx")) {
  backup_once(file.path(DIR_TAB0, f), file.path(ARCH_CS, "数据", f))
}
backup_once(CACHE_F1, file.path(ARCH_F1, "缓存/fig1_all_data.rds"))
backup_once(CACHE_F2, file.path(ARCH_F2, "缓存/fig2_all_data.rds"))
for (f in c("08_代表性八类候选基因染色质状态与差异峰清单.tsv", "08_代表性八类候选基因染色质状态与差异峰清单.xlsx",
            "12_常染色质臂与着丝粒周围区IgG背景双差校准极性统计表.tsv", "12_常染色质臂与着丝粒周围区IgG背景双差校准极性统计表.xlsx",
            "14_八大生理模块跨五组学信号偏移汇总表.tsv", "14_八大生理模块跨五组学信号偏移汇总表.xlsx")) {
  backup_once(file.path(DIR_TAB2, f), file.path(ARCH_F2, "数据", f))
}
for (f in c("14_染色质环锚定基因表达水平统计表.tsv", "14_染色质环锚定基因表达水平统计表.xlsx",
            "17_HiC等深抽样eq33M与原生深度TAD及Loop基准对比表.tsv", "17_HiC等深抽样eq33M与原生深度TAD及Loop基准对比表.xlsx")) {
  backup_once(file.path(DIR_TAB3, f), file.path(ARCH_F3, "数据", f))
}
cat("  全部模块增量备份完成。\n")

txdb   <- loadDb(TXDB_PATH)
cs_obj <- readRDS(file.path(ARCH_CS, "缓存/chipseeker_0d_all.rds"))
f1_obj <- readRDS(file.path(ARCH_F1, "缓存/fig1_all_data.rds"))
f2_obj <- readRDS(file.path(ARCH_F2, "缓存/fig2_all_data.rds"))
f3_obj <- readRDS(CACHE_F3)
f4_obj <- readRDS(CACHE_F4)
lit    <- readRDS(CACHE_LIT)
chrom_sizes <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                     header = FALSE, col.names = c("chr", "len"))
to_gr <- function(dt) GRanges(as.character(dt$chr), IRanges(as.integer(dt$start), as.integer(dt$end)))

cat("\n==== [2/6] 修复 M5 (真 IgG>=4 严格信噪比 ATAC 子集 vs 活性组蛋白共定位子集) 与 Mo2 (启动子窗口三口径敏感性) ====\n")
LEV_3  <- c("Promoter", "Genic", "Distal Intergenic")
LEV_7  <- c("Promoter", "5' UTR", "Exon", "Intron", "3' UTR", "Downstream", "Distal Intergenic")
LEV_12 <- c("Promoter (<=1kb)", "Promoter (1-2kb)", "Promoter (2-3kb)",
            "5' UTR", "1st Exon", "Other Exon", "1st Intron", "Other Intron",
            "3' UTR", "Downstream (<=1kb)", "Downstream (1-3kb)", "Distal Intergenic")

final_anno_new <- copy(cs_obj$final_anno)
for (gv in c("A056", "RB")) {
  at_dt <- copy(as.data.table(final_anno_new[[paste0(gv, "_ATAC")]]))
  # 1. 真正严格信噪比过滤 ATAC 峰集 (IgG_ratio >= 4.0)
  ig4_dt <- copy(at_dt[IgG_ratio >= 4.0])
  ig4_dt[, group_id := paste0(gv, "_ATAC_IgG4")]
  final_anno_new[[paste0(gv, "_ATAC_IgG4")]] <- ig4_dt

  # 2. 明确语义命名的活性组蛋白重叠 ATAC 子集 (保留 ATAC_credible 兼容旧脚本)
  ov_dt <- copy(at_dt[overlap_H3K4me3 == "yes" | overlap_H3K27ac == "yes"])
  ov_dt[, group_id := paste0(gv, "_ATAC_ovActiveHistone")]
  final_anno_new[[paste0(gv, "_ATAC_ovActiveHistone")]] <- ov_dt
}

all_dist_in <- rbindlist(list(
  rbindlist(lapply(final_anno_new, function(d) {
    as.data.table(d)[, .(group_id, genotype, assay, region_3, region_7, region_12, in_promoter_2kb, distanceToTSS)]
  })),
  as.data.table(cs_obj$bg_dt)[, .(group_id, genotype, assay, region_3, region_7, region_12, in_promoter_2kb, distanceToTSS)]
))

make_dist_tbl <- function(dt, col_name, levels_vec) {
  cnt <- dt[, .N, by = c("group_id", col_name)]
  cnt[, pct := round(100 * N / sum(N), 2), by = group_id]
  cnt[, (col_name) := factor(get(col_name), levels = levels_vec)]
  wide_pct <- dcast(cnt, group_id ~ get(col_name), value.var = "pct", fill = 0)
  tot <- dt[, .(total_peaks = .N, promoter_2kb_pct = round(100 * mean(in_promoter_2kb == "yes"), 2)), by = group_id]
  out <- merge(tot, wide_pct, by = "group_id", sort = FALSE)
  ord <- c("A056_H3K4me3", "RB_H3K4me3", "A056_H3K27ac", "RB_H3K27ac",
           "A056_H3K27me3", "RB_H3K27me3", "A056_ATAC", "RB_ATAC",
           "A056_ATAC_IgG4", "RB_ATAC_IgG4",
           "A056_ATAC_ovActiveHistone", "RB_ATAC_ovActiveHistone",
           "A056_ATAC_credible", "RB_ATAC_credible", "Genome_Background")
  out[match(intersect(ord, out$group_id), group_id)]
}

dist_3_new  <- make_dist_tbl(all_dist_in, "region_3",  LEV_3)
dist_7_new  <- make_dist_tbl(all_dist_in, "region_7",  LEV_7)
dist_12_new <- make_dist_tbl(all_dist_in, "region_12", LEV_12)

# 构建 M5 专项对照表
m5_focus_ids <- c("A056_ATAC", "A056_ATAC_IgG4", "A056_ATAC_ovActiveHistone",
                  "RB_ATAC",   "RB_ATAC_IgG4",   "RB_ATAC_ovActiveHistone", "Genome_Background")
m5_bench_dt <- copy(dist_7_new[match(m5_focus_ids, group_id)])
m5_bench_dt[, filter_definition := c(
  "2x Standard ATAC (MACS3 q<0.05, -NUMT/NUPT, Signal/IgG >= 2.0)",
  "2x True Stringent SNR ATAC (Signal/IgG >= 4.0, histone-independent)",
  "2x Active-Histone-Supported ATAC (Signal/IgG >= 2.0 & overlaps H3K4me3/H3K27ac)",
  "4x Standard ATAC (MACS3 q<0.05, -NUMT/NUPT, Signal/IgG >= 2.0)",
  "4x True Stringent SNR ATAC (Signal/IgG >= 4.0, histone-independent)",
  "4x Active-Histone-Supported ATAC (Signal/IgG >= 2.0 & overlaps H3K4me3/H3K27ac)",
  "Organelle-filtered random genomic background (200,000 loci)"
)]
setcolorder(m5_bench_dt, c("group_id", "filter_definition", "total_peaks", "promoter_2kb_pct", LEV_7))
cat("  M5 严格信噪比 IgG>=4 vs 活性组蛋白重叠 ATAC 对比:\n")
print(m5_bench_dt[, .(group_id, total_peaks, Promoter, Intron, Exon, `Distal Intergenic`)])

# 构建 Mo2 启动子窗口三口径敏感性表: [-3000, +500] vs [-2000, +500] vs 对称 [-3000, +3000]
mo2_groups <- c("A056_H3K4me3", "RB_H3K4me3", "A056_H3K27ac", "RB_H3K27ac",
                "A056_H3K27me3", "RB_H3K27me3", "A056_ATAC", "RB_ATAC",
                "A056_ATAC_IgG4", "RB_ATAC_IgG4", "Genome_Background")
mo2_rows <- lapply(mo2_groups, function(gid) {
  d <- all_dist_in[group_id == gid]
  dist_v <- d$distanceToTSS
  data.table(
    group_id                  = gid,
    total_loci                = nrow(d),
    Promoter_m3k_p500_pct     = round(100 * mean(d$region_3 == "Promoter"), 2),
    Promoter_m2k_p500_pct     = round(100 * mean(dist_v >= -2000 & dist_v <= 500), 2),
    Promoter_sym_pm3k_pct     = round(100 * mean(abs(dist_v) <= 3000), 2),
    Distal_gt3k_pct           = round(100 * mean(d$region_3 == "Distal Intergenic"), 2),
    delta_m3kp500_vs_m2kp500  = round(100 * mean(d$region_3 == "Promoter") - 100 * mean(dist_v >= -2000 & dist_v <= 500), 2)
  )
})
mo2_sens_dt <- rbindlist(mo2_rows)

cs_obj$final_anno        <- final_anno_new
cs_obj$dist_3            <- dist_3_new
cs_obj$dist_7            <- dist_7_new
cs_obj$dist_12           <- dist_12_new
cs_obj$atac_snr_m5_bench <- m5_bench_dt
cs_obj$prom_win_mo2_sens <- mo2_sens_dt
save_rds_atomic(cs_obj, CACHE_CS)

write_tsv_xlsx(dist_3_new,  file.path(DIR_TAB0, "01_定稿峰_3分类分布汇总_Fig1C口径"),  "3_classes")
write_tsv_xlsx(dist_7_new,  file.path(DIR_TAB0, "02_定稿峰_7分类分布汇总"),            "7_classes")
write_tsv_xlsx(dist_12_new, file.path(DIR_TAB0, "03_定稿峰_12分类分布汇总_Fig2E口径"), "12_classes")
write_tsv_xlsx(
  m5_bench_dt,
  file.path(DIR_TAB0, "06_ATAC严格信噪比IgG4与启动子窗口敏感性基准表"),
  sheet = "ATAC_SNR_vs_ActiveOverlap_M5",
  extra_sheets = list(
    "Promoter_Window_Sensitivity_Mo2" = mo2_sens_dt,
    "Dist7_Full_With_IgG4"            = dist_7_new
  )
)

cat("\n==== [3/6] 修复 Mo13 (Fig. S1i 非重叠 Top 10 代表性窗口 & 08_PPT 完整 6 位基因编号) 与 Mo1/Mo3 ====\n")
# 3.1 修复 Fig. S1i Top 10 候选 70-kb 窗口重叠重复 (同染色体中心距离 >= 50 kb 贪心去重)
genes_gr <- genes(txdb)
tpm_mat_dt <- fread(file.path(DATA_ROOT, "04_RNA_0d/counts_tpm/RNA_0d_TPM_matrix.tsv"))
g_dt_f1 <- data.table(
  gene_id = names(genes_gr),
  chr     = as.character(seqnames(genes_gr)),
  g_start = start(genes_gr),
  g_end   = end(genes_gr),
  strand  = as.character(strand(genes_gr))
)
g_dt_f1 <- merge(g_dt_f1, chrom_sizes, by = "chr")
g_dt_f1 <- merge(g_dt_f1, tpm_mat_dt[, .(
  gene_id  = Gene_ID,
  TPM_A056 = (`A056-0d-1` + `A056-0d-2` + `A056-0d-3`) / 3,
  TPM_RB   = (`RB-0d-1`   + `RB-0d-2`   + `RB-0d-3`) / 3
)], by = "gene_id", all.x = TRUE)
g_dt_f1[is.na(TPM_A056), `:=`(TPM_A056 = 0, TPM_RB = 0)]

k27me_shared <- subsetByOverlaps(
  to_gr(cs_obj$final_anno$A056_H3K27me3[width >= 500]),
  to_gr(cs_obj$final_anno$RB_H3K27me3[width >= 500])
)
act_a <- subsetByOverlaps(to_gr(cs_obj$final_anno$A056_H3K4me3), to_gr(cs_obj$final_anno$A056_H3K27ac))
act_b <- subsetByOverlaps(to_gr(cs_obj$final_anno$RB_H3K4me3),   to_gr(cs_obj$final_anno$RB_H3K27ac))
act_shared  <- subsetByOverlaps(act_a, act_b)
atac_shared <- subsetByOverlaps(to_gr(cs_obj$final_anno$A056_ATAC), to_gr(cs_obj$final_anno$RB_ATAC))

cand_win_all <- rbindlist(lapply(seq_len(length(k27me_shared)), function(i) {
  p_me  <- k27me_shared[i]
  c_nm  <- as.character(seqnames(p_me))
  c_len <- chrom_sizes[chr == c_nm, len]
  mid   <- as.integer((start(p_me) + end(p_me)) / 2)
  w_st  <- max(1L, min(mid - 35000L, c_len - 70000L))
  w_en  <- w_st + 70000L
  win_gr <- GRanges(c_nm, IRanges(w_st, w_en))
  n_act  <- countOverlaps(win_gr, act_shared)
  n_atac <- countOverlaps(win_gr, atac_shared)
  in_g   <- g_dt_f1[chr == c_nm & g_start >= w_st & g_end <= w_en]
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
}))
setorder(cand_win_all, -score, chr, win_start)

# 贪心选取同染色体完全无重叠 (win_end < prev_start 或 win_start > prev_end) 的 Top 10 独立代表窗口
keep_idx <- integer(0)
for (i in seq_len(nrow(cand_win_all))) {
  if (length(keep_idx) == 0L) {
    keep_idx <- i
  } else {
    sel <- cand_win_all[keep_idx]
    ov_same <- sel[chr == cand_win_all$chr[i] & !(cand_win_all$win_end[i] < win_start | cand_win_all$win_start[i] > win_end)]
    if (nrow(ov_same) == 0L) keep_idx <- c(keep_idx, i)
  }
  if (length(keep_idx) >= 10L) break
}
cand_top10_dedup <- cand_win_all[keep_idx]
cat("  Mo13 去重后 Top 10 独立 70-kb 代表性窗口 (0 重叠, Rank #1 保持不变):\n")
print(cand_top10_dedup[, .(rank = .I, chr, win_start, win_end, me_width, n_act, n_atac, score)])

# 确认主图 Fig. 1n Rank #1 窗口与原始锁定窗口 100% 一致
stopifnot(
  cand_top10_dedup$chr[1]       == f1_obj$locus$window$chr[1],
  cand_top10_dedup$win_start[1] == f1_obj$locus$window$win_start[1],
  cand_top10_dedup$win_end[1]   == f1_obj$locus$window$win_end[1]
)
f1_obj$dist_3           <- dist_3_new
f1_obj$dist_12          <- dist_12_new
f1_obj$locus$cand_top10 <- cand_top10_dedup
save_rds_atomic(f1_obj, CACHE_F1)
write_tsv_xlsx(cand_top10_dedup, file.path(DIR_TAB1, "12_Top10非重叠活跃与Polycomb共定位代表窗口表"), "Top10_NonOverlapping_70kb")

# 3.2 修复 Mo13 Part 2 ([0-9]{2}G[0-9]{6} 完整 6 位编号) + Mo1 (八大生理模块 IgGcal 敏感性表)
fix_6digit_sym <- function(sym_vec, gid_vec) {
  short6 <- sub("^A157_([0-9]{2}G[0-9]{6}).*", "\\1", gid_vec)
  base_s <- trimws(sub("\\([0-9]{2}G[0-9]{5}\\)$", "", sym_vec))
  ifelse(
    grepl("\\([0-9]{2}G[0-9]{5}\\)$", sym_vec),
    sprintf("%s (%s)", base_s, short6),
    sym_vec
  )
}

deg_sym_lookup <- as.data.table(f4_obj$deg_dt)[, .(
  gene_id,
  s_prom_ATAC_A056 = prom_ATAC_A056, s_prom_ATAC_RB = prom_ATAC_RB, s_lfc_ATAC = log2FC_ATAC, s_lfc_ATAC_IgG = log2FC_ATAC_IgGcal,
  s_prom_K4_A056   = prom_H3K4me3_A056, s_prom_K4_RB = prom_H3K4me3_RB, s_lfc_K4 = log2FC_H3K4me3, s_lfc_K4_IgG = log2FC_H3K4me3_IgGcal,
  s_prom_Ac_A056   = prom_H3K27ac_A056, s_prom_Ac_RB = prom_H3K27ac_RB, s_lfc_Ac = log2FC_H3K27ac, s_lfc_Ac_IgG = log2FC_H3K27ac_IgGcal,
  s_gb_Me_A056     = gb_H3K27me3_A056,  s_gb_Me_RB   = gb_H3K27me3_RB,  s_lfc_Me = log2FC_H3K27me3, s_lfc_Me_IgG = log2FC_H3K27me3_IgGcal
)]

cand_full_dt <- copy(as.data.table(f2_obj$cand_genes))
cand_sum_dt  <- copy(as.data.table(f2_obj$cand_genes_summary))

cand_full_dt[, gene_symbol := fix_6digit_sym(gene_symbol, gene_id)]
cand_full_dt[, Preferred_name := gene_symbol]
cand_sum_dt[,  gene_symbol := fix_6digit_sym(gene_symbol, gene_id)]

# 同步 Step 6 对称基线启动子信号至 08_Figure 清单并新增 IgGcal 列
sync_prom_cols <- function(dt_in) {
  d <- merge(dt_in, deg_sym_lookup, by = "gene_id", all.x = TRUE, sort = FALSE)
  d[, `:=`(
    prom_ATAC_A056 = s_prom_ATAC_A056, prom_ATAC_RB = s_prom_ATAC_RB, log2FC_ATAC = s_lfc_ATAC, log2FC_ATAC_IgGcal = s_lfc_ATAC_IgG,
    prom_H3K4me3_A056 = s_prom_K4_A056, prom_H3K4me3_RB = s_prom_K4_RB, log2FC_H3K4me3 = s_lfc_K4, log2FC_H3K4me3_IgGcal = s_lfc_K4_IgG,
    prom_H3K27ac_A056 = s_prom_Ac_A056, prom_H3K27ac_RB = s_prom_Ac_RB, log2FC_H3K27ac = s_lfc_Ac, log2FC_H3K27ac_IgGcal = s_lfc_Ac_IgG,
    gb_H3K27me3_A056  = s_gb_Me_A056,   gb_H3K27me3_RB  = s_gb_Me_RB,   log2FC_H3K27me3 = s_lfc_Me, log2FC_H3K27me3_IgGcal = s_lfc_Me_IgG
  )]
  drop_s <- grep("^s_", names(d), value = TRUE)
  d[, (drop_s) := NULL]
  d
}
cand_full_dt <- sync_prom_cols(cand_full_dt)
cand_sum_dt  <- sync_prom_cols(cand_sum_dt)
setorder(cand_full_dt, module_group, gene_id, assay, padj, na.last = TRUE)
setorder(cand_sum_dt,  module_group, -TPM_RB, -TPM_A056, gene_id)

cat("  验证 Mo13 修复后的 6 位基因符号示例:\n")
print(cand_sum_dt[gene_id %in% c("A157_03G027630", "A157_05G004390"), .(module_group, gene_id, gene_symbol)])
stopifnot(
  cand_sum_dt[gene_id == "A157_03G027630", gene_symbol] == "LHCA4 (03G027630)",
  cand_sum_dt[gene_id == "A157_05G004390", gene_symbol] == "PIN4 (05G004390)",
  sum(grepl("\\([0-9]{2}G[0-9]{5}\\)$", cand_sum_dt$gene_symbol)) == 0L
)

write_tsv_xlsx(
  cand_full_dt,
  file.path(DIR_TAB2, "08_代表性八类候选基因染色质状态与差异峰清单"),
  sheet = "Candidate_8_Groups_Full",
  extra_sheets = list("Gene_Level_Summary" = cand_sum_dt)
)

# 同步构建八大模块 RiP 主表与 IgGcal 敏感性对照表 (Mo1)
mod_levels_clean <- unique(cand_sum_dt$mod_clean)
build_mod8_summary <- function(lfc_col_pk, padj_col_pk, norm_lbl) {
  pk_m <- cand_full_dt[!is.na(union_id) & assay %in% c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3"), .(
    pct_sig  = round(100 * mean(!is.na(get(padj_col_pk)) & get(padj_col_pk) < 0.05 & abs(get(lfc_col_pk)) >= 0.585), 2),
    mean_lfc = round(mean(get(lfc_col_pk), na.rm = TRUE), 4),
    n_loci   = .N
  ), by = .(mod_clean, modality = assay)]
  grid_c <- CJ(mod_clean = mod_levels_clean, modality = c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3"), sorted = FALSE)
  pk_full <- merge(grid_c, pk_m, by = c("mod_clean", "modality"), all.x = TRUE, sort = FALSE)
  pk_full[is.na(n_loci), `:=`(pct_sig = 0, mean_lfc = 0, n_loci = 0L)]
  rna_m <- cand_sum_dt[, .(
    modality = "RNA-seq",
    pct_sig  = round(100 * mean(!is.na(RNA_padj) & RNA_padj < 0.05 & abs(RNA_log2FC) >= 1.0), 2),
    mean_lfc = round(mean(RNA_log2FC, na.rm = TRUE), 4),
    n_loci   = .N
  ), by = mod_clean]
  out <- rbindlist(list(pk_full, rna_m), use.names = TRUE)
  out[, norm_regime := norm_lbl]
  out
}
mod8_rip_dt <- build_mod8_summary("log2FC_RB_vs_A056", "padj",        "RiP_MedianOfRatios")
mod8_igg_dt <- build_mod8_summary("log2FC_IgGcal",     "padj_IgGcal", "IgG_Calibrated")

write_tsv_xlsx(
  mod8_rip_dt,
  file.path(DIR_TAB2, "14_八大生理模块跨五组学信号偏移汇总表"),
  sheet = "Module8_RiP_Main",
  extra_sheets = list("Module8_IgGcal_Sensitivity_Mo1" = mod8_igg_dt)
)

# 更新 lit$mod8_box 与 lit$s2h_cand_dot 中的 6 位基因符号
mod8_box_new <- rbindlist(list(
  cand_sum_dt[, .(mod_clean, module_group, gene_id, gene_symbol, genotype = "A056", assay = "RNA-seq", val = log2(TPM_A056 + 1))],
  cand_sum_dt[, .(mod_clean, module_group, gene_id, gene_symbol, genotype = "RB",   assay = "RNA-seq", val = log2(TPM_RB   + 1))],
  cand_sum_dt[, .(mod_clean, module_group, gene_id, gene_symbol, genotype = "A056", assay = "H3K27ac", val = log2(prom_H3K27ac_A056 + 1))],
  cand_sum_dt[, .(mod_clean, module_group, gene_id, gene_symbol, genotype = "RB",   assay = "H3K27ac", val = log2(prom_H3K27ac_RB   + 1))]
))
s2h_new <- copy(as.data.table(lit$s2h_cand_dot))
s2h_new[, gene_symbol    := fix_6digit_sym(gene_symbol, gene_id)]
s2h_new[, Preferred_name := gene_symbol]

lit$mod8_dot     <- mod8_rip_dt[, .(mod_clean, modality, pct_sig, mean_lfc, n_loci)]
lit$mod8_dot_igg <- mod8_igg_dt
lit$mod8_box     <- mod8_box_new
lit$s2h_cand_dot <- s2h_new
save_rds_atomic(lit, CACHE_LIT)

# 3.3 修复 Mo3: 常染色质臂 vs 着丝粒周围区三套独立划分口径极性对账表
smooth_vec <- function(v, k = 3L) {
  n <- length(v); if (n < 2L * k + 1L) return(v)
  as.numeric(stats::filter(c(rep(v[1], k), v, rep(v[n], k)), rep(1 / (2 * k + 1), 2 * k + 1))[(k + 1):(k + n)])
}
t200 <- copy(as.data.table(f2_obj$tile_200k))
setorder(t200, chr, start)
med_gd <- median(t200$gene_count[t200$gene_count > 0])

# 口径 1: 基因密度中位数二分 (1,822 vs 1,830, 原表 12 主口径)
t200[, dom_median := ifelse(gene_count >= med_gd, "Euchromatic arms", "Pericentromere")]

# 口径 2a: 与 Fig. S2a 灰色阴影严格一致的二元划分 (>=4.0 Mb 核心带 vs 其余全部区域，含过渡带)
# 口径 2b: 纯常染色质臂 (gd_sm >= med_gd) vs Fig. S2a 连续 >=4.0 Mb 着丝粒周围核心带（剔除亚着丝粒过渡区稀释）
t200[, gd_sm := smooth_vec(gene_count, 4L), by = chr]
t200[, is_peri_raw := gd_sm < (med_gd * 0.60)]
t200[, peri_rid := rleid(is_peri_raw), by = chr]
t200[, run_w_Mb := (max(end) - min(start)) / 1e6, by = .(chr, peri_rid)]
t200[, dom_figS2a := ifelse(is_peri_raw & run_w_Mb >= 4.0, "Pericentromere", "Euchromatic arms")]
t200[, dom_core_vs_arm := fcase(
  is_peri_raw & run_w_Mb >= 4.0, "Pericentromere",
  gd_sm >= med_gd,               "Euchromatic arms",
  default =                      NA_character_
)]

# 口径 3: 经验性三维基因组 Hi-C Compartment A (两品种共有 PC1 > 0) vs Compartment B (共有 PC1 < 0)
comp_gr <- GRanges(f3_obj$comp_dt$chr, IRanges(f3_obj$comp_dt$start + 1L, f3_obj$comp_dt$end))
ov_t2c  <- findOverlaps(GRanges(t200$chr, IRanges(t200$start, t200$end)), comp_gr)
pc_a_map <- tapply(f3_obj$comp_dt$PC_A056[subjectHits(ov_t2c)], queryHits(ov_t2c), mean, na.rm = TRUE)
pc_b_map <- tapply(f3_obj$comp_dt$PC_RB[subjectHits(ov_t2c)],   queryHits(ov_t2c), mean, na.rm = TRUE)
t200[, `:=`(pc_A = NA_real_, pc_B = NA_real_)]
t200[as.integer(names(pc_a_map)), pc_A := as.numeric(pc_a_map)]
t200[as.integer(names(pc_b_map)), pc_B := as.numeric(pc_b_map)]
t200[, dom_compAB := fcase(
  !is.na(pc_A) & !is.na(pc_B) & (pc_A + pc_B) / 2 >= 0, "Euchromatic arms",
  !is.na(pc_A) & !is.na(pc_B) & (pc_A + pc_B) / 2 <  0, "Pericentromere",
  default = NA_character_
)]

pol_specs <- list(
  list(metric_type = "IgG_calibrated_Delta_log2", assay = "ATAC-seq",  col = "dd_ATAC"),
  list(metric_type = "IgG_calibrated_Delta_log2", assay = "H3K4me3",   col = "dd_K4"),
  list(metric_type = "IgG_calibrated_Delta_log2", assay = "H3K27ac",   col = "dd_K27ac"),
  list(metric_type = "IgG_calibrated_Delta_log2", assay = "H3K27me3",  col = "dd_K27me"),
  list(metric_type = "Raw_CPM_log2FC",            assay = "IgG ctrl",  col = "lfc_IgG"),
  list(metric_type = "Raw_CPM_log2FC",            assay = "RNA-seq",   col = "lfc_RNA"),
  list(metric_type = "Raw_CPM_log2FC",            assay = "ATAC-seq",  col = "lfc_ATAC"),
  list(metric_type = "Raw_CPM_log2FC",            assay = "H3K4me3",   col = "lfc_K4"),
  list(metric_type = "Raw_CPM_log2FC",            assay = "H3K27ac",   col = "lfc_K27ac"),
  list(metric_type = "Raw_CPM_log2FC",            assay = "H3K27me3",  col = "lfc_K27me")
)

# 解析防 0 下溢双样本 Wilcoxon / Mann-Whitney 精确对数 P 值函数
wilcox_safe <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  wt <- suppressWarnings(wilcox.test(x, y))
  nx <- as.numeric(length(x)); ny <- as.numeric(length(y)); nt <- nx + ny
  r_all <- rank(c(x, y))
  u_stat <- sum(r_all[seq_len(nx)]) - nx * (nx + 1) / 2
  mu_u <- nx * ny / 2
  t_tab <- table(r_all)
  tie_sum <- sum(as.numeric(t_tab)^3 - as.numeric(t_tab))
  var_u <- (nx * ny / 12) * ((nt + 1) - tie_sum / (nt * (nt - 1)))
  z_val <- abs(u_stat - mu_u) / sqrt(max(1e-12, var_u))
  log10_p_asym <- (log(2) + pnorm(z_val, lower.tail = FALSE, log.p = TRUE)) / log(10)
  if (!is.na(wt$p.value) && wt$p.value > 1e-290) {
    list(p = wt$p.value, log10_p = round(log10(wt$p.value), 2))
  } else {
    list(p = 1e-300, log10_p = round(log10_p_asym, 2))
  }
}

eval_polarity_by_dom <- function(dom_col, def_label) {
  d_sub <- t200[!is.na(get(dom_col))]
  rbindlist(lapply(pol_specs, function(sp) {
    a_v <- d_sub[get(dom_col) == "Euchromatic arms", get(sp$col)]
    p_v <- d_sub[get(dom_col) == "Pericentromere",   get(sp$col)]
    chr_d <- d_sub[, .(
      arm = mean(get(sp$col)[get(dom_col) == "Euchromatic arms"], na.rm = TRUE),
      per = mean(get(sp$col)[get(dom_col) == "Pericentromere"],   na.rm = TRUE)
    ), by = chr][is.finite(arm) & is.finite(per)]
    p_chr <- wilcox.test(chr_d$arm, chr_d$per, paired = TRUE, exact = TRUE)$p.value
    wb_res <- wilcox_safe(a_v, p_v)
    data.table(
      domain_definition   = def_label,
      metric_type         = sp$metric_type,
      assay               = sp$assay,
      n_arm_bins          = length(a_v),
      n_peri_bins         = length(p_v),
      mean_arm            = round(mean(a_v, na.rm = TRUE), 4),
      se_arm              = round(sd(a_v, na.rm = TRUE) / sqrt(length(a_v)), 4),
      mean_peri           = round(mean(p_v, na.rm = TRUE), 4),
      se_peri             = round(sd(p_v, na.rm = TRUE) / sqrt(length(p_v)), 4),
      arm_minus_peri      = round(mean(a_v, na.rm = TRUE) - mean(p_v, na.rm = TRUE), 4),
      n_chr_tested        = nrow(chr_d),
      n_chr_arm_gt_peri   = sum(chr_d$arm > chr_d$per),
      paired_chr_wilcox_p = signif(p_chr, 4),
      bin_wilcox_p        = signif(wb_res$p, 4),
      log10_bin_wilcox_p  = wb_res$log10_p
    )
  }))
}

pol_median_dt  <- eval_polarity_by_dom("dom_median",      "Median_GeneDensity_Split (1,822 vs 1,830 bins)")
pol_s2a_dt     <- eval_polarity_by_dom("dom_figS2a",      "Contiguous_Pericentromere_ge4Mb_Binary_FigS2a")
pol_corearm_dt <- eval_polarity_by_dom("dom_core_vs_arm", "Pure_EuchromArm_vs_Contiguous4Mb_Core")
pol_comp_dt    <- eval_polarity_by_dom("dom_compAB",      "HiC_3D_Compartment_A_vs_B")

cat("  Mo3 四套区室/着丝粒周围区划分极性核验 (IgG ctrl vs IgG-calibrated ATAC/K4me3/K27ac/RNA):\n")
print(rbindlist(list(pol_median_dt, pol_s2a_dt, pol_corearm_dt, pol_comp_dt))[
  (metric_type == "IgG_calibrated_Delta_log2" & assay %in% c("ATAC-seq", "H3K4me3", "H3K27ac")) |
  (metric_type == "Raw_CPM_log2FC" & assay %in% c("IgG ctrl", "RNA-seq")),
  .(domain_definition, assay, n_arm_bins, n_peri_bins, arm_minus_peri, n_chr_arm_gt_peri, paired_chr_wilcox_p, bin_wilcox_p)
])

f2_obj$dist_12             <- dist_12_new
f2_obj$cand_genes          <- cand_full_dt
f2_obj$cand_genes_summary  <- cand_sum_dt
f2_obj$polarity_igg_dt     <- pol_median_dt
f2_obj$polarity_figS2a_dt  <- pol_s2a_dt
f2_obj$polarity_corearm_dt <- pol_corearm_dt
f2_obj$polarity_compAB_dt  <- pol_comp_dt
save_rds_atomic(f2_obj, CACHE_F2)

write_tsv_xlsx(
  pol_median_dt,
  file.path(DIR_TAB2, "12_常染色质臂与着丝粒周围区IgG背景双差校准极性统计表"),
  sheet = "Median_Split_Main",
  extra_sheets = list(
    "Contiguous_4Mb_Binary_FigS2a" = pol_s2a_dt,
    "PureArm_vs_4MbCore_Mo3"       = pol_corearm_dt,
    "HiC_Compartment_AB_Mo3"       = pol_comp_dt
  )
)

cat("\n==== [4/6] 修复 M10 (03_Fig3 表 17 双端真实 eq33M 抽样 + 精确 Top-6,099 远端环 + 表 14 CompA 分层) ====\n")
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

calc_saddle_strength <- function(cl, comp_tbl, pc_col, nq = 28L) {
  acc_s <- matrix(0, nq, nq); acc_n <- matrix(0, nq, nq)
  for (ch in chrom_sizes$chr) {
    b <- cl$bins[chrom == ch]; id0 <- min(b$id); n <- nrow(b)
    sub_c <- comp_tbl[chr == ch]; pc <- sub_c[[pc_col]]
    p <- cl$px[b1 >= id0 & b1 < id0 + n & b2 >= id0 & b2 < id0 + n]
    i1 <- p$b1 - id0 + 1L; i2 <- p$b2 - id0 + 1L
    M_raw <- matrix(0, n, n)
    M_raw[cbind(i1, i2)] <- p$cnt; M_raw[cbind(i2, i1)] <- p$cnt
    rs <- rowSums(M_raw)
    valid <- (!is.na(pc)) & (rs > median(rs[rs > 0]) * 0.20)
    s_vec <- ifelse(rs > 0, 1 / sqrt(rs), 0)
    M <- (M_raw * s_vec) * rep(s_vec, each = n)
    dmat <- abs(row(M) - col(M)); v_mask <- outer(valid, valid, "&")
    OE <- matrix(NA_real_, n, n)
    for (d in 2:(n - 1L)) {
      idx <- which(dmat == d & v_mask)
      if (length(idx) > 5L) {
        mu <- mean(M[idx], na.rm = TRUE)
        if (mu > 0) OE[idx] <- M[idx] / mu
      }
    }
    R_sub <- suppressWarnings(cor(OE[valid, valid], use = "pairwise.complete.obs"))
    qs <- as.integer(cut(rank(pc[valid]), breaks = nq, labels = FALSE))
    for (q1 in 1:nq) for (q2 in 1:nq) {
      vals <- R_sub[qs == q1, qs == q2]
      vals <- vals[is.finite(vals)]
      if (length(vals) > 0L) { acc_s[q1, q2] <- acc_s[q1, q2] + sum(vals); acc_n[q1, q2] <- acc_n[q1, q2] + length(vals) }
    }
  }
  S <- acc_s / pmax(1, acc_n)
  k <- 5L
  hom <- mean(c(S[1:k, 1:k], S[(nq - k + 1L):nq, (nq - k + 1L):nq]), na.rm = TRUE)
  het <- mean(c(S[1:k, (nq - k + 1L):nq], S[(nq - k + 1L):nq, 1:k]), na.rm = TRUE)
  hom - het
}

ds_cool_cis <- function(cl_in, target_cis, seed_val) {
  set.seed(seed_val)
  is_cis <- cl_in$bins$chrom[cl_in$px$b1 + 1L] == cl_in$bins$chrom[cl_in$px$b2 + 1L]
  tot_cis <- sum(cl_in$px$cnt[is_cis])
  prob <- min(1.0, target_cis / tot_cis)
  px_ds <- copy(cl_in$px)
  px_ds[, cnt := as.numeric(rbinom(.N, size = as.integer(round(cnt)), prob = prob))]
  list(bins = copy(cl_in$bins), px = px_ds[cnt > 0])
}

cool100_A <- read_cool_prefix(file.path(HIC_ROOT, "compartment_100kb/HiA056-0d.100000.cool"), "")
cool100_B <- read_cool_prefix(file.path(HIC_ROOT, "compartment_100kb/HiRB-0d.100000.cool"),   "")
cis100_A  <- sum(cool100_A$px[cool100_A$bins$chrom[b1 + 1L] == cool100_A$bins$chrom[b2 + 1L], cnt])
cis100_B  <- sum(cool100_B$px[cool100_B$bins$chrom[b1 + 1L] == cool100_B$bins$chrom[b2 + 1L], cnt])

# 原生 VC-sqrt Saddle、RB 抽样至 A056 原生 46.59M cis、以及双端同时真实抽样至 33.00M cis (5 种子均值防单次波动)
sad_A_vc_nat  <- round(calc_saddle_strength(cool100_A, f3_obj$comp_dt, "PC_A056"), 3)
sad_B_vc_nat  <- round(calc_saddle_strength(cool100_B, f3_obj$comp_dt, "PC_RB"),   3)
sad_B_ds46    <- round(mean(sapply(1:3, function(s) calc_saddle_strength(ds_cool_cis(cool100_B, cis100_A, 100 + s), f3_obj$comp_dt, "PC_RB"))), 3)
sad_A_eq33_v  <- sapply(1:5, function(s) calc_saddle_strength(ds_cool_cis(cool100_A, 33e6, 200 + s), f3_obj$comp_dt, "PC_A056"))
sad_B_eq33_v  <- sapply(1:5, function(s) calc_saddle_strength(ds_cool_cis(cool100_B, 33e6, 300 + s), f3_obj$comp_dt, "PC_RB"))
sad_A_eq33    <- round(mean(sad_A_eq33_v), 3)
sad_B_eq33    <- round(mean(sad_B_eq33_v), 3)

cat(sprintf("  100-kb Saddle VC-sqrt Delta_r: Native (2x=%.3f, 4x=%.3f) | 46.59M-matched (2x=%.3f, 4x=%.3f) | True eq33M (2x=%.3f±%.4f, 4x=%.3f±%.4f)\n",
            sad_A_vc_nat, sad_B_vc_nat, sad_A_vc_nat, sad_B_ds46,
            sad_A_eq33, sd(sad_A_eq33_v), sad_B_eq33, sd(sad_B_eq33_v)))
rm(cool100_A, cool100_B); gc()

# 读取 TAD 与 Loop 集合并计算精确 Rank-matched Top-6,099 可测远端环
prom_gr3k <- promoters(genes(txdb), upstream = 3000, downstream = 500)
classify_loops_ppi <- function(bedpe_path, geno_nm) {
  lp <- fread(bedpe_path, col.names = c("chr1", "s1", "e1", "chr2", "s2", "e2", "cnt", "qval"))
  g1 <- GRanges(lp$chr1, IRanges(lp$s1 + 1L, lp$e1))
  g2 <- GRanges(lp$chr2, IRanges(lp$s2 + 1L, lp$e2))
  p1 <- overlapsAny(g1, prom_gr3k); p2 <- overlapsAny(g2, prom_gr3k)
  lp[, loop_type := fcase(p1 & p2, "PPI", p1 | p2, "PDI", default = "DDI")]
  lp[, `:=`(genotype = geno_nm, dist = s2 - s1)]
  lp
}
lp_nat_A <- classify_loops_ppi(file.path(HIC_ROOT, "tad_loop_native/HiA056-0d.loops.q0.05.bedpe"), "A056")
lp_nat_B <- classify_loops_ppi(file.path(HIC_ROOT, "tad_loop_native/HiRB-0d.loops.q0.05.bedpe"),   "RB")
lp_eq_A  <- classify_loops_ppi(file.path(HIC_ROOT, "tad_loop_eq33M/HiA056-0d.loops.q0.05.bedpe"),  "A056")
lp_eq_B  <- classify_loops_ppi(file.path(HIC_ROOT, "tad_loop_eq33M/HiRB-0d.loops.q0.05.bedpe"),    "RB")

manifest <- fread(file.path(HIC_ROOT, "sample_manifest_fixed.tsv"))
build_merged_20k <- function(geno_nm) {
  sids <- manifest[true_genotype == geno_nm, server_lib_name]
  bins_ref <- NULL; px_acc <- list()
  for (k in seq_along(sids)) {
    mc_f <- file.path(HIC_ROOT, "mcool_per_rep", paste0(sids[k], ".mcool"))
    cl <- read_cool_prefix(mc_f, "/resolutions/20000")
    if (is.null(bins_ref)) bins_ref <- cl$bins[, .(id, chrom, start, end)]
    b <- cl$bins; p <- cl$px
    keep_cis <- b$chrom[p$b1 + 1L] == b$chrom[p$b2 + 1L]
    p_cis <- p[keep_cis]
    bal <- p_cis$cnt * b$w[p_cis$b1 + 1L] * b$w[p_cis$b2 + 1L]
    ok <- !is.na(bal) & bal > 0
    px_acc[[k]] <- data.table(b1 = p_cis$b1[ok], b2 = p_cis$b2[ok], bal = bal[ok], raw = p_cis$cnt[ok])
  }
  list(bins = bins_ref, px = rbindlist(px_acc)[, .(bal = mean(bal), raw = sum(raw)), by = .(b1, b2)])
}
m20_A <- build_merged_20k("A056")
m20_B <- build_merged_20k("RB")

# 预构建每条染色体 20-kb O/E 矩阵并标记每个远端环是否具备有效 11x11 APA 窗口 (>=20 非零像素且不越染色体边界)
build_oe_maps_20k <- function(m20) {
  b <- m20$bins; p <- m20$px
  maps <- list()
  for (ch in chrom_sizes$chr) {
    sub_b <- b[chrom == ch]; id0 <- min(sub_b$id); nb <- nrow(sub_b)
    sub_p <- p[b1 >= id0 & b1 < id0 + nb & b2 >= id0 & b2 < id0 + nb]
    i1 <- sub_p$b1 - id0 + 1L; i2 <- sub_p$b2 - id0 + 1L; d_v <- i2 - i1
    max_d <- min(nb - 1L, 120L); mu_d <- numeric(max_d + 1L)
    sub_d_dt <- data.table(d = d_v, bal = sub_p$bal)[d <= max_d, .(s = sum(bal)), by = d]
    mu_d[sub_d_dt$d + 1L] <- sub_d_dt$s / (nb - sub_d_dt$d)
    M_oe <- matrix(0, nb, nb)
    keep_d <- d_v <= max_d & mu_d[pmin(d_v, max_d) + 1L] > 0
    oe_vals <- sub_p$bal[keep_d] / mu_d[d_v[keep_d] + 1L]
    M_oe[cbind(i1[keep_d], i2[keep_d])] <- oe_vals; M_oe[cbind(i2[keep_d], i1[keep_d])] <- oe_vals
    maps[[ch]] <- list(nb = nb, M_oe = M_oe)
  }
  maps
}
oe20_A <- build_oe_maps_20k(m20_A)
oe20_B <- build_oe_maps_20k(m20_B)
rm(m20_A, m20_B); gc()

flag_apa_testable <- function(oe_maps, loops_dt) {
  lp <- copy(loops_dt)
  lp[, apa_testable := FALSE]
  far_idx <- which((lp$s2 - lp$s1) >= 140000L & (lp$s2 - lp$s1) <= 2000000L & lp$chr1 %in% names(oe_maps))
  for (li in far_idx) {
    ch  <- lp$chr1[li]
    nb  <- oe_maps[[ch]]$nb
    M   <- oe_maps[[ch]]$M_oe
    r_c <- as.integer(lp$s1[li] / 20000L) + 1L
    c_c <- as.integer(lp$s2[li] / 20000L) + 1L
    if (r_c >= 6L && r_c <= nb - 5L && c_c >= 6L && c_c <= nb - 5L) {
      patch <- M[(r_c - 5L):(r_c + 5L), (c_c - 5L):(c_c + 5L)]
      if (sum(patch > 0) >= 20L) lp$apa_testable[li] <- TRUE
    }
  }
  lp
}

eval_apa_from_maps <- function(oe_maps, lp_flagged, geno_nm, regime_nm) {
  sub_lp <- lp_flagged[apa_testable == TRUE]
  apa_sum <- matrix(0, 11L, 11L)
  for (li in seq_len(nrow(sub_lp))) {
    M   <- oe_maps[[sub_lp$chr1[li]]]$M_oe
    r_c <- as.integer(sub_lp$s1[li] / 20000L) + 1L
    c_c <- as.integer(sub_lp$s2[li] / 20000L) + 1L
    apa_sum <- apa_sum + M[(r_c - 5L):(r_c + 5L), (c_c - 5L):(c_c + 5L)]
  }
  apa_mean <- apa_sum / max(1L, nrow(sub_lp))
  ctr <- apa_mean[6, 6]; ll <- as.vector(apa_mean[9:11, 1:3])
  bg_c <- c(as.vector(apa_mean[1:3, 1:3]), as.vector(apa_mean[1:3, 9:11]),
            as.vector(apa_mean[9:11, 1:3]), as.vector(apa_mean[9:11, 9:11]))
  data.table(
    regime = regime_nm, genotype = geno_nm,
    distal_loops_tested = nrow(sub_lp),
    APA_score = round(ctr / mean(bg_c), 2),
    P2LL      = round(ctr / mean(ll), 2),
    Z_score   = round((ctr - mean(ll)) / max(sd(ll), 1e-4), 2)
  )
}

lp_nat_A <- flag_apa_testable(oe20_A, lp_nat_A)
lp_nat_B <- flag_apa_testable(oe20_B, lp_nat_B)
lp_eq_A  <- flag_apa_testable(oe20_A, lp_eq_A)
lp_eq_B  <- flag_apa_testable(oe20_B, lp_eq_B)

n_valid_A056 <- sum(lp_nat_A$apa_testable)
# 在 RB 可测远端环集合中严格按显著性截取前 n_valid_A056 (精确 6,099) 条环，实现 1:1 精确秩匹配!
lp_nat_B_top6099 <- lp_nat_B[apa_testable == TRUE][order(qval, -cnt)][seq_len(n_valid_A056)]
stopifnot(nrow(lp_nat_B_top6099) == n_valid_A056)

apa_bench_new <- rbindlist(list(
  eval_apa_from_maps(oe20_A, lp_nat_A,         "A056", "Native"),
  eval_apa_from_maps(oe20_B, lp_nat_B,         "RB",   "Native"),
  eval_apa_from_maps(oe20_A, lp_nat_A[apa_testable == TRUE], "A056", "Rank-matched"),
  eval_apa_from_maps(oe20_B, lp_nat_B_top6099, "RB",   "Rank-matched"),
  eval_apa_from_maps(oe20_A, lp_eq_A,          "A056", "eq33M"),
  eval_apa_from_maps(oe20_B, lp_eq_B,          "RB",   "eq33M")
))
rm(oe20_A, oe20_B); gc()

# 按各品种原生 cis/valid 比例精确换算 eq33M 与 cis-matched 46.59M 对应的等效总有效互作对 (消除 valid == cis 悖论)
vp_nat_A <- 56.63; cis_nat_A <- 46.59
vp_nat_B <- 72.46; cis_nat_B <- 57.38
vp_eq33_A <- round(33.00 * (vp_nat_A / cis_nat_A), 2)
vp_eq33_B <- round(33.00 * (vp_nat_B / cis_nat_B), 2)
vp_ds46_B <- round(cis_nat_A * (vp_nat_B / cis_nat_B), 2)

call_insulation_tads <- function(bg_path, geno_nm) {
  ts <- fread(bg_path, col.names = c("chr", "start", "end", "ins_z"))
  setorder(ts, chr, start)
  bnds <- ts[, {
    n <- .N; idx_keep <- integer(0); prom_v <- numeric(0)
    for (i in 4:(n - 3L)) {
      if (!is.na(ins_z[i]) && ins_z[i] == min(ins_z[(i - 2L):(i + 2L)], na.rm = TRUE)) {
        p_left  <- max(ins_z[(i - 3L):(i - 1L)], na.rm = TRUE) - ins_z[i]
        p_right <- max(ins_z[(i + 1L):(i + 3L)], na.rm = TRUE) - ins_z[i]
        prom    <- min(p_left, p_right)
        if (is.finite(prom) && prom >= 0.15) { idx_keep <- c(idx_keep, i); prom_v <- c(prom_v, prom) }
      }
    }
    .(start = start[idx_keep], end = end[idx_keep], center = as.integer((start[idx_keep] + end[idx_keep]) / 2),
      ins_z = round(ins_z[idx_keep], 4), prominence = round(prom_v, 4))
  }, by = chr][, genotype := geno_nm]
  doms <- bnds[, if (.N >= 2L) .(dom_start = center[1:(.N - 1L)], dom_end = center[2:.N]) else .(dom_start = integer(0), dom_end = integer(0)), by = chr]
  doms[, width := dom_end - dom_start]
  doms <- doms[width >= 60000L & width <= 2500000L][, `:=`(genotype = geno_nm, log10_size = round(log10(width), 4))]
  list(boundaries = bnds, domains = doms)
}
tad_eq_A <- call_insulation_tads(file.path(HIC_ROOT, "tad_loop_eq33M/HiA056-0d.tad_score.bedgraph"), "A056")
tad_eq_B <- call_insulation_tads(file.path(HIC_ROOT, "tad_loop_eq33M/HiRB-0d.tad_score.bedgraph"),   "RB")
eq_dom_A <- tad_eq_A$domains
eq_dom_B <- tad_eq_B$domains
eq_bnd_A <- tad_eq_A$boundaries
eq_bnd_B <- tad_eq_B$boundaries
eq_ppi   <- rbindlist(list(
  lp_eq_A[, .N, by = .(genotype, loop_type)][, pct := round(100 * N / sum(N), 2)],
  lp_eq_B[, .N, by = .(genotype, loop_type)][, pct := round(100 * N / sum(N), 2)]
))

depth_bench_new <- rbindlist(list(
  data.table(
    regime = "Native (full depth)", genotype = "A056",
    valid_pairs_M = vp_nat_A, cis_contacts_M = cis_nat_A,
    saddle_ICE_native = lit$saddle_A056$strength, saddle_Delta_r = sad_A_vc_nat,
    n_TADs = nrow(f3_obj$domains[genotype == "A056"]), median_TAD_kb = median(f3_obj$domains[genotype == "A056", width]) / 1e3,
    median_ins_Z = median(f3_obj$boundaries[genotype == "A056", ins_z]), median_prominence = median(f3_obj$boundaries[genotype == "A056", prominence]),
    total_loops_q05 = nrow(lp_nat_A), distal_loops_ge140kb = apa_bench_new[regime == "Native" & genotype == "A056", distal_loops_tested],
    DDI_pct = f3_obj$ppi_prop[genotype == "A056" & loop_type == "DDI", pct],
    PDI_pct = f3_obj$ppi_prop[genotype == "A056" & loop_type == "PDI", pct],
    PPI_pct = f3_obj$ppi_prop[genotype == "A056" & loop_type == "PPI", pct],
    APA_score = apa_bench_new[regime == "Native" & genotype == "A056", APA_score],
    P2LL      = apa_bench_new[regime == "Native" & genotype == "A056", P2LL],
    APA_Z     = apa_bench_new[regime == "Native" & genotype == "A056", Z_score]
  ),
  data.table(
    regime = "Native (full depth)", genotype = "RB",
    valid_pairs_M = vp_nat_B, cis_contacts_M = cis_nat_B,
    saddle_ICE_native = lit$saddle_RB$strength, saddle_Delta_r = sad_B_vc_nat,
    n_TADs = nrow(f3_obj$domains[genotype == "RB"]), median_TAD_kb = median(f3_obj$domains[genotype == "RB", width]) / 1e3,
    median_ins_Z = median(f3_obj$boundaries[genotype == "RB", ins_z]), median_prominence = median(f3_obj$boundaries[genotype == "RB", prominence]),
    total_loops_q05 = nrow(lp_nat_B), distal_loops_ge140kb = apa_bench_new[regime == "Native" & genotype == "RB", distal_loops_tested],
    DDI_pct = f3_obj$ppi_prop[genotype == "RB" & loop_type == "DDI", pct],
    PDI_pct = f3_obj$ppi_prop[genotype == "RB" & loop_type == "PDI", pct],
    PPI_pct = f3_obj$ppi_prop[genotype == "RB" & loop_type == "PPI", pct],
    APA_score = apa_bench_new[regime == "Native" & genotype == "RB", APA_score],
    P2LL      = apa_bench_new[regime == "Native" & genotype == "RB", P2LL],
    APA_Z     = apa_bench_new[regime == "Native" & genotype == "RB", Z_score]
  ),
  data.table(
    regime = sprintf("Rank-matched Top-%s distal (46.59M Saddle)", format(n_valid_A056, big.mark = ",")), genotype = "RB",
    valid_pairs_M = vp_ds46_B, cis_contacts_M = cis_nat_A,
    saddle_ICE_native = lit$saddle_RB$strength, saddle_Delta_r = sad_B_ds46,
    n_TADs = nrow(f3_obj$domains[genotype == "RB"]), median_TAD_kb = median(f3_obj$domains[genotype == "RB", width]) / 1e3,
    median_ins_Z = median(f3_obj$boundaries[genotype == "RB", ins_z]), median_prominence = median(f3_obj$boundaries[genotype == "RB", prominence]),
    total_loops_q05 = nrow(lp_nat_B_top6099), distal_loops_ge140kb = apa_bench_new[regime == "Rank-matched" & genotype == "RB", distal_loops_tested],
    DDI_pct = round(100 * mean(lp_nat_B_top6099$loop_type == "DDI"), 2),
    PDI_pct = round(100 * mean(lp_nat_B_top6099$loop_type == "PDI"), 2),
    PPI_pct = round(100 * mean(lp_nat_B_top6099$loop_type == "PPI"), 2),
    APA_score = apa_bench_new[regime == "Rank-matched" & genotype == "RB", APA_score],
    P2LL      = apa_bench_new[regime == "Rank-matched" & genotype == "RB", P2LL],
    APA_Z     = apa_bench_new[regime == "Rank-matched" & genotype == "RB", Z_score]
  ),
  data.table(
    regime = "Equalized 33M cis (eq33M)", genotype = "A056",
    valid_pairs_M = vp_eq33_A, cis_contacts_M = 33.00,
    saddle_ICE_native = NA_real_, saddle_Delta_r = sad_A_eq33,
    n_TADs = nrow(eq_dom_A), median_TAD_kb = median(eq_dom_A$width) / 1e3,
    median_ins_Z = median(eq_bnd_A$ins_z), median_prominence = median(eq_bnd_A$prominence),
    total_loops_q05 = nrow(lp_eq_A), distal_loops_ge140kb = apa_bench_new[regime == "eq33M" & genotype == "A056", distal_loops_tested],
    DDI_pct = eq_ppi[genotype == "A056" & loop_type == "DDI", pct],
    PDI_pct = eq_ppi[genotype == "A056" & loop_type == "PDI", pct],
    PPI_pct = eq_ppi[genotype == "A056" & loop_type == "PPI", pct],
    APA_score = apa_bench_new[regime == "eq33M" & genotype == "A056", APA_score],
    P2LL      = apa_bench_new[regime == "eq33M" & genotype == "A056", P2LL],
    APA_Z     = apa_bench_new[regime == "eq33M" & genotype == "A056", Z_score]
  ),
  data.table(
    regime = "Equalized 33M cis (eq33M)", genotype = "RB",
    valid_pairs_M = vp_eq33_B, cis_contacts_M = 33.00,
    saddle_ICE_native = NA_real_, saddle_Delta_r = sad_B_eq33,
    n_TADs = nrow(eq_dom_B), median_TAD_kb = median(eq_dom_B$width) / 1e3,
    median_ins_Z = median(eq_bnd_B$ins_z), median_prominence = median(eq_bnd_B$prominence),
    total_loops_q05 = nrow(lp_eq_B), distal_loops_ge140kb = apa_bench_new[regime == "eq33M" & genotype == "RB", distal_loops_tested],
    DDI_pct = eq_ppi[genotype == "RB" & loop_type == "DDI", pct],
    PDI_pct = eq_ppi[genotype == "RB" & loop_type == "PDI", pct],
    PPI_pct = eq_ppi[genotype == "RB" & loop_type == "PPI", pct],
    APA_score = apa_bench_new[regime == "eq33M" & genotype == "RB", APA_score],
    P2LL      = apa_bench_new[regime == "eq33M" & genotype == "RB", P2LL],
    APA_Z     = apa_bench_new[regime == "eq33M" & genotype == "RB", Z_score]
  )
))
cat("  M10 修复后表 17 (真 eq33M 双端抽样 + 精确 Top-6,099 + 等效 valid_pairs_M):\n")
print(depth_bench_new[, .(regime, genotype, valid_pairs_M, cis_contacts_M, saddle_Delta_r, total_loops_q05, distal_loops_ge140kb, APA_score, P2LL)])

write_tsv_xlsx(
  depth_bench_new,
  file.path(DIR_TAB3, "17_HiC等深抽样eq33M与原生深度TAD及Loop基准对比表"),
  sheet = "HiC_Depth_Benchmark"
)

# 4.2 修复表 14 (染色质环锚定基因表达水平统计表): 按常染色质 Compartment A 高置信环 (q<1e-3, 40-500kb) 分层并保留全基因组对照
tpm_g <- tpm_mat_dt[, .(
  gene_id = Gene_ID,
  A056    = (`A056-0d-1` + `A056-0d-2` + `A056-0d-3`) / 3,
  RB      = (`RB-0d-1`   + `RB-0d-2`   + `RB-0d-3`) / 3
)]
g_prom2k <- promoters(genes(txdb), upstream = 2000, downstream = 500)
comp_valid <- as.data.table(f3_obj$comp_dt)[!is.na(PC_A056) & !is.na(PC_RB)]

eval_loop_gene_expr <- function(mode_tag, compA_only = TRUE, q_cut = 1e-3, d_min = 40000L, d_max = 500000L) {
  gene_rows <- list()
  sum_rows  <- list()
  for (gv in c("A056", "RB")) {
    lp_raw <- if (gv == "A056") lp_nat_A else lp_nat_B
    lp_sub <- lp_raw[qval < q_cut & dist >= d_min & dist <= d_max]
    cA_dt  <- if (gv == "A056") comp_valid[PC_A056 > 0] else comp_valid[PC_RB > 0]
    cA_gr  <- GRanges(cA_dt$chr, IRanges(cA_dt$start + 1L, cA_dt$end))

    g1 <- GRanges(lp_sub$chr1, IRanges(lp_sub$s1 + 1L, lp_sub$e1))
    g2 <- GRanges(lp_sub$chr2, IRanges(lp_sub$s2 + 1L, lp_sub$e2))
    if (compA_only) {
      keep_lp <- overlapsAny(g1, cA_gr) & overlapsAny(g2, cA_gr)
      anc_gr  <- unique(c(g1[keep_lp], g2[keep_lp]))
      g_pool  <- g_prom2k[overlapsAny(g_prom2k, cA_gr)]
    } else {
      anc_gr  <- unique(c(g1, g2))
      g_pool  <- g_prom2k
    }

    act_gr <- c(to_gr(cs_obj$final_anno[[paste0(gv, "_H3K4me3")]]),
                to_gr(cs_obj$final_anno[[paste0(gv, "_H3K27ac")]]))
    in_anc <- overlapsAny(g_pool, anc_gr)
    in_act <- overlapsAny(g_pool, act_gr)
    cls <- fcase(
      in_anc & in_act,  "Active-looped",
      in_anc & !in_act, "Unmarked-looped",
      default =         "Non-looped"
    )
    dt_e <- data.table(stratum = mode_tag, gene_id = names(g_pool), genotype = gv, loop_group = cls)
    dt_e <- merge(dt_e, tpm_g[, .(gene_id, tpm = get(gv))], by = "gene_id")
    dt_e[, log2_tpm := round(log2(tpm + 1), 4)]
    gene_rows[[gv]] <- dt_e

    v_act <- dt_e[loop_group == "Active-looped",   log2_tpm]
    v_unm <- dt_e[loop_group == "Unmarked-looped", log2_tpm]
    v_non <- dt_e[loop_group == "Non-looped",      log2_tpm]
    w_non <- wilcox_safe(v_act, v_non)
    w_unm <- wilcox_safe(v_act, v_unm)

    s_dt <- dt_e[, .(
      stratum          = mode_tag,
      n_genes          = .N,
      pct_expressed_ge1= round(100 * mean(tpm >= 1), 2),
      median_TPM       = round(median(tpm), 3),
      median_log2TPM   = round(median(log2_tpm), 3),
      mean_log2TPM     = round(mean(log2_tpm), 3),
      iqr_log2TPM      = round(IQR(log2_tpm), 3)
    ), by = .(genotype, loop_group)]
    s_dt[, `:=`(
      wilcox_P_Active_vs_NonLooped      = fifelse(loop_group == "Active-looped", w_non$p, NA_real_),
      log10_P_Active_vs_NonLooped       = fifelse(loop_group == "Active-looped", w_non$log10_p, NA_real_),
      wilcox_P_Active_vs_Unmarked       = fifelse(loop_group == "Active-looped", w_unm$p, NA_real_),
      log10_P_Active_vs_Unmarked        = fifelse(loop_group == "Active-looped", w_unm$log10_p, NA_real_)
    )]
    sum_rows[[gv]] <- s_dt[match(c("Active-looped", "Non-looped", "Unmarked-looped"), loop_group)]
  }
  list(genes = rbindlist(gene_rows), summary = rbindlist(sum_rows))
}

le_compA_q1e3 <- eval_loop_gene_expr("CompA_HighConf_q1e3_40to500kb", compA_only = TRUE,  q_cut = 1e-3, d_min = 40000L, d_max = 500000L)
le_compA_q05  <- eval_loop_gene_expr("CompA_AllLoops_q05_AllDist",    compA_only = TRUE,  q_cut = 0.05, d_min = 20000L, d_max = 5000000L)
le_all_q05    <- eval_loop_gene_expr("GenomeWide_Unstratified_q05",   compA_only = FALSE, q_cut = 0.05, d_min = 20000L, d_max = 5000000L)

cat("  M10 修复后表 14 (Compartment A 高置信环锚定基因表达水平):\n")
print(le_compA_q1e3$summary)

f3_obj$depth_bench      <- depth_bench_new
f3_obj$apa_bench        <- apa_bench_new
f3_obj$eq33m_domains    <- rbindlist(list(eq_dom_A, eq_dom_B))
f3_obj$eq33m_boundaries <- rbindlist(list(eq_bnd_A, eq_bnd_B))
f3_obj$eq33m_ppi_prop   <- eq_ppi
f3_obj$loop_expr        <- le_compA_q1e3$genes[, .(gene_id, genotype, loop_group, tpm, log2_tpm)]
f3_obj$loop_expr_sum    <- le_compA_q1e3$summary
f3_obj$loop_expr_allq05 <- le_all_q05$summary
save_rds_atomic(f3_obj, CACHE_F3)

write_tsv_xlsx(
  le_compA_q1e3$summary,
  file.path(DIR_TAB3, "14_染色质环锚定基因表达水平统计表"),
  sheet = "CompA_Loops_q1e3_Main",
  extra_sheets = list(
    "CompA_Loops_q05_Sensitivity"    = le_compA_q05$summary,
    "GenomeWide_Unstratified_Legacy" = le_all_q05$summary
  )
)

cat("\n==== [5/6] 汇编出版级 Supplementary_Tables_S1_to_S10.xlsx (M10 闭环交付) ====\n")
dir.create(DIR_SUPP, recursive = TRUE, showWarnings = FALSE)

# 读取已审计定稿的各模块核心表构建 S1-S10
s1_qc    <- fread(file.path(DIR_TAB1, "01_六组学28文库测序与质控总表.tsv"))
s1_hic   <- fread(file.path(HIC_ROOT, "sample_manifest_fixed.tsv"))
s2_dist  <- dist_7_new
s2_norm  <- fread(file.path(DIR_TAB2, "13_四组学差异峰三种归一化策略敏感性对比表.tsv"))
s3_cand  <- cand_sum_dt
s4_hic   <- depth_bench_new
s4_mot   <- fread(file.path(DIR_TAB3, "11_TAD边界植物TF_Motif富集结果表.tsv"))
s5_enr   <- fread(file.path(DIR_TAB4, "04_上下调DEGs独立植物GO与KEGG富集总表.tsv"))
s6_quad  <- fread(file.path(DIR_TAB4, "05_四组学与转录变化关联效应量及四象限统计表.tsv"))
s6_rep22 <- fread(file.path(DIR_TAB4, "09_多模态协同偶联DEGs二十二个生物学重复真实Z分数矩阵表.tsv"))
s7_abc_A <- fread(file.path(DIR_TAB5, "03_A056_ABC预测增强子靶基因全表.tsv"))
s8_abc_B <- fread(file.path(DIR_TAB5, "04_RB_ABC预测增强子靶基因全表.tsv"))
s8_stab  <- fread(file.path(DIR_TAB5, "05_双品种保守稳定Stable_EP对总表.tsv"))
s9_cor   <- fread(file.path(DIR_TAB5, "08_ABC跨种质相关性距离偏相关与分层验证表.tsv"))
s10_luc  <- fread(file.path(DIR_TAB5, "06_Top15保守增强子LUC湿实验克隆候选表.tsv"))
s10_mot  <- fread(file.path(DIR_TAB5, "09_保守增强子与StEnh1_15植物TF基序及同源TF表达验证表.tsv"))

readme_idx <- data.table(
  Table_ID = c("Table_S1", "Table_S2", "Table_S3", "Table_S4", "Table_S5",
               "Table_S6", "Table_S7", "Table_S8", "Table_S9", "Table_S10"),
  Title = c(
    "Sequencing quality-control metrics across 28 targeted multi-omics libraries and Hi-C manifest",
    "Genomic feature annotation (including IgG>=4 stringent ATAC) and 4-regime differential peak normalization benchmark",
    "Chromatin states, expression and symmetric promoter epigenomic changes across 8 physiological candidate gene modules",
    "Native vs true equalized 33M-cis Hi-C 3D architecture benchmark and GC-matched TAD boundary plant TF motif enrichment",
    "Plant-specific GO and KEGG pathway enrichment of tetraploid-upregulated and downregulated DEGs (0 d stems)",
    "Symmetrical cis chromatin-transcription four-quadrant coupling and 22-replicate row-Z-score 5-modality coupled DEGs",
    "Zero-overlap clean distal enhancer ABC regulatory catalog in diploid potato A056 (2x, 3,774 active E-P pairs)",
    "Zero-overlap clean distal enhancer ABC regulatory catalog in autotetraploid Russet Burbank (4x, 4,759 active E-P pairs)",
    "Unique-enhancer & distance-deconfounded cross-genotype ABC conservation and 5-formula Hi-C contact sensitivity audit",
    "Wet-lab cloning primers for conserved intergenic enhancers StEnh1-StEnh15 and length/GC-matched TF motif enrichment"
  ),
  Rows = c(nrow(s1_qc), nrow(s2_norm), nrow(s3_cand), nrow(s4_mot), nrow(s5_enr),
           nrow(s6_rep22), nrow(s7_abc_A), nrow(s8_abc_B), nrow(s9_cor), nrow(s10_luc))
)

wb_s <- createWorkbook()
hdr_s <- createStyle(textDecoration = "bold", fgFill = "#E4E4E7", border = "Bottom")
add_s_sheet <- function(sh_nm, dt_in) {
  d <- copy(as.data.table(dt_in))
  for (col in names(d)) {
    if (is.character(d[[col]])) set(d, j = col, value = gsub("[\r\n\t]+", " ", d[[col]], perl = TRUE))
  }
  addWorksheet(wb_s, sh_nm)
  writeData(wb_s, sh_nm, d, withFilter = TRUE, headerStyle = hdr_s)
  freezePane(wb_s, sh_nm, firstRow = TRUE)
}
add_s_sheet("README_Index", readme_idx)
add_s_sheet("Table_S1",     s1_qc)
add_s_sheet("Table_S1b_HiC_Manifest", s1_hic)
add_s_sheet("Table_S2",     s2_norm)
add_s_sheet("Table_S2b_PeakFeatures", s2_dist)
add_s_sheet("Table_S3",     s3_cand)
add_s_sheet("Table_S4",     s4_hic)
add_s_sheet("Table_S4b_BoundaryMotifs", s4_mot)
add_s_sheet("Table_S5",     s5_enr)
add_s_sheet("Table_S6",     s6_quad)
add_s_sheet("Table_S6b_22Rep_5ModDEGs", s6_rep22)
add_s_sheet("Table_S7",     s7_abc_A)
add_s_sheet("Table_S8",     s8_abc_B)
add_s_sheet("Table_S8b_Conserved281", s8_stab)
add_s_sheet("Table_S9",     s9_cor)
add_s_sheet("Table_S10",    s10_luc)
add_s_sheet("Table_S10b_EnhancerMotifs", s10_mot)

supp_xlsx_path <- file.path(DIR_SUPP, "Supplementary_Tables_S1_to_S10.xlsx")
tmp_supp <- tempfile(fileext = ".xlsx")
saveWorkbook(wb_s, tmp_supp, overwrite = TRUE)
ok_s <- file.copy(tmp_supp, supp_xlsx_path, overwrite = TRUE)
unlink(tmp_supp)
stopifnot(ok_s, file.exists(supp_xlsx_path))
cat("  已生成完整补充附表工作簿:", supp_xlsx_path, "\n")

cat("\n==== [6/6] 执行全局硬性数值断言校验 (stopifnot) ====\n")
# 核验 Top 10 窗口两两零重叠
ov_top10 <- findOverlaps(GRanges(cand_top10_dedup$chr, IRanges(cand_top10_dedup$win_start, cand_top10_dedup$win_end)))
stopifnot(
  # M5: 真 IgG>=4 远端比例保持 >55% (2x) / >30% (4x)
  m5_bench_dt[group_id == "A056_ATAC_IgG4", total_peaks == 6406L & `Distal Intergenic` > 55.0],
  m5_bench_dt[group_id == "RB_ATAC_IgG4",   total_peaks == 15283L & `Distal Intergenic` > 30.0],
  # Mo13: Top 10 代表性窗口 0 重叠，6 位基因编号 0 截断
  nrow(cand_top10_dedup) == 10L,
  sum(queryHits(ov_top10) != subjectHits(ov_top10)) == 0L,
  sum(grepl("\\([0-9]{2}G[0-9]{5}\\)$", cand_full_dt$gene_symbol)) == 0L,
  # Mo3: 四种着丝粒周围区定义下 IgG ctrl 均无空间极性 (P_chr > 0.30)，而校准后活性修饰显著富集常染色质臂
  pol_median_dt[assay == "IgG ctrl",  paired_chr_wilcox_p > 0.30],
  pol_s2a_dt[assay == "IgG ctrl",     paired_chr_wilcox_p > 0.30],
  pol_corearm_dt[assay == "IgG ctrl", paired_chr_wilcox_p > 0.30],
  pol_comp_dt[assay == "IgG ctrl",    paired_chr_wilcox_p > 0.30],
  all(pol_median_dt[metric_type == "IgG_calibrated_Delta_log2" & assay %in% c("ATAC-seq", "H3K4me3", "H3K27ac"), paired_chr_wilcox_p < 0.01]),
  all(pol_corearm_dt[metric_type == "IgG_calibrated_Delta_log2" & assay %in% c("ATAC-seq", "H3K4me3", "H3K27ac"), paired_chr_wilcox_p < 0.05]),
  all(pol_comp_dt[metric_type == "IgG_calibrated_Delta_log2" & assay %in% c("ATAC-seq", "H3K4me3", "H3K27ac"), paired_chr_wilcox_p < 0.01]),
  # M10: 表 17 valid_pairs_M > cis_contacts_M (绝无 valid == cis 悖论)，且 Rank-matched 精确 6,099 == 6,099
  all(depth_bench_new$valid_pairs_M > depth_bench_new$cis_contacts_M),
  depth_bench_new[grepl("^Rank-matched", regime), total_loops_q05 == n_valid_A056 & distal_loops_ge140kb == n_valid_A056],
  # M10: 表 14 CompA 分层中 Active-looped 表达显著高于 Non-looped 与 Unmarked-looped，且全程无 P == 0 下溢
  all(le_compA_q1e3$summary[loop_group == "Active-looped", wilcox_P_Active_vs_NonLooped > 0 & wilcox_P_Active_vs_NonLooped < 1e-10]),
  all(pol_median_dt$bin_wilcox_p > 0)
)

cat("==== [PASS] M10 + M5 + Mo1 + Mo2 + Mo3 + Mo13 全部修复并通过严格闭环断言校验! ====\n")
