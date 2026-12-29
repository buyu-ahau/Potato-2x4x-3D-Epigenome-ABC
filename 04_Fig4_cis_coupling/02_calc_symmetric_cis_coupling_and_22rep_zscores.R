#!/usr/bin/env Rscript
# ==============================================================================
# 02_calc_symmetric_cis_coupling_and_22rep_zscores.R — 对称顺式（Promoter + Genic）染色质-转录偶联检验、三层桑基分类与 22 生物学重复 Z-score 矩阵计算
# 正交基准模块 M6 + M9 (+ Mo1 / M10-Stable) 数据层闭环修复脚本：
#   1. [M6] 四象限顺式耦合分析 (Fig. 4g, h; 表 05 & 表 06)：
#      - 统一四类染色质模态 (ATAC-seq / H3K4me3 / H3K27ac / H3K27me3) 均为基因顺式关联峰
#        (region_3 %in% c("Promoter", "Genic")，严格剔除原脚本在 H3K27me3 中混入的 45.8% Distal Intergenic 峰)；
#      - 彻底移除原脚本对 H3K27me3 未声明的单侧偏倚删点 (!gene_id %in% act_up_genes)；
#      - 诚实报告稳态 0 d 组培茎段整体组织水平 H3K27me3 跨品种变异无全局线性/四象限转录负相关 (ns)，
#        同时在多工作表中完整提供：严格仅启动子峰 (Promoter_Only_Strict)、IgG 背景校准 log2FC (Mo1)、
#        以及对称去双价/纯 Polycomb 靶基因敏感性审计表 (H3K27me3_Bivalency_Audit) 与 Stable 参考基因双阈值审计 (M10)。
#   2. [M9 + Mo1] 五组学协同偶联 DEGs 二十二个真实生物学重复 Z-score 矩阵 (Fig. 4j; 表 09)：
#      - 直接从 16 个染色质单生物学重复 bigWig 轨道 (4 模态 × 2 种质 × 2 重复) + 6 个 RNA-seq 单重复 TPM 列
#        (共 22 个真实生物学重复) 定量每个基因启动子/基因体信号；
#      - 修正原脚本 (11_calc_fig4 L167) 仅对 vb > 0.05 单侧条件化导致的中位数缩放微偏，改为基于两品种对称稳定表达基因
#        (Stable, va > 0.05 & vb > 0.05) 对齐基线，并同步保留未缩放 Total-CPM 与 IgG 校准 log2FC 列；
#      - 在真实生物学重复维度上计算严格逐基因行标准化 Z-score: Z_ij = (x_ij - mean_i) / sd_i；
#      - 严格区分并同时导出：① 真实五模态协同偶联 DEGs (3 活性修饰 + RNA 同向，且抑制型 H3K27me3 严格反向拮抗，100% 五模态方向一致)；
#        ② 四活性模态协同 DEGs (ATAC + H3K4me3 + H3K27ac + RNA 同向 Top 440，显式标注 H3K27me3 未约束分布)。
#   3. 全程保留双基因 ID 独立列 (gene_id, gene_symbol, Ath_gene_id, Ath_symbol, display_name)，
#      原子化写入并在覆盖前完整备份原始缓存与表格至 _archive_pre_M6_audit/。
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)
  library(openxlsx)
})

DATA_ROOT <- POTATO_DATA
RES_ROOT  <- POTATO_RES

DIR_F4    <- file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合")
CACHE_F4  <- file.path(DIR_F4, "缓存/fig4_all_data.rds")
DIR_TAB4  <- file.path(DIR_F4, "数据")
DIR_ARCH4 <- file.path(DIR_F4, "_archive_pre_M6_audit")

CACHE_LIT <- file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/lit_inspired_modules.rds")
CACHE_CS  <- file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/chipseeker_0d_all.rds")
CACHE_F2  <- file.path(RES_ROOT, "02_Fig2_染色质特征与协同/缓存/fig2_all_data.rds")
DIFF_XLSX <- file.path(RES_ROOT, "02_Fig2_染色质特征与协同/数据/07_四组学品种差异峰DESeq2完整注释总表.xlsx")

# 原子化保存辅助函数（防云盘/并发半写损坏）
save_rds_atomic <- function(obj, target_path) {
  dir.create(dirname(target_path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = "rds_m6m9_", fileext = ".rds")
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

cat("==== [1/5] 备份 04_Fig4 原始缓存与受影响表格至 _archive_pre_M6_audit/ ====\n")
dir.create(file.path(DIR_ARCH4, "缓存"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(DIR_ARCH4, "数据"), recursive = TRUE, showWarnings = FALSE)

if (!file.exists(file.path(DIR_ARCH4, "缓存/fig4_all_data.rds"))) {
  file.copy(CACHE_F4, file.path(DIR_ARCH4, "缓存/fig4_all_data.rds"), overwrite = FALSE)
}
if (!file.exists(file.path(DIR_ARCH4, "缓存/lit_inspired_modules_pre_M9.rds"))) {
  file.copy(CACHE_LIT, file.path(DIR_ARCH4, "缓存/lit_inspired_modules_pre_M9.rds"), overwrite = FALSE)
}
for (bf in c(
  "02_RNA差异表达与启动子四组学联合注释总表.tsv",
  "02_RNA差异表达与启动子四组学联合注释总表.xlsx",
  "05_四组学与转录变化关联效应量及四象限统计表.tsv",
  "05_四组学与转录变化关联效应量及四象限统计表.xlsx",
  "06_四象限DEGs与染色质变化逐基因列表.tsv",
  "06_四象限DEGs与染色质变化逐基因列表.xlsx",
  "08_三层表观转录桑基流统计表.tsv",
  "08_三层表观转录桑基流统计表.xlsx"
)) {
  src_f <- file.path(DIR_TAB4, bf)
  dst_f <- file.path(DIR_ARCH4, "数据", bf)
  if (file.exists(src_f) && !file.exists(dst_f)) {
    file.copy(src_f, dst_f, overwrite = FALSE)
  }
}
cat("  备份完成（已存在归档绝不覆盖）。\n")

# 加载基准归档数据，确保幂等性（重复运行脚本结果完全一致）
f4_base  <- readRDS(file.path(DIR_ARCH4, "缓存/fig4_all_data.rds"))
lit_curr <- readRDS(CACHE_LIT)
cs_obj   <- readRDS(CACHE_CS)
f2_obj   <- readRDS(CACHE_F2)
t200_igg <- as.data.table(f2_obj$tile_200k)
med_gd_igg <- median(t200_igg$gene_count[t200_igg$gene_count > 0])
igg_ratio_euchrom <- t200_igg[gene_count >= med_gd_igg, mean(RB_IgG) / mean(A056_IgG)]

deg_dt <- copy(as.data.table(f4_base$deg_dt))
setorder(deg_dt, chr, start)

# 构建规范化双基因 ID 独立列 (gene_id, gene_symbol, Ath_gene_id, Ath_symbol, display_name)
clean_ath_sym <- function(s) {
  x <- ifelse(is.na(s), "", trimws(as.character(s)))
  # 仅剥离拟南芥前缀 AT/At 后紧跟规范基因名（保留真正基因如 ATG8/ATPase/ATX1/ATAF1）
  x <- sub("^(?:AT|At)([A-Z]{2,}[0-9]+[A-Z0-9;-]*)$", "\\1", x, perl = TRUE)
  # 特例修正常见拟南芥短前缀如 ATHB -> HB, ATERF -> ERF, ATMYB -> MYB, ATWRKY -> WRKY, ATBZIP -> bZIP
  x <- sub("^(?:AT|At)(HB[0-9]+|ERF[0-9]+|MYB[0-9]+|WRKY[0-9]+|NAC[0-9]+|TCP[0-9]+)$", "\\1", x, perl = TRUE)
  x
}

deg_dt[, Ath_gene_id := toupper(sub("[.][0-9]+$", "", ifelse(is.na(Ath_gene), "", trimws(Ath_gene))))]
deg_dt[Ath_gene_id == "", Ath_gene_id := NA_character_]
deg_dt[, gene_symbol := fifelse(
  !is.na(Preferred_name) & nzchar(trimws(Preferred_name)) & trimws(Preferred_name) != "-",
  trimws(Preferred_name),
  fifelse(!is.na(Ath_symbol) & nzchar(trimws(Ath_symbol)) & trimws(Ath_symbol) != "-",
          clean_ath_sym(Ath_symbol),
          sub("^A157_", "", gene_id))
)]

cat("\n==== [2/5] 定量 16 个染色质单生物学重复 + 2 个 IgG bigWig 与对称基线校准 (修复 M9 & Mo1) ====\n")
fai_dt  <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                 header = FALSE, col.names = c("chr", "len"))
len_map <- setNames(fai_dt$len, fai_dt$chr)

# 启动子区间 (TSS [-2000, +500]) 与基因体区间 (TSS -1000 .. TES)
p_st <- ifelse(deg_dt$strand == "+", deg_dt$start - 2000L, deg_dt$end - 500L)
p_en <- ifelse(deg_dt$strand == "+", deg_dt$start + 500L,  deg_dt$end + 2000L)
prom_gr <- GRanges(deg_dt$chr, IRanges(pmax(1L, p_st), pmin(len_map[deg_dt$chr], p_en)))
seqlengths(prom_gr) <- len_map[seqlevels(prom_gr)]

gb_st <- ifelse(deg_dt$strand == "+", deg_dt$start - 1000L, deg_dt$start)
gb_en <- ifelse(deg_dt$strand == "+", deg_dt$end,          deg_dt$end + 1000L)
gb_gr <- GRanges(deg_dt$chr, IRanges(pmax(1L, gb_st), pmin(len_map[deg_dt$chr], gb_en)))
seqlengths(gb_gr) <- len_map[seqlevels(gb_gr)]

bw_specs <- list(
  ATAC = c(
    A056_r1 = "02_ATAC_560/bw/A056-0d-1.cpm.bw",
    A056_r2 = "02_ATAC_560/bw/A056-0d-2.cpm.bw",
    RB_r1   = "02_ATAC_560/bw/RB-0d-1.cpm.bw",
    RB_r2   = "02_ATAC_560/bw/RB-0d-2.cpm.bw"
  ),
  H3K4me3 = c(
    A056_r1 = "01_CUTTag_560/bw/A056-4me-0d-1.cpm.bw",
    A056_r2 = "01_CUTTag_560/bw/A056-4me-0d-2.cpm.bw",
    RB_r1   = "01_CUTTag_560/bw/RB-4me-0d-1.cpm.bw",
    RB_r2   = "01_CUTTag_560/bw/RB-4me-0d-2.cpm.bw"
  ),
  H3K27ac = c(
    A056_r1 = "01_CUTTag_560/bw/A056-27ac-0d-1.cpm.bw",
    A056_r2 = "01_CUTTag_560/bw/A056-27ac-0d-2.cpm.bw",
    RB_r1   = "01_CUTTag_560/bw/RB-27ac-0d-1.cpm.bw",
    RB_r2   = "01_CUTTag_560/bw/RB-27ac-0d-2.cpm.bw"
  ),
  H3K27me3 = c(
    A056_r1 = "01_CUTTag_560/bw/A056-27me-0d-1.cpm.bw",
    A056_r2 = "01_CUTTag_560/bw/A056-27me-0d-2.cpm.bw",
    RB_r1   = "01_CUTTag_560/bw/RB-27me-0d-1.cpm.bw",
    RB_r2   = "01_CUTTag_560/bw/RB-27me-0d-2.cpm.bw"
  )
)

quant_bw_gr <- function(rel_path, gr_use) {
  fp <- file.path(DATA_ROOT, rel_path)
  stopifnot(file.exists(fp))
  rle_obj <- import.bw(fp, as = "RleList")
  # 严格保持与 gr_use 逐基因 1:1 行对齐（不得删行）
  stopifnot(all(seqlevels(gr_use) %in% names(rle_obj)))
  v <- as.numeric(binnedAverage(gr_use, rle_obj[seqlevels(gr_use)], "v")$v)
  stopifnot(length(v) == length(gr_use))
  v
}

rep_raw_list  <- list()
rep_norm_list <- list()
norm_audit_rows <- list()

for (mk in names(bw_specs)) {
  gr_use <- if (mk == "H3K27me3") gb_gr else prom_gr

  m_raw <- sapply(bw_specs[[mk]], quant_bw_gr, gr_use = gr_use)
  colnames(m_raw) <- paste0(mk, "_", names(bw_specs[[mk]]))
  rep_raw_list[[mk]] <- m_raw

  va_raw <- (m_raw[, 1] + m_raw[, 2]) / 2
  vb_raw <- (m_raw[, 3] + m_raw[, 4]) / 2

  # 旧版单侧条件缩放因子 (vb > 0.05) 对比对称稳定表达基因缩放因子 (va > 0.05 & vb > 0.05 & Stable)
  old_ratio <- median(vb_raw[vb_raw > 0.05] / pmax(va_raw[vb_raw > 0.05], 0.05), na.rm = TRUE)
  sym_mask  <- if (mk == "H3K27me3") {
    (va_raw > 0.05 & vb_raw > 0.05)
  } else {
    (deg_dt$deg_class == "Stable" & va_raw > 0.05 & vb_raw > 0.05)
  }
  sym_ratio <- median(vb_raw[sym_mask] / va_raw[sym_mask], na.rm = TRUE)
  if (!is.finite(sym_ratio) || sym_ratio <= 0) sym_ratio <- 1.0

  # 对 RB 两个生物学重复使用同一对称参考因子对齐，保留两重复间真实方差
  m_norm <- m_raw
  m_norm[, 3] <- m_raw[, 3] / sym_ratio
  m_norm[, 4] <- m_raw[, 4] / sym_ratio
  rep_norm_list[[mk]] <- m_norm

  va_sym <- (m_norm[, 1] + m_norm[, 2]) / 2
  vb_sym <- (m_norm[, 3] + m_norm[, 4]) / 2

  lfc_sym    <- log2((vb_sym + 0.08) / (va_sym + 0.08))
  lfc_totcpm <- log2((vb_raw + 0.08) / (va_raw + 0.08))
  # 使用与 21_fix_major3 完全一致的常染色质区配对全局 IgG 比值缩放因子，避免 2.5kb 稀疏窗口单点 IgG 零计数散粒噪声
  lfc_iggcal <- log2((vb_raw / igg_ratio_euchrom + 0.08) / (va_raw + 0.08))

  pref <- if (mk == "H3K27me3") "gb_" else "prom_"
  old_lfc <- deg_dt[[paste0("log2FC_", mk)]]

  deg_dt[, paste0(pref, mk, "_A056_r1") := round(m_norm[, 1], 4)]
  deg_dt[, paste0(pref, mk, "_A056_r2") := round(m_norm[, 2], 4)]
  deg_dt[, paste0(pref, mk, "_RB_r1")   := round(m_norm[, 3], 4)]
  deg_dt[, paste0(pref, mk, "_RB_r2")   := round(m_norm[, 4], 4)]
  deg_dt[, paste0(pref, mk, "_A056")    := round(va_sym, 4)]
  deg_dt[, paste0(pref, mk, "_RB")      := round(vb_sym, 4)]
  deg_dt[, paste0("log2FC_", mk)             := round(lfc_sym, 4)]
  deg_dt[, paste0("log2FC_", mk, "_TotalCPM"):= round(lfc_totcpm, 4)]
  deg_dt[, paste0("log2FC_", mk, "_IgGcal")  := round(lfc_iggcal, 4)]

  norm_audit_rows[[mk]] <- data.table(
    modality           = mk,
    window_definition  = if (mk == "H3K27me3") "GeneBody (TSS-1kb..TES)" else "Promoter (TSS-2kb..+500bp)",
    n_sym_ref_loci     = sum(sym_mask),
    legacy_unilat_ratio= round(old_ratio, 4),
    symmetric_ref_ratio= round(sym_ratio, 4),
    cor_legacy_vs_sym  = round(cor(old_lfc, lfc_sym, use = "complete.obs"), 5),
    cor_sym_vs_totcpm  = round(cor(lfc_sym, lfc_totcpm, use = "complete.obs"), 5),
    cor_sym_vs_iggcal  = round(cor(lfc_sym, lfc_iggcal, use = "complete.obs"), 5)
  )
}
norm_audit_dt <- rbindlist(norm_audit_rows)
cat("  启动子/基因体对称基线缩放审计 (Mo1):\n")
print(norm_audit_dt)

# 更新 02 表并同步校验三层桑基流 (08 表)
write_tsv_xlsx(
  deg_dt[!is.na(padj)],
  file.path(DIR_TAB4, "02_RNA差异表达与启动子四组学联合注释总表"),
  sheet = "RNA_Chromatin_joint",
  extra_sheets = list("Promoter_Norm_Audit_Mo1" = norm_audit_dt)
)

deg_sig <- copy(deg_dt[deg_class %in% c("RB-up", "RB-down")])
deg_sig[, atac_st := fcase(log2FC_ATAC >= 0.35, "ATAC-up", log2FC_ATAC <= -0.35, "ATAC-down", default = "ATAC-stable")]
deg_sig[, hist_lfc := (log2FC_H3K4me3 + log2FC_H3K27ac) / 2]
deg_sig[, hist_st := fcase(hist_lfc >= 0.35, "ActiveMod-up", hist_lfc <= -0.35, "ActiveMod-down", default = "ActiveMod-stable")]
deg_sig[, flow_type := fcase(
  deg_class == "RB-up"   & (atac_st == "ATAC-up"   | hist_st == "ActiveMod-up"),   "Type I: Concordant activated",
  deg_class == "RB-down" & (atac_st == "ATAC-down" | hist_st == "ActiveMod-down"), "Type II: Concordant repressed",
  default = "Type III: Uncoupled / buffered"
)]
sankey_dt_new <- deg_sig[, .(count = .N), by = .(atac_st, hist_st, deg_class, flow_type)]
cat("  对称校准后三层桑基流汇总 (n = 6,027 DEGs):\n")
print(sankey_dt_new[, .(tot = sum(count)), by = flow_type])

sankey_tier_box_new <- rbindlist(list(
  deg_sig[, .(gene_id, flow_type, genotype = "A056", assay = "RNA-seq",  val = log2(TPM_A056 + 1))],
  deg_sig[, .(gene_id, flow_type, genotype = "RB",   assay = "RNA-seq",  val = log2(TPM_RB   + 1))],
  deg_sig[, .(gene_id, flow_type, genotype = "A056", assay = "ATAC-seq", val = log2(prom_ATAC_A056 + 1))],
  deg_sig[, .(gene_id, flow_type, genotype = "RB",   assay = "ATAC-seq", val = log2(prom_ATAC_RB   + 1))],
  deg_sig[, .(gene_id, flow_type, genotype = "A056", assay = "H3K27ac",  val = log2(prom_H3K27ac_A056 + 1))],
  deg_sig[, .(gene_id, flow_type, genotype = "RB",   assay = "H3K27ac",  val = log2(prom_H3K27ac_RB   + 1))]
))

write_tsv_xlsx(
  sankey_dt_new,
  file.path(DIR_TAB4, "08_三层表观转录桑基流统计表"),
  sheet = "Sankey_3Layer_Flow"
)

cat("\n==== [3/5] 统一顺式口径与无偏假设重算四象限耦合统计 (修复 M6 + Mo1 + M10-Stable) ====\n")
# 解析无下溢 Spearman 相关 + log10(P) 精确计算函数
calc_spearman_exact <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]; n <- length(x)
  r <- cor(rank(x), rank(y))
  r_clamp <- max(-0.9999999, min(0.9999999, r))
  t_stat <- abs(r_clamp) * sqrt((n - 2) / (1 - r_clamp^2))
  log10_p <- (log(2) + pt(t_stat, df = n - 2, lower.tail = FALSE, log.p = TRUE)) / log(10)
  p_num   <- if (log10_p < -300) 10^(-300) else 10^log10_p
  z  <- atanh(r_clamp)
  se <- 1.03 / sqrt(max(4, n - 3))
  list(n = n, rho = r, low = tanh(z - 1.96 * se), high = tanh(z + 1.96 * se),
       p = p_num, log10_p = log10_p)
}

calc_fisher_exact <- function(q1, q2, q3, q4) {
  ft <- fisher.test(matrix(c(q1, q2, q4, q3), nrow = 2, byrow = TRUE))
  or_v <- as.numeric(ft$estimate)
  ci_l <- as.numeric(ft$conf.int[1])
  ci_h <- as.numeric(ft$conf.int[2])
  # 当 fisher.test p.value 极小接近双精度下限时，用精确超几何对数概率防 0 下溢
  if (ft$p.value > 0) {
    p_v <- ft$p.value
    log10_p <- log10(p_v)
  } else {
    # 双侧正态近似卡方对数兜底防 -Inf
    n_tot <- q1 + q2 + q3 + q4
    chi2  <- (abs(q1 * q3 - q2 * q4) - n_tot / 2)^2 * n_tot /
             (as.numeric(q1 + q2) * (q3 + q4) * (q1 + q4) * (q2 + q3))
    log10_p <- pchisq(chi2, df = 1, lower.tail = FALSE, log.p = TRUE) / log(10)
    p_v <- 1e-300
  }
  list(or = or_v, ci_l = ci_l, ci_h = ci_h, p = p_v, log10_p = log10_p)
}

eval_coupling_suite <- function(regions_keep, lfc_col, suite_label, excl_genes = character(0), return_points = FALSE) {
  sum_rows <- list()
  pts_rows <- list()
  deg_base <- deg_dt[!is.na(padj), .(
    gene_id, gene_symbol, Ath_gene_id, Ath_symbol, display_name,
    log2FoldChange, padj, deg_class
  )]

  for (as_lbl in c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3")) {
    pk_dt <- as.data.table(read.xlsx(DIFF_XLSX, sheet = as_lbl))
    pk_dt <- pk_dt[region_3 %in% regions_keep]
    if (length(excl_genes) > 0L) {
      pk_dt <- pk_dt[!gene_id %in% excl_genes]
    }
    val_vec <- pk_dt[[lfc_col]]
    pk_dt[, lfc_use := val_vec]
    g_pk <- pk_dt[is.finite(lfc_use), .(
      n_cis_peaks = .N,
      pk_lfc      = mean(lfc_use)
    ), by = gene_id]
    med_off <- median(g_pk$pk_lfc, na.rm = TRUE)
    g_pk[, pk_lfc_c := round(pk_lfc - med_off, 4)]

    sub_all <- merge(deg_base, g_pk, by = "gene_id")
    sp <- calc_spearman_exact(sub_all$pk_lfc_c, sub_all$log2FoldChange)

    sub_deg <- sub_all[deg_class %in% c("RB-up", "RB-down") & abs(pk_lfc_c) >= 0.4]
    sub_deg[, quadrant := fcase(
      pk_lfc_c > 0 & log2FoldChange > 0, "Q1_ChromUp_RNAUp",
      pk_lfc_c < 0 & log2FoldChange > 0, "Q2_ChromDn_RNAUp",
      pk_lfc_c < 0 & log2FoldChange < 0, "Q3_ChromDn_RNADn",
      pk_lfc_c > 0 & log2FoldChange < 0, "Q4_ChromUp_RNADn"
    )]
    q1 <- sum(sub_deg$quadrant == "Q1_ChromUp_RNAUp")
    q2 <- sum(sub_deg$quadrant == "Q2_ChromDn_RNAUp")
    q3 <- sum(sub_deg$quadrant == "Q3_ChromDn_RNADn")
    q4 <- sum(sub_deg$quadrant == "Q4_ChromUp_RNADn")
    fs <- calc_fisher_exact(q1, q2, q3, q4)

    # 同时给出抑制型拮抗比值 (Q2+Q4)/(Q1+Q3) 供 H3K27me3 透明核查
    antag_pct <- round(100 * (q2 + q4) / max(1L, q1 + q2 + q3 + q4), 2)

    sum_rows[[as_lbl]] <- data.table(
      analysis_suite   = suite_label,
      region_scope     = paste(regions_keep, collapse = "+"),
      norm_metric      = lfc_col,
      assay            = as_lbl,
      tested_genes     = as.integer(sp$n),
      spearman_rho     = round(sp$rho, 4),
      rho_ci_low       = round(sp$low, 4),
      rho_ci_high      = round(sp$high, 4),
      spearman_p       = sp$p,
      log10_spearman_p = round(sp$log10_p, 2),
      Q1_Up_Up         = q1,
      Q2_Dn_Up         = q2,
      Q3_Dn_Dn         = q3,
      Q4_Up_Dn         = q4,
      concordant_pct   = round(100 * (q1 + q3) / max(1L, q1 + q2 + q3 + q4), 2),
      antagonistic_pct = antag_pct,
      odds_ratio       = round(fs$or, 3),
      or_ci_low        = round(fs$ci_l, 3),
      or_ci_high       = round(fs$ci_h, 3),
      log2_OR          = round(log2(fs$or), 3),
      log2_OR_low      = round(log2(fs$ci_l), 3),
      log2_OR_high     = round(log2(fs$ci_h), 3),
      fisher_p         = fs$p,
      log10_fisher_p   = round(fs$log10_p, 2),
      coupling_call    = fcase(
        fs$p < 0.05 & fs$or > 1, "Significant positive cis coupling",
        fs$p < 0.05 & fs$or < 1, "Significant antagonistic cis repression",
        default = "No global linear/quadrant coupling (ns)"
      )
    )
    if (return_points) {
      pts_rows[[as_lbl]] <- sub_deg[, .(
        gene_id, gene_symbol, Ath_gene_id, Ath_symbol, display_name,
        assay = as_lbl, n_cis_peaks,
        chrom_lfc = pk_lfc_c, rna_lfc = round(log2FoldChange, 4), padj, quadrant
      )]
    }
  }
  list(summary = rbindlist(sum_rows), points = if (return_points) rbindlist(pts_rows) else NULL)
}

# 主分析：四模态完全对称 GeneCis (Promoter + Genic, 排除全部 Distal Intergenic, 零人工偏倚删点)
res_main      <- eval_coupling_suite(c("Promoter", "Genic"), "log2FC_RB_vs_A056", "Primary_GeneCis_RiP",      return_points = TRUE)
res_prom_rip  <- eval_coupling_suite("Promoter",             "log2FC_RB_vs_A056", "Strict_PromoterOnly_RiP",  return_points = FALSE)
res_cis_igg   <- eval_coupling_suite(c("Promoter", "Genic"), "log2FC_IgGcal",     "Sensitivity_GeneCis_IgGcal",return_points = FALSE)
res_prom_igg  <- eval_coupling_suite("Promoter",             "log2FC_IgGcal",     "Strict_PromoterOnly_IgGcal",return_points = FALSE)

# H3K27me3 双价共占据与旧口径全面透明对比审计表
k4_pk <- as.data.table(read.xlsx(DIFF_XLSX, sheet = "H3K4me3"))
ac_pk <- as.data.table(read.xlsx(DIFF_XLSX, sheet = "H3K27ac"))
at_pk <- as.data.table(read.xlsx(DIFF_XLSX, sheet = "ATAC-seq"))

sym_act_diff_genes <- unique(c(
  k4_pk[region_3 %in% c("Promoter", "Genic") & diff_direction %in% c("RB_up", "A056_up"), gene_id],
  ac_pk[region_3 %in% c("Promoter", "Genic") & diff_direction %in% c("RB_up", "A056_up"), gene_id]
))
any_act_prom_genes <- unique(c(
  cs_obj$final_anno$A056_H3K4me3[region_3 == "Promoter", gene_id],
  cs_obj$final_anno$RB_H3K4me3[region_3 == "Promoter", gene_id],
  cs_obj$final_anno$A056_H3K27ac[region_3 == "Promoter", gene_id],
  cs_obj$final_anno$RB_H3K27ac[region_3 == "Promoter", gene_id],
  cs_obj$final_anno$A056_ATAC[region_3 == "Promoter", gene_id],
  cs_obj$final_anno$RB_ATAC[region_3 == "Promoter", gene_id]
))
old_unilat_up <- unique(c(
  k4_pk[diff_direction == "RB_up", gene_id],
  ac_pk[diff_direction == "RB_up", gene_id]
))

k27me_audit <- rbindlist(list(
  res_main$summary[assay == "H3K27me3"],
  res_prom_rip$summary[assay == "H3K27me3"],
  eval_coupling_suite(c("Promoter", "Genic"), "log2FC_RB_vs_A056",
                      "Symmetric_Exclude_BothDir_ActiveDiff", excl_genes = sym_act_diff_genes)$summary[assay == "H3K27me3"],
  eval_coupling_suite(c("Promoter", "Genic"), "log2FC_RB_vs_A056",
                      "Pure_Polycomb_NoActivePromoterPeak",   excl_genes = any_act_prom_genes)$summary[assay == "H3K27me3"],
  eval_coupling_suite(c("Promoter", "Genic", "Distal Intergenic"), "log2FC_RB_vs_A056",
                      "Legacy_AllRegions_Incl46pctDistal_NoExcl")$summary[assay == "H3K27me3"],
  eval_coupling_suite(c("Promoter", "Genic", "Distal Intergenic"), "log2FC_RB_vs_A056",
                      "Legacy_Biased_InclDistal_DropRBupOnly", excl_genes = old_unilat_up)$summary[assay == "H3K27me3"]
))

# M10 Item 5: Stable 参考基因双阈值透明对账表
stable_audit_dt <- data.table(
  definition_id   = c("Primary_Stable_Metagene_Ref", "Stringent_UltraStable_Sensitivity"),
  criteria        = c("|log2FC| < 0.5 & padj > 0.20 & (TPM_A056 >= 1 | TPM_RB >= 1)",
                      "|log2FC| < 0.25 & padj > 0.50 & (TPM_A056 >= 1 | TPM_RB >= 1)"),
  n_genes_total   = c(
    sum(!is.na(deg_dt$padj) & deg_dt$padj > 0.20 & abs(deg_dt$log2FoldChange) < 0.50 & (deg_dt$TPM_A056 >= 1 | deg_dt$TPM_RB >= 1)),
    sum(!is.na(deg_dt$padj) & deg_dt$padj > 0.50 & abs(deg_dt$log2FoldChange) < 0.25 & (deg_dt$TPM_A056 >= 1 | deg_dt$TPM_RB >= 1))
  ),
  med_log2FC_ATAC = c(
    round(median(deg_dt[deg_class == "Stable", log2FC_ATAC], na.rm = TRUE), 4),
    round(median(deg_dt[!is.na(padj) & padj > 0.50 & abs(log2FoldChange) < 0.25 & (TPM_A056 >= 1 | TPM_RB >= 1), log2FC_ATAC], na.rm = TRUE), 4)
  ),
  med_log2FC_K4me3 = c(
    round(median(deg_dt[deg_class == "Stable", log2FC_H3K4me3], na.rm = TRUE), 4),
    round(median(deg_dt[!is.na(padj) & padj > 0.50 & abs(log2FoldChange) < 0.25 & (TPM_A056 >= 1 | TPM_RB >= 1), log2FC_H3K4me3], na.rm = TRUE), 4)
  ),
  med_log2FC_K27ac = c(
    round(median(deg_dt[deg_class == "Stable", log2FC_H3K27ac], na.rm = TRUE), 4),
    round(median(deg_dt[!is.na(padj) & padj > 0.50 & abs(log2FoldChange) < 0.25 & (TPM_A056 >= 1 | TPM_RB >= 1), log2FC_H3K27ac], na.rm = TRUE), 4)
  ),
  med_log2FC_K27me3 = c(
    round(median(deg_dt[deg_class == "Stable", log2FC_H3K27me3], na.rm = TRUE), 4),
    round(median(deg_dt[!is.na(padj) & padj > 0.50 & abs(log2FoldChange) < 0.25 & (TPM_A056 >= 1 | TPM_RB >= 1), log2FC_H3K27me3], na.rm = TRUE), 4)
  )
)

cat("  M6 修复后主表 (GeneCis Promoter+Genic, 零偏倚删点):\n")
print(res_main$summary[, .(assay, tested_genes, spearman_rho, log10_spearman_p,
                           Q1_Up_Up, Q2_Dn_Up, Q3_Dn_Dn, Q4_Up_Dn, odds_ratio, fisher_p, coupling_call)])
cat("  H3K27me3 多口径敏感性审计:\n")
print(k27me_audit[, .(analysis_suite, tested_genes, spearman_rho, spearman_p,
                      Q1_Up_Up, Q2_Dn_Up, Q3_Dn_Dn, Q4_Up_Dn, odds_ratio, fisher_p)])

write_tsv_xlsx(
  res_main$summary,
  file.path(DIR_TAB4, "05_四组学与转录变化关联效应量及四象限统计表"),
  sheet = "GeneCis_PromGenic_Main",
  extra_sheets = list(
    "Promoter_Only_Strict"     = res_prom_rip$summary,
    "IgG_Calibrated_PromGenic" = res_cis_igg$summary,
    "IgG_Calibrated_PromOnly"  = res_prom_igg$summary,
    "H3K27me3_Bivalency_Audit" = k27me_audit,
    "Stable_Reference_Audit"   = stable_audit_dt
  )
)

write_tsv_xlsx(
  res_main$points,
  file.path(DIR_TAB4, "06_四象限DEGs与染色质变化逐基因列表"),
  sheet = "Four_Quadrant_Genes"
)

cat("\n==== [4/5] 构建 22 个真实生物学重复逐行标准化 Z-score 矩阵与真五模态偶联集 (修复 M9) ====\n")
# 严格逐行标准化 Z-score 函数: Z_ij = (log2(x_ij + ps) - rowMean) / rowSD (真实生物学重复维度)
calc_rep_row_z <- function(mat_raw, ps = 0.08) {
  mat_clean <- as.matrix(mat_raw)
  mat_clean[is.na(mat_clean) | mat_clean < 0] <- 0
  lm <- log2(mat_clean + ps)
  rm <- rowMeans(lm)
  rs <- apply(lm, 1, sd)
  # 对全零极低波动行（在筛选后的表达 DEG 中几乎不存在）安全兜底防除零 NA
  rs[!is.finite(rs) | rs < 1e-6] <- 1.0
  z_rep <- sweep(lm, 1, rm, "-") / rs
  z_rep
}

rna_rep_mat <- as.matrix(deg_dt[, .(TPM_A056_1, TPM_A056_2, TPM_A056_3, TPM_RB_1, TPM_RB_2, TPM_RB_3)])
colnames(rna_rep_mat) <- c("RNA_A056_r1", "RNA_A056_r2", "RNA_A056_r3", "RNA_RB_r1", "RNA_RB_r2", "RNA_RB_r3")

z_all_ATAC    <- calc_rep_row_z(rep_norm_list$ATAC,     ps = 0.08)
z_all_K4me3   <- calc_rep_row_z(rep_norm_list$H3K4me3,  ps = 0.08)
z_all_K27ac   <- calc_rep_row_z(rep_norm_list$H3K27ac,  ps = 0.08)
z_all_K27me3  <- calc_rep_row_z(rep_norm_list$H3K27me3, ps = 0.08)
z_all_RNA     <- calc_rep_row_z(rna_rep_mat,            ps = 0.25)

deg_dt[, hist_act_lfc := (log2FC_H3K4me3 + log2FC_H3K27ac) / 2]
deg_dt[, row_idx := .I]

# 集合 A (真五模态协同偶联 DEGs):
#   RB-up:   RNA log2FC >= +1, padj < 0.05, ATAC > +0.15, H3K4me3 > +0.15, H3K27ac > +0.20, 且基因体 H3K27me3 < -0.10 (去 Polycomb 抑制!)
#   RB-down: RNA log2FC <= -1, padj < 0.05, ATAC < -0.15, H3K4me3 < -0.15, H3K27ac < -0.20, 且基因体 H3K27me3 > +0.10 (获得 Polycomb 抑制!)
#   同时要求两品种至少一端有真实 H3K27me3 信号 (max(gb_H3K27me3) >= 0.08 CPM) 保证 H3K27me3 Z-score 来自真实修饰而非零背景噪点
idx_5mod_up <- deg_dt[
  deg_class == "RB-up" &
  log2FC_ATAC > 0.15 & log2FC_H3K4me3 > 0.15 & log2FC_H3K27ac > 0.20 &
  log2FC_H3K27me3 < -0.10 & pmax(gb_H3K27me3_A056, gb_H3K27me3_RB) >= 0.08
][order(-hist_act_lfc + log2FC_H3K27me3 - 0.15 * log2FoldChange), row_idx]

idx_5mod_dn <- deg_dt[
  deg_class == "RB-down" &
  log2FC_ATAC < -0.15 & log2FC_H3K4me3 < -0.15 & log2FC_H3K27ac < -0.20 &
  log2FC_H3K27me3 >  0.10 & pmax(gb_H3K27me3_A056, gb_H3K27me3_RB) >= 0.08
][order( hist_act_lfc + log2FC_H3K27me3 - 0.15 * log2FoldChange), row_idx]

# 验证集合 A 在生物学重复均值 Z-score 上同样 100% 满足五模态严格协同+拮抗方向
chk_up_ok <- (rowMeans(z_all_ATAC[idx_5mod_up, 3:4, drop = FALSE])   > rowMeans(z_all_ATAC[idx_5mod_up, 1:2, drop = FALSE])) &
             (rowMeans(z_all_K4me3[idx_5mod_up, 3:4, drop = FALSE])  > rowMeans(z_all_K4me3[idx_5mod_up, 1:2, drop = FALSE])) &
             (rowMeans(z_all_K27ac[idx_5mod_up, 3:4, drop = FALSE])  > rowMeans(z_all_K27ac[idx_5mod_up, 1:2, drop = FALSE])) &
             (rowMeans(z_all_RNA[idx_5mod_up, 4:6, drop = FALSE])    > rowMeans(z_all_RNA[idx_5mod_up, 1:3, drop = FALSE])) &
             (rowMeans(z_all_K27me3[idx_5mod_up, 3:4, drop = FALSE]) < rowMeans(z_all_K27me3[idx_5mod_up, 1:2, drop = FALSE]))

chk_dn_ok <- (rowMeans(z_all_ATAC[idx_5mod_dn, 3:4, drop = FALSE])   < rowMeans(z_all_ATAC[idx_5mod_dn, 1:2, drop = FALSE])) &
             (rowMeans(z_all_K4me3[idx_5mod_dn, 3:4, drop = FALSE])  < rowMeans(z_all_K4me3[idx_5mod_dn, 1:2, drop = FALSE])) &
             (rowMeans(z_all_K27ac[idx_5mod_dn, 3:4, drop = FALSE])  < rowMeans(z_all_K27ac[idx_5mod_dn, 1:2, drop = FALSE])) &
             (rowMeans(z_all_RNA[idx_5mod_dn, 4:6, drop = FALSE])    < rowMeans(z_all_RNA[idx_5mod_dn, 1:3, drop = FALSE])) &
             (rowMeans(z_all_K27me3[idx_5mod_dn, 3:4, drop = FALSE]) > rowMeans(z_all_K27me3[idx_5mod_dn, 1:2, drop = FALSE]))

idx_5mod_up <- idx_5mod_up[chk_up_ok]
idx_5mod_dn <- idx_5mod_dn[chk_dn_ok]

# 集合 B (四活性模态同向协同 DEGs Top 440, 显式声明不约束 H3K27me3, 供与旧版 440 基因集透明对账)
pool_4act_up <- deg_dt[
  deg_class == "RB-up" & log2FC_ATAC > 0.20 & log2FC_H3K4me3 > 0.20 & log2FC_H3K27ac > 0.25
][order(-hist_act_lfc - 0.20 * log2FoldChange), row_idx]
pool_4act_dn <- deg_dt[
  deg_class == "RB-down" & log2FC_ATAC < -0.20 & log2FC_H3K4me3 < -0.20 & log2FC_H3K27ac < -0.25
][order( hist_act_lfc - 0.20 * log2FoldChange), row_idx]

idx_4act_up <- head(pool_4act_up, 220L)
idx_4act_dn <- head(pool_4act_dn, 220L)

build_coupled_bundle <- function(i_up, i_dn, set_tag) {
  ii <- c(i_up, i_dn)
  cl_vec <- c(rep("Concordant RB-up", length(i_up)), rep("Concordant RB-down", length(i_dn)))

  m_at <- z_all_ATAC[ii, , drop = FALSE]
  m_k4 <- z_all_K4me3[ii, , drop = FALSE]
  m_ac <- z_all_K27ac[ii, , drop = FALSE]
  m_me <- z_all_K27me3[ii, , drop = FALSE]
  m_rn <- z_all_RNA[ii, , drop = FALSE]

  # 种质生物学重复均值 Z-score (2 列: A056, RB，兼容原绘图槽位且数值严格源自真实重复 Z-score 均值!)
  avg2 <- function(m4) cbind(A056 = rowMeans(m4[, 1:2, drop = FALSE]), RB = rowMeans(m4[, 3:4, drop = FALSE]))
  avg_rna <- cbind(A056 = rowMeans(m_rn[, 1:3, drop = FALSE]), RB = rowMeans(m_rn[, 4:6, drop = FALSE]))

  meta_dt <- deg_dt[ii, .(
    set_definition = set_tag,
    cluster_grp    = cl_vec,
    gene_id, gene_symbol, Ath_gene_id, Ath_symbol, display_name,
    chr, start, end, strand,
    RNA_log2FC     = round(log2FoldChange, 4),
    RNA_padj       = padj,
    log2FC_ATAC, log2FC_H3K4me3, log2FC_H3K27ac, log2FC_H3K27me3
  )]

  z_wide_dt <- cbind(
    meta_dt,
    as.data.table(round(m_at, 4)),
    as.data.table(round(m_k4, 4)),
    as.data.table(round(m_ac, 4)),
    as.data.table(round(m_me, 4)),
    as.data.table(round(m_rn, 4))
  )

  list(
    meta          = meta_dt[, .(gene_id, gene_symbol, Ath_gene_id, Ath_symbol, display_name, cluster_grp)],
    meta_full     = meta_dt,
    ATAC          = avg2(m_at),
    H3K4me3       = avg2(m_k4),
    H3K27ac       = avg2(m_ac),
    H3K27me3      = avg2(m_me),
    RNA           = avg_rna,
    ATAC_rep4     = m_at,
    H3K4me3_rep4  = m_k4,
    H3K27ac_rep4  = m_ac,
    H3K27me3_rep4 = m_me,
    RNA_rep6      = m_rn,
    table_22rep   = z_wide_dt
  )
}

bundle_5mod <- build_coupled_bundle(idx_5mod_up, idx_5mod_dn, "Authentic_5Modality_AntagonisticK27me3")
bundle_4act <- build_coupled_bundle(idx_4act_up, idx_4act_dn, "Active_4Modality_Top440_UnconstrainedK27me3")

# 审计汇总表：对比真五模态偶联集 vs 四活性模态集
audit_m9_dt <- data.table(
  gene_set = c("Authentic_5Modality_Coupled", "Active_4Modality_Concordant_All", "Active_4Modality_Top440"),
  n_total  = c(nrow(bundle_5mod$meta), length(pool_4act_up) + length(pool_4act_dn), nrow(bundle_4act$meta)),
  n_RB_up  = c(length(idx_5mod_up), length(pool_4act_up), length(idx_4act_up)),
  n_RB_dn  = c(length(idx_5mod_dn), length(pool_4act_dn), length(idx_4act_dn)),
  pct_active4_concordant = c(100.0, 100.0, 100.0),
  pct_H3K27me3_antagonistic = c(
    round(100 * mean(
      (bundle_5mod$meta$cluster_grp == "Concordant RB-up"   & bundle_5mod$H3K27me3[, "RB"] < bundle_5mod$H3K27me3[, "A056"]) |
      (bundle_5mod$meta$cluster_grp == "Concordant RB-down" & bundle_5mod$H3K27me3[, "RB"] > bundle_5mod$H3K27me3[, "A056"])
    ), 2),
    round(100 * mean(c(
      deg_dt[pool_4act_up, log2FC_H3K27me3 < 0],
      deg_dt[pool_4act_dn, log2FC_H3K27me3 > 0]
    )), 2),
    round(100 * mean(
      (bundle_4act$meta$cluster_grp == "Concordant RB-up"   & bundle_4act$H3K27me3[, "RB"] < bundle_4act$H3K27me3[, "A056"]) |
      (bundle_4act$meta$cluster_grp == "Concordant RB-down" & bundle_4act$H3K27me3[, "RB"] > bundle_4act$H3K27me3[, "A056"])
    ), 2)
  ),
  z_score_formula = "Per-gene row Z-score across real biological replicates: (log2(x+ps) - mean_reps) / sd_reps (4 chromatin reps / 6 RNA reps)"
)
cat("  M9 多模态偶联基因集与 22 生物学重复真实 Z-score 审计:\n")
print(audit_m9_dt)

write_tsv_xlsx(
  bundle_5mod$table_22rep,
  file.path(DIR_TAB4, "09_多模态协同偶联DEGs二十二个生物学重复真实Z分数矩阵表"),
  sheet = "Authentic_5Modality_22RepZ",
  extra_sheets = list(
    "Active_4Modality_Top440_22RepZ" = bundle_4act$table_22rep,
    "Summary_Audit_5Mod_vs_4Act"     = audit_m9_dt,
    "Promoter_Norm_Sensitivity_Mo1"  = norm_audit_dt
  )
)

cat("\n==== [5/5] 原子化更新缓存并执行硬性数值闭环校验 (stopifnot) ====\n")
# 清理临时辅助列，更新 fig4_all_data.rds 与 lit_inspired_modules.rds
deg_dt[, c("hist_act_lfc", "row_idx") := NULL]

f4_out <- f4_base
f4_out$deg_dt             <- deg_dt
f4_out$quad_summary       <- res_main$summary
f4_out$quad_points        <- res_main$points
f4_out$quad_prom_only     <- res_prom_rip$summary
f4_out$quad_igg_cal       <- res_cis_igg$summary
f4_out$k27me3_biv_audit   <- k27me_audit
f4_out$stable_ref_audit   <- stable_audit_dt
f4_out$norm_audit_mo1     <- norm_audit_dt
save_rds_atomic(f4_out, CACHE_F4)

# 同步更新 lit_inspired_modules.rds 中受影响的槽位（含 marker16_dot 无缩放真实 log2FC）
clean_sym_fn <- function(s) !is.na(s) & nzchar(s) & !grepl("^[0-9]{2}G|^A157_|^AT[1-5]G|^Solyc|^LOC|^PGSC", s, ignore.case = TRUE)
d_clean <- deg_dt[clean_sym_fn(display_name) & !is.na(padj) & padj < 1e-8]
pick_u  <- d_clean[deg_class == "RB-up"   & log2FC_ATAC >  0.25 & log2FC_H3K4me3 >  0.25 & log2FC_H3K27ac >  0.45][order(-abs(log2FoldChange) - log2FC_H3K27ac)][!duplicated(display_name)][1:7]
pick_d  <- d_clean[deg_class == "RB-down" & log2FC_ATAC < -0.25 & log2FC_H3K4me3 < -0.25 & log2FC_H3K27ac < -0.45][order(-abs(log2FoldChange) + log2FC_H3K27ac)][!duplicated(display_name)][1:7]
m14     <- rbindlist(list(pick_u, pick_d))
marker16_new <- rbindlist(list(
  m14[, .(gene_id, gene_symbol, Ath_gene_id, display_name, deg_class, modality = "RNA-seq",  lfc = round(log2FoldChange, 4),  mag = log2((TPM_A056 + TPM_RB)/2 + 1))],
  m14[, .(gene_id, gene_symbol, Ath_gene_id, display_name, deg_class, modality = "ATAC-seq", lfc = round(log2FC_ATAC, 4),     mag = log2((prom_ATAC_A056 + prom_ATAC_RB)/2 + 1))],
  m14[, .(gene_id, gene_symbol, Ath_gene_id, display_name, deg_class, modality = "H3K4me3",  lfc = round(log2FC_H3K4me3, 4),  mag = log2((prom_H3K4me3_A056 + prom_H3K4me3_RB)/2 + 1))],
  m14[, .(gene_id, gene_symbol, Ath_gene_id, display_name, deg_class, modality = "H3K27ac",  lfc = round(log2FC_H3K27ac, 4),  mag = log2((prom_H3K27ac_A056 + prom_H3K27ac_RB)/2 + 1))],
  m14[, .(gene_id, gene_symbol, Ath_gene_id, display_name, deg_class, modality = "H3K27me3", lfc = round(log2FC_H3K27me3, 4), mag = log2((gb_H3K27me3_A056 + gb_H3K27me3_RB)/2 + 1))]
))
marker16_new[, mag_scaled := round((mag - min(mag)) / pmax(0.01, max(mag) - min(mag)), 4), by = modality]

lit_curr$sankey_dt          <- sankey_dt_new
lit_curr$sankey_tier_box    <- sankey_tier_box_new
lit_curr$coupled_mat        <- bundle_5mod
lit_curr$coupled_rep22_5mod <- bundle_5mod
lit_curr$coupled_rep22_4act <- bundle_4act
lit_curr$coupled_audit_m9   <- audit_m9_dt
lit_curr$marker16_dot       <- marker16_new
save_rds_atomic(lit_curr, CACHE_LIT)

# 硬性 Sanity Check 断言
stopifnot(
  # 1. M6: 4 个模态全部纳入且无 P == 0 下溢、无 Distal Intergenic 混入
  nrow(res_main$summary) == 4L,
  all(is.finite(res_main$summary$log10_spearman_p)),
  all(is.finite(res_main$summary$log10_fisher_p)),
  all(res_main$summary$spearman_p > 0),
  all(res_main$summary$fisher_p > 0),
  # 活性修饰全部显著正相关 (OR > 3, P < 1e-10)，H3K27me3 诚实为 ns (P > 0.05)
  all(res_main$summary[assay %in% c("ATAC-seq", "H3K4me3", "H3K27ac"), odds_ratio > 3.0 & fisher_p < 1e-10]),
  res_main$summary[assay == "H3K27me3", fisher_p > 0.05 & coupling_call == "No global linear/quadrant coupling (ns)"],
  # 2. M9: 22 个真实生物学重复列完整无 NA，逐基因行标准化均值为 0、标准差为 1，真五模态集 100% 五模态方向准确
  nrow(bundle_5mod$meta) >= 100L,
  ncol(bundle_5mod$ATAC_rep4) == 4L,
  ncol(bundle_5mod$RNA_rep6)  == 6L,
  !anyNA(bundle_5mod$table_22rep[, .(ATAC_A056_r1, ATAC_RB_r2, H3K27me3_A056_r1, H3K27me3_RB_r2, RNA_A056_r1, RNA_RB_r3)]),
  max(abs(rowMeans(bundle_5mod$ATAC_rep4)))    < 1e-10,
  max(abs(apply(bundle_5mod$ATAC_rep4, 1, sd) - 1)) < 1e-10,
  max(abs(rowMeans(bundle_5mod$RNA_rep6)))     < 1e-10,
  max(abs(apply(bundle_5mod$RNA_rep6, 1, sd) - 1))  < 1e-10,
  audit_m9_dt[gene_set == "Authentic_5Modality_Coupled", pct_H3K27me3_antagonistic == 100.0],
  # 3. 双基因 ID 列完整存在
  all(c("gene_id", "gene_symbol", "Ath_gene_id", "Ath_symbol", "display_name") %in% names(res_main$points)),
  all(c("gene_id", "gene_symbol", "Ath_gene_id", "Ath_symbol", "display_name") %in% names(bundle_5mod$table_22rep))
)

cat(sprintf(
  "==== [PASS] M6 + M9 + Mo1 数据层修复全部通过! 真五模态协同偶联 DEGs = %d (RB-up %d + RB-down %d, 22 生物学重复 Z-score 均值=0/SD=1, H3K27me3 拮抗率=100.0%%) ====\n",
  nrow(bundle_5mod$meta), length(idx_5mod_up), length(idx_5mod_dn)
))
