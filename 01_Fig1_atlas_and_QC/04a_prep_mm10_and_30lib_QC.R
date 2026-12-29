#!/usr/bin/env Rscript
# ==============================================================================
# 04a_prep_mm10_and_30lib_QC.R — 放宽错配比对正交验证与 30 文库（28 靶向 + 2 配对 IgG）质控溯源准备
# 正交基准模块 M4 + M7 本地正交验证与 30 文库（28 靶向 + 2 IgG）完整溯源对账脚本：
#   1. [M4 本地双正交核验]:
#      - 提取 Fig. 4 中 RB-down 富集的核心免疫/NLR 通路基因 (GO:0043531 ADP binding & GO:0006952 defense response)；
#      - 正交证据 A (外显子组 DNA 可比对性直接测量): 利用两品种全基因组兔源 IgG 对照轨道 (NC_A056-nc.cpm.bw vs
#        NC_RB-nc.cpm.bw, BWA-MEM 比对) 直接定量每个基因外显子合并区间的 RB/A056 DNA 背景比值，检验 RB-down NLR 基因
#        是否主要源于静态 A6-26 参考基因组外显子序列丢失，还是在可比对基因座上发生真实下调；
#      - 正交证据 B (独立表观组学 BWA-MEM + IgG 校准顺式协同检验): 检验在无外显子 DNA 丢失 (Exon IgG log2(RB/A056) >= -0.30)
#        的 RB-down NLR/防御基因上，其启动子 ATAC / H3K4me3 / H3K27ac (含 IgG 校准后) 是否同步显著关闭、基因体 H3K27me3 是否升高；
#      - 同步对比本地打包的 ref_wmd_counts (6 个独立计数文件) 与当前 --outFilterMismatchNmax 2 计数矩阵的一致性，
#        量化哪些高多态性位点最需要服务器 STAR --outFilterMismatchNmax 10 敏感性复核。
#   2. [M7 本地 30 文库完整对账表]:
#      - 整合 28 个靶向文库 (CUT&Tag 12 + ATAC 4 + Hi-C 6 + RNA 6) 全部底层 QC (含 Hi-C stats_per_rep 原始 pairstat/mergestat)
#        与 2 个配对 IgG 阴性对照 (NC_A056-nc, NC_RB-nc) 本地 bigWig 覆盖度/背景相关性指标，生成 30 文库总清单，
#        明确标注需服务器脚本 35_server_M7 回填的 IgG BAM 原始读段数与 30 库 SNP 基因型指纹列。
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(rtracklayer)
  library(DESeq2)
  library(openxlsx)
})

DATA_ROOT   <- POTATO_DATA
SHARED_ANNO <- POTATO_ANNO
RES_ROOT    <- POTATO_RES

TXDB_PATH   <- file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/TxDb_A6-26.sqlite")
DIR_TAB1    <- file.path(RES_ROOT, "01_Fig1_多组学图谱与质控/数据")
DIR_TAB3    <- file.path(RES_ROOT, "03_Fig3_三维基因组与边界/数据")
CACHE_F4    <- file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合/缓存/fig4_all_data.rds")
DIR_TAB4    <- file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合/数据")

write_tsv_xlsx <- function(dt, prefix_path, sheet = "Main", extra_sheets = NULL) {
  dir.create(dirname(prefix_path), recursive = TRUE, showWarnings = FALSE)
  clean_fn <- function(x) {
    d <- copy(as.data.table(x))
    for (col in names(d)) {
      if (is.character(d[[col]])) set(d, j = col, value = gsub("[\r\n\t]+", " ", d[[col]], perl = TRUE))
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
  file.copy(tmp_tsv,  paste0(prefix_path, ".tsv"),  overwrite = TRUE)
  file.copy(tmp_xlsx, paste0(prefix_path, ".xlsx"), overwrite = TRUE)
  unlink(c(tmp_tsv, tmp_xlsx))
}

cat("==== [1/3] M4 本地正交检验: 外显子 DNA IgG 可比对性 + 启动子 BWA-MEM 四组学顺式协同验证 ====\n")
txdb   <- loadDb(TXDB_PATH)
f4_obj <- readRDS(CACHE_F4)
deg_dt <- copy(as.data.table(f4_obj$deg_dt))

# 1.1 提取全部基因合并外显子区间并定量 NC_A056-nc vs NC_RB-nc 外显子组 DNA 可比对性
ex_by_g <- reduce(exonsBy(txdb, by = "gene"))
ex_unl  <- unlist(ex_by_g)
ex_gids <- names(ex_unl)
names(ex_unl) <- NULL

r_igg_A <- import.bw(file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_A056-nc.cpm.bw"), as = "RleList")
r_igg_B <- import.bw(file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_RB-nc.cpm.bw"),   as = "RleList")

ex_unl_sub <- ex_unl[as.character(seqnames(ex_unl)) %in% names(r_igg_A)]
ex_gids_sub <- ex_gids[as.character(seqnames(ex_unl)) %in% names(r_igg_A)]
seqlevels(ex_unl_sub) <- names(r_igg_A)

va_ex <- as.numeric(binnedAverage(ex_unl_sub, r_igg_A, "v")$v)
vb_ex <- as.numeric(binnedAverage(ex_unl_sub, r_igg_B, "v")$v)
w_ex  <- as.numeric(width(ex_unl_sub))

ex_igg_dt <- data.table(gene_id = ex_gids_sub, w = w_ex, va = va_ex, vb = vb_ex)[, .(
  exonic_bp        = sum(w),
  exon_IgG_A056    = round(sum(va * w) / sum(w), 4),
  exon_IgG_RB      = round(sum(vb * w) / sum(w), 4)
), by = gene_id]
# 对齐常染色质全局 IgG 中位水平，计算逐基因外显子局部 DNA 可比对性偏移 log2(RB_IgG / A056_IgG)
med_ex_ratio <- ex_igg_dt[exon_IgG_A056 > 0.05 & exon_IgG_RB > 0.05, median(exon_IgG_RB / exon_IgG_A056)]
ex_igg_dt[, exon_DNA_mappability_lfc := round(log2((exon_IgG_RB / med_ex_ratio + 0.08) / (exon_IgG_A056 + 0.08)), 4)]

deg_m4 <- merge(deg_dt[!is.na(padj)], ex_igg_dt, by = "gene_id", all.x = TRUE)

# 1.2 标记 GO:0043531 (ADP binding, 典型 NLR 抗病蛋白家族) 与 GO:0006952 (defense response)
go_raw <- fread(file.path(SHARED_ANNO, "go_long.tsv"), header = FALSE, col.names = c("id", "gene", "name"))
adp_genes <- unique(go_raw[id == "GO:0043531", gene])
def_genes <- unique(go_raw[id == "GO:0006952", gene])

deg_m4[, `:=`(
  is_ADP_binding = gene_id %in% adp_genes,
  is_Defense_GO  = gene_id %in% def_genes,
  is_NLR_or_Def  = gene_id %in% union(adp_genes, def_genes)
)]

# 1.3 统计 RB-down NLR/防御基因 vs 其他 RB-down 基因 vs Stable 基因的外显子 DNA 可比对性与启动子染色质协同关闭情况
summarize_m4_group <- function(d_sub, grp_lbl) {
  data.table(
    gene_stratum               = grp_lbl,
    n_genes                    = nrow(d_sub),
    median_RNA_log2FC          = round(median(d_sub$log2FoldChange, na.rm = TRUE), 3),
    median_exon_DNA_IgG_lfc    = round(median(d_sub$exon_DNA_mappability_lfc, na.rm = TRUE), 3),
    pct_intact_DNA_mappability = round(100 * mean(d_sub$exon_DNA_mappability_lfc >= -0.30, na.rm = TRUE), 2),
    pct_suspect_ref_dropout    = round(100 * mean(d_sub$exon_DNA_mappability_lfc <  -0.50, na.rm = TRUE), 2),
    median_prom_ATAC_lfc       = round(median(d_sub$log2FC_ATAC, na.rm = TRUE), 3),
    median_prom_H3K4me3_lfc    = round(median(d_sub$log2FC_H3K4me3, na.rm = TRUE), 3),
    median_prom_H3K27ac_lfc    = round(median(d_sub$log2FC_H3K27ac, na.rm = TRUE), 3),
    median_prom_H3K27ac_IgGcal = round(median(d_sub$log2FC_H3K27ac_IgGcal, na.rm = TRUE), 3),
    median_gb_H3K27me3_lfc     = round(median(d_sub$log2FC_H3K27me3, na.rm = TRUE), 3),
    pct_active_chrom_decreased = round(100 * mean(
      (d_sub$log2FC_ATAC < -0.15) | (d_sub$log2FC_H3K4me3 < -0.15) | (d_sub$log2FC_H3K27ac < -0.15), na.rm = TRUE
    ), 2)
  )
}

m4_orth_summary <- rbindlist(list(
  summarize_m4_group(deg_m4[deg_class == "RB-down" & is_ADP_binding], "RB-down: ADP binding / NLR (All)"),
  summarize_m4_group(deg_m4[deg_class == "RB-down" & is_ADP_binding & exon_DNA_mappability_lfc >= -0.30],
                     "RB-down: ADP binding / NLR (Intact RB Exon DNA Mappability >= -0.30)"),
  summarize_m4_group(deg_m4[deg_class == "RB-down" & is_Defense_GO],  "RB-down: Defense response GO:0006952 (All)"),
  summarize_m4_group(deg_m4[deg_class == "RB-down" & is_Defense_GO  & exon_DNA_mappability_lfc >= -0.30],
                     "RB-down: Defense response (Intact RB Exon DNA Mappability >= -0.30)"),
  summarize_m4_group(deg_m4[deg_class == "RB-down" & !is_NLR_or_Def], "RB-down: Non-NLR/Non-Defense DEGs"),
  summarize_m4_group(deg_m4[deg_class == "Stable"],                   "Stable expressed reference genes (n=6,829)"),
  summarize_m4_group(deg_m4[deg_class == "RB-up"],                    "RB-up DEGs (All)")
))

# 检验在“外显子 DNA 可比对性完好 (exon_DNA_mappability_lfc >= -0.30)”的子集内，ADP binding / defense response 是否依然极显著富集 RB-down!
intact_univ <- deg_m4[exon_DNA_mappability_lfc >= -0.30]
ora_intact_fn <- function(term_id, term_nm, g_set) {
  N_bg <- nrow(intact_univ)
  dn_v <- intact_univ[deg_class == "RB-down", gene_id]
  n_dn <- length(dn_v)
  M_bg <- sum(intact_univ$gene_id %in% g_set)
  k_ov <- sum(dn_v %in% g_set)
  ft   <- fisher.test(matrix(c(k_ov, n_dn - k_ov, M_bg - k_ov, N_bg - n_dn - M_bg + k_ov), nrow = 2))
  # 同时检验该完好子集启动子 H3K27ac / H3K4me3 相对 Stable 基因的 Wilcoxon P 值
  sub_c <- intact_univ[deg_class == "RB-down" & gene_id %in% g_set]
  ref_c <- intact_univ[deg_class == "Stable"]
  p_k27ac <- wilcox.test(sub_c$log2FC_H3K27ac_IgGcal, ref_c$log2FC_H3K27ac_IgGcal)$p.value
  p_k4me3 <- wilcox.test(sub_c$log2FC_H3K4me3_IgGcal, ref_c$log2FC_H3K4me3_IgGcal)$p.value
  data.table(
    term_id = term_id, term_name = term_nm,
    universe_filter = "Intact_Exon_DNA_Mappability (log2_RB_vs_A056_IgG >= -0.30)",
    N_universe = N_bg, n_RB_down = n_dn, M_term_in_univ = M_bg, k_RB_down_in_term = k_ov,
    fold_enrichment = round((k_ov / n_dn) / (M_bg / N_bg), 3),
    odds_ratio      = round(as.numeric(ft$estimate), 3),
    fisher_P        = ft$p.value,
    wilcox_P_prom_K27ac_IgGcal_vs_Stable = p_k27ac,
    wilcox_P_prom_K4me3_IgGcal_vs_Stable = p_k4me3
  )
}
m4_intact_ora <- rbindlist(list(
  ora_intact_fn("GO:0043531", "ADP binding (NLR core)", adp_genes),
  ora_intact_fn("GO:0006952", "defense response",       def_genes)
))

cat("  M4 正交核验汇总 (外显子 DNA 可比对性与启动子染色质协同关闭):\n")
print(m4_orth_summary)
cat("  剔除疑似参考基因组外显子缺失基因后 (Exon IgG LFC >= -0.30) 的 RB-down 富集与染色质正交 P 值:\n")
print(m4_intact_ora)

# 1.4 对比本地 ref_wmd_counts (独立管线) 与当前 STAR --outFilterMismatchNmax 2 DESeq2 log2FC 一致性
wmd_files <- c("A056-0drep_1.count","A056-0drep_2.count","A056-0drep_3.count",
               "Rb-0drep_1.count","Rb-0drep_2.count","Rb-0drep_3.count")
wmd_list <- lapply(wmd_files, function(f) {
  fread(file.path(DATA_ROOT, "04_RNA_0d/ref_wmd_counts", f), header = FALSE,
        col.names = c("gene_id", sub("[.]count$", "", f)))
})
wmd_dt <- Reduce(function(a, b) merge(a, b, by = "gene_id", all = TRUE), wmd_list)
wmd_dt <- wmd_dt[!grepl("^__", gene_id)]
wmd_m  <- as.matrix(wmd_dt[, -1, with = FALSE]); rownames(wmd_m) <- wmd_dt$gene_id
keep_w <- rowSums(wmd_m >= 20) >= 3
cd_w   <- data.frame(geno = factor(c(rep("A056", 3), rep("RB", 3)), levels = c("A056", "RB")), row.names = colnames(wmd_m))
dds_w  <- DESeq(DESeqDataSetFromMatrix(wmd_m[keep_w, ], cd_w, ~ geno), quiet = TRUE)
res_w  <- as.data.table(as.data.frame(results(dds_w, contrast = c("geno", "RB", "A056"))), keep.rownames = "gene_id")

cmp_wmd <- merge(
  deg_m4[, .(gene_id, gene_symbol, Ath_gene_id, display_name, lfc_STAR_mm2 = log2FoldChange, padj_STAR_mm2 = padj,
             deg_class, is_ADP_binding, is_Defense_GO, exon_DNA_mappability_lfc, log2FC_H3K4me3_IgGcal, log2FC_H3K27ac_IgGcal)],
  res_w[, .(gene_id, lfc_ref_wmd = round(log2FoldChange, 4), padj_ref_wmd = padj)],
  by = "gene_id"
)
cat(sprintf("  本地 STAR_mm2 vs ref_wmd_counts 独立管线全基因组 log2FC Pearson r = %.5f (n = %d 基因)\n",
            cor(cmp_wmd$lfc_STAR_mm2, cmp_wmd$lfc_ref_wmd, use = "complete.obs"), nrow(cmp_wmd)))

# 汇总 6 个 RNA 文库 STAR Log.final.out 精确失配与未比对分解表
star_audit_rows <- lapply(c("A056-0d-1","A056-0d-2","A056-0d-3","RB-0d-1","RB-0d-2","RB-0d-3"), function(s) {
  lines <- readLines(file.path(DATA_ROOT, "04_RNA_0d/star_logs", paste0(s, ".Log.final.out")))
  extr <- function(pat) {
    hit <- grep(pat, lines, value = TRUE)[1]
    trimws(sub(".*\\|", "", hit))
  }
  data.table(
    sample              = s,
    genotype            = ifelse(grepl("^A056", s), "A056 (2x)", "RB (4x)"),
    STAR_setting        = "--outFilterMismatchNmax 2 (current local build; server mm10 sensitivity script ready)",
    input_read_pairs    = as.integer(extr("Number of input reads")),
    avg_pair_len_bp     = as.numeric(extr("Average input read length")),
    unique_mapped_pct   = extr("Uniquely mapped reads %"),
    multi_mapped_pct    = extr("% of reads mapped to multiple loci"),
    mismatch_rate_pct   = extr("Mismatch rate per base"),
    unmapped_too_short  = extr("% of reads unmapped: too short"),
    unmapped_mismatches = extr("% of reads unmapped: too many mismatches")
  )
})
star_audit_dt <- rbindlist(star_audit_rows)
print(star_audit_dt)

write_tsv_xlsx(
  m4_orth_summary,
  file.path(DIR_TAB4, "10_M4_NLR防御基因外显子DNA可比对性与染色质正交验证表"),
  sheet = "Orthogonal_Chromatin_ExonDNA",
  extra_sheets = list(
    "ORA_Intact_DNA_Mappability" = m4_intact_ora,
    "STAR_mm2_Log_Breakdown"     = star_audit_dt,
    "NLR_Defense_Gene_Level"     = cmp_wmd[is_ADP_binding | is_Defense_GO][order(padj_STAR_mm2)]
  )
)

cat("\n==== [2/3] M7 本地 30 文库（28 靶向 + 2 配对 IgG）完整质控与溯源对账表 ====\n")
qc28 <- fread(file.path(DIR_TAB1, "01_六组学28文库测序与质控总表.tsv"))

# 计算 2 个配对 IgG 对照 bigWig 本地可核验信号统计（全基因组覆盖、200-kb 相关性、NUMT 富集度）
f2_t200 <- as.data.table(readRDS(file.path(RES_ROOT, "02_Fig2_染色质特征与协同/缓存/fig2_all_data.rds"))$tile_200k)
r_igg_200k <- cor(f2_t200$A056_IgG, f2_t200$RB_IgG, use = "complete.obs")

igg_local_qc <- data.table(
  library_id          = c("NC_A056-nc", "NC_RB-nc"),
  genotype            = c("A056", "RB"),
  assay               = c("CUT&Tag_IgG_Control", "CUT&Tag_IgG_Control"),
  replicate           = c("paired_ctrl", "paired_ctrl"),
  local_bw_file       = c("01_CUTTag_560/bw/NC_A056-nc.cpm.bw", "01_CUTTag_560/bw/NC_RB-nc.cpm.bw"),
  server_source_dir   = c("$POTATO_SERVER_DIR/CUTTag/", "$POTATO_SERVER_DIR/CUTTag/"),
  n_chromosomes_in_bw = c(length(r_igg_A), length(r_igg_B)),
  mean_200kb_CPM      = c(round(mean(f2_t200$A056_IgG), 4), round(mean(f2_t200$RB_IgG), 4)),
  median_200kb_CPM    = c(round(median(f2_t200$A056_IgG), 4), round(median(f2_t200$RB_IgG), 4)),
  pct_nonzero_200kb   = c(round(100 * mean(f2_t200$A056_IgG > 0), 2), round(100 * mean(f2_t200$RB_IgG > 0), 2)),
  cross_geno_200kb_r  = round(r_igg_200k, 4),
  raw_read_pairs      = NA_integer_,
  align_rate_pct      = NA_real_,
  dup_rate_pct        = NA_real_,
  valid_pairs         = NA_integer_,
  audit_status        = "Local CPM bigWig verified; run 35_server_M7 script to backfill raw BAM read/alignment/duplication & SNP genotype metrics"
)
cat("  本地配对 IgG 对照 bigWig 核验摘要:\n")
print(igg_local_qc[, .(library_id, genotype, mean_200kb_CPM, pct_nonzero_200kb, cross_geno_200kb_r)])

# 解析 6 个 Hi-C 文库原始 HiC-Pro pairstat / mergestat 与 100-kb 跨库相关性证据链 (M7 标签互换审计表)
mf_hic   <- fread(file.path(DATA_ROOT, "03_HiC_0d_fixed/sample_manifest_fixed.tsv"))
cor_hic6 <- fread(file.path(DIR_TAB3, "01_HiC六文库100kb重复相关性矩阵.tsv"))

hic_swap_rows <- lapply(seq_len(nrow(mf_hic)), function(i) {
  r <- mf_hic[i]
  sdir <- file.path(DATA_ROOT, "03_HiC_0d_fixed/stats_per_rep", r$server_lib_name)
  pstat_f <- list.files(sdir, pattern = "bwt2pairs[.]pairstat$", full.names = TRUE)[1]
  mstat_f <- list.files(sdir, pattern = "allValidPairs[.]mergestat$", full.names = TRUE)[1]
  ps <- fread(pstat_f, header = FALSE)
  ms <- fread(mstat_f, header = FALSE)
  get_v <- function(dt_s, key) as.numeric(dt_s[V1 == key, V2][1])
  data.table(
    curated_sample_id    = r$sample_id,
    assigned_genotype    = r$true_genotype,
    replicate            = r$replicate,
    original_server_name = r$server_lib_name,
    swap_provenance_note = r$swap_note,
    total_read_pairs     = get_v(ps, "Total_pairs_processed"),
    reported_pairs       = get_v(ps, "Reported_pairs"),
    valid_interaction_rmdup = get_v(ms, "valid_interaction_rmdup"),
    cis_interaction      = get_v(ms, "cis_interaction"),
    trans_interaction    = get_v(ms, "trans_interaction"),
    cis_pct_of_valid     = round(100 * get_v(ms, "cis_interaction") / get_v(ms, "valid_interaction_rmdup"), 2),
    snp_genotype_check   = "Pending 35_server_M7 BAM/FASTQ homozygous-vs-heterozygous SNP call verification"
  )
})
hic_swap_audit_dt <- rbindlist(hic_swap_rows)
cat("  Hi-C 6 文库原始 HiC-Pro 统计与互换溯源审计表:\n")
print(hic_swap_audit_dt[, .(curated_sample_id, assigned_genotype, original_server_name, swap_provenance_note, valid_interaction_rmdup, cis_pct_of_valid)])

write_tsv_xlsx(
  qc28,
  file.path(DIR_TAB1, "13_M7_三十文库含配对IgG与HiC互换溯源完整质控审计表"),
  sheet = "Targeted_28_Libraries_QC",
  extra_sheets = list(
    "Paired_2_IgG_Controls_Audit" = igg_local_qc,
    "HiC_Swap_Provenance_Audit"   = hic_swap_audit_dt,
    "HiC_6Lib_100kb_Correlation"  = cor_hic6
  )
)

cat("\n==== [3/3] 校验输出文件完整性 ====\n")
stopifnot(
  file.exists(file.path(DIR_TAB4, "10_M4_NLR防御基因外显子DNA可比对性与染色质正交验证表.xlsx")),
  file.exists(file.path(DIR_TAB1, "13_M7_三十文库含配对IgG与HiC互换溯源完整质控审计表.xlsx"))
)
cat("==== [PASS] M4 + M7 本地正交验证与 30 文库溯源审计表生成完毕! ====\n")
