#!/usr/bin/env Rscript
# ==============================================================================
# 01_calc_chromatin_states_and_colocalization.R — Fig. 2 与 Fig. S2 六类组合染色质状态切分、协同共定位与种质差异峰计算
# 用途:
#   1. [Fig. 2A & Fig. S2] 全基因组 12 条染色体 100 kb 滑窗基因密度与五组学信号分布矩阵
#   2. [Fig. 2B] 全基因体缩放富集曲线 (-3 kb → TSS → Scaled Gene Body [50 bins] → TES → +3 kb)
#   3. [Fig. 2C] 四类表观信号 (ATAC + H3K4me3 + H3K27ac + H3K27me3) 合并调控区间共定位 UpSet 统计
#   4. [Fig. 2D] 四组学品种间差异峰 DESeq2 (RB vs A056, padj<0.05 & |log2FC|>=1) + 差异峰中心 ±3 kb 热图与曲线矩阵
#                同时检索 Figure 第2页列出的 8 类重点候选基因上的染色质状态与差异峰
#   5. [Fig. 2E] 12分类基因组功能注释对比表 (复用统一 IgG>=2 ChIPseeker 结果)
# 输出:
#   缓存: $POTATO_RES/02_Fig2_染色质特征与协同/缓存/fig2_all_data.rds
#   表格: $POTATO_RES/02_Fig2_染色质特征与协同/数据/*.{tsv,xlsx}
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(ChIPseeker)
  library(DESeq2)
  library(rtracklayer)
  library(openxlsx)
})

options(ChIPseeker.downstreamDistance = 3000)

DATA_ROOT <- POTATO_DATA
SHARED_ANNO <- POTATO_ANNO
CS_ROOT   <- file.path(POTATO_RES, "00_ChIPseeker_注释")
OUT_ROOT  <- file.path(POTATO_RES, "02_Fig2_染色质特征与协同")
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
chrom_sizes <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                     header = FALSE, col.names = c("chr", "len"))
to_gr <- function(dt) GRanges(dt$chr, IRanges(dt$start, dt$end))

cat("==== [1/5] 加载全部 bigWig RleList 到内存以加速多任务积分 ====\n")
bw_files <- list(
  A056_RNA_1  = file.path(DATA_ROOT, "04_RNA_0d/bw/A056-0d-1.cpm.bw"),
  A056_RNA_2  = file.path(DATA_ROOT, "04_RNA_0d/bw/A056-0d-2.cpm.bw"),
  A056_RNA_3  = file.path(DATA_ROOT, "04_RNA_0d/bw/A056-0d-3.cpm.bw"),
  RB_RNA_1    = file.path(DATA_ROOT, "04_RNA_0d/bw/RB-0d-1.cpm.bw"),
  RB_RNA_2    = file.path(DATA_ROOT, "04_RNA_0d/bw/RB-0d-2.cpm.bw"),
  RB_RNA_3    = file.path(DATA_ROOT, "04_RNA_0d/bw/RB-0d-3.cpm.bw"),
  A056_ATAC_1 = file.path(DATA_ROOT, "02_ATAC_560/bw/A056-0d-1.cpm.bw"),
  A056_ATAC_2 = file.path(DATA_ROOT, "02_ATAC_560/bw/A056-0d-2.cpm.bw"),
  RB_ATAC_1   = file.path(DATA_ROOT, "02_ATAC_560/bw/RB-0d-1.cpm.bw"),
  RB_ATAC_2   = file.path(DATA_ROOT, "02_ATAC_560/bw/RB-0d-2.cpm.bw"),
  A056_4me_1  = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-4me-0d-1.cpm.bw"),
  A056_4me_2  = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-4me-0d-2.cpm.bw"),
  RB_4me_1    = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-4me-0d-1.cpm.bw"),
  RB_4me_2    = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-4me-0d-2.cpm.bw"),
  A056_27ac_1 = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-27ac-0d-1.cpm.bw"),
  A056_27ac_2 = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-27ac-0d-2.cpm.bw"),
  RB_27ac_1   = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-27ac-0d-1.cpm.bw"),
  RB_27ac_2   = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-27ac-0d-2.cpm.bw"),
  A056_27me_1 = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-27me-0d-1.cpm.bw"),
  A056_27me_2 = file.path(DATA_ROOT, "01_CUTTag_560/bw/A056-27me-0d-2.cpm.bw"),
  RB_27me_1   = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-27me-0d-1.cpm.bw"),
  RB_27me_2   = file.path(DATA_ROOT, "01_CUTTag_560/bw/RB-27me-0d-2.cpm.bw"),
  A056_IgG    = file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_A056-nc.cpm.bw"),
  RB_IgG      = file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_RB-nc.cpm.bw")
)
rles <- lapply(bw_files, import.bw, as = "RleList")

# 合并生物学重复为组平均 RleList
mean_rle2 <- function(a, b) (rles[[a]] + rles[[b]]) / 2
mean_rle3 <- function(a, b, d) (rles[[a]] + rles[[b]] + rles[[d]]) / 3
grp_rles <- list(
  A056_RNA      = mean_rle3("A056_RNA_1", "A056_RNA_2", "A056_RNA_3"),
  RB_RNA        = mean_rle3("RB_RNA_1",   "RB_RNA_2",   "RB_RNA_3"),
  A056_ATAC     = mean_rle2("A056_ATAC_1","A056_ATAC_2"),
  RB_ATAC       = mean_rle2("RB_ATAC_1",  "RB_ATAC_2"),
  A056_H3K4me3  = mean_rle2("A056_4me_1", "A056_4me_2"),
  RB_H3K4me3    = mean_rle2("RB_4me_1",   "RB_4me_2"),
  A056_H3K27ac  = mean_rle2("A056_27ac_1","A056_27ac_2"),
  RB_H3K27ac    = mean_rle2("RB_27ac_1",  "RB_27ac_2"),
  A056_H3K27me3 = mean_rle2("A056_27me_1","A056_27me_2"),
  RB_H3K27me3   = mean_rle2("RB_27me_1",  "RB_27me_2"),
  A056_IgG      = rles$A056_IgG,
  RB_IgG        = rles$RB_IgG
)
rm(rles); gc()

cat("==== [2/5] 计算全基因组 12 条染色体 200 kb 滑窗多组学宏观分布 (Fig. 2A & Fig. S2) ====\n")
genes_gr <- genes(txdb)
si <- Seqinfo(seqnames = chrom_sizes$chr, seqlengths = chrom_sizes$len)
tiles_gr <- tileGenome(si, tilewidth = 200000L, cut.last.tile.in.chrom = TRUE)
tile_dt <- data.table(
  chr = as.character(seqnames(tiles_gr)),
  start = start(tiles_gr),
  end = end(tiles_gr),
  mid_Mb = (start(tiles_gr) + end(tiles_gr)) / 2e6,
  gene_count = countOverlaps(tiles_gr, genes_gr)
)

for (nm in c("A056_RNA", "RB_RNA", "A056_ATAC", "RB_ATAC",
             "A056_H3K4me3", "RB_H3K4me3", "A056_H3K27ac", "RB_H3K27ac",
             "A056_H3K27me3", "RB_H3K27me3", "A056_IgG", "RB_IgG")) {
  ba <- binnedAverage(tiles_gr, grp_rles[[nm]], "val")
  tile_dt[, (nm) := round(ba$val, 4)]
}
for (m in c("ATAC", "H3K4me3", "H3K27ac", "H3K27me3")) {
  tile_dt[, paste0("log2fc_IgG_A056_", m) := round(pmax(0, log2((get(paste0("A056_", m)) + 0.02) / (A056_IgG + 0.02))), 4)]
  tile_dt[, paste0("log2fc_IgG_RB_", m)   := round(pmax(0, log2((get(paste0("RB_", m))   + 0.02) / (RB_IgG   + 0.02))), 4)]
}
# 同时统计定稿峰密度 (每 200 kb 峰个数) 消除背景覆盖干扰，使宏观轨道对比更纯粹
for (gid in names(cs_obj$final_anno)[1:8]) {
  tile_dt[, paste0("peaks_", gid) := countOverlaps(tiles_gr, to_gr(cs_obj$final_anno[[gid]]))]
}
write_tsv_xlsx(tile_dt, file.path(DIR_TABLE, "01_全基因组200kb滑窗多组学信号与峰密度表"), "Genome_200kb_bins")

cat("==== [3/5] 计算全基因体缩放富集曲线 (-3 kb → TSS → Gene Body → TES → +3 kb, Fig. 2B) ====\n")
tpm_mat_dt <- fread(file.path(DATA_ROOT, "04_RNA_0d/counts_tpm/RNA_0d_TPM_matrix.tsv"))
tpm_mean_dt <- tpm_mat_dt[, .(
  gene_id = Gene_ID,
  TPM_A056 = (`A056-0d-1` + `A056-0d-2` + `A056-0d-3`) / 3,
  TPM_RB   = (`RB-0d-1`   + `RB-0d-2`   + `RB-0d-3`) / 3
)]
g_dt <- data.table(
  gene_id = names(genes_gr),
  chr = as.character(seqnames(genes_gr)),
  g_start = start(genes_gr),
  g_end = end(genes_gr),
  g_width = width(genes_gr),
  strand = as.character(strand(genes_gr))
)
g_dt <- merge(g_dt, chrom_sizes, by = "chr")
g_dt <- merge(g_dt, tpm_mean_dt, by = "gene_id", all.x = TRUE)
g_dt[is.na(TPM_A056), `:=`(TPM_A056 = 0, TPM_RB = 0)]
# 选取基因长度 >= 500 bp 且两侧距染色体边界 >= 3 kb 的基因做全基因体缩放 (共 ~29,000 个基因)
g_meta <- g_dt[g_width >= 500L & g_start - 3000L >= 1L & g_end + 3000L <= len]
setorder(g_meta, chr, g_start)

# 30 上游 bins (100bp) + 50 基因体等比例 bins + 30 下游 bins (100bp) = 110 bins
N_UP <- 30L; N_BODY <- 50L; N_DN <- 30L; N_TOT <- N_UP + N_BODY + N_DN
calc_metagene_rle <- function(rle_obj, g_tbl) {
  out_m <- matrix(0, nrow = nrow(g_tbl), ncol = N_TOT)
  up_off <- seq(-3000L, -100L, by = 100L)
  dn_off <- seq(1L, 2901L, by = 100L)
  for (c_nm in unique(g_tbl$chr)) {
    idx <- which(g_tbl$chr == c_nm)
    sg <- g_tbl[idx]
    vec <- as.numeric(rle_obj[[c_nm]])
    if (length(vec) < sg$len[1]) vec <- c(vec, rep(0, sg$len[1] - length(vec)))
    csum <- c(0, cumsum(vec))

    # Left flank (genomic left of g_start, 30 × 100bp)
    l_st <- outer(sg$g_start, up_off, "+")
    l_en <- l_st + 99L
    m_left <- matrix((csum[as.vector(l_en) + 1L] - csum[as.vector(l_st)]) / 100, nrow = nrow(sg), ncol = N_UP)

    # Body (50 proportional bins from g_start to g_end)
    fracs <- seq(0, 1, length.out = N_BODY + 1L)
    b_edges <- round(outer(rep(1, nrow(sg)), fracs) * sg$g_width)
    b_st <- sg$g_start + b_edges[, 1:N_BODY, drop = FALSE]
    b_en <- pmax(b_st, sg$g_start + b_edges[, 2:(N_BODY + 1L), drop = FALSE] - 1L)
    b_w  <- b_en - b_st + 1L
    m_body <- matrix((csum[as.vector(b_en) + 1L] - csum[as.vector(b_st)]) / as.vector(b_w), nrow = nrow(sg), ncol = N_BODY)

    # Right flank (genomic right of g_end, 30 × 100bp)
    r_st <- outer(sg$g_end, dn_off, "+")
    r_en <- r_st + 99L
    m_right <- matrix((csum[as.vector(r_en) + 1L] - csum[as.vector(r_st)]) / 100, nrow = nrow(sg), ncol = N_DN)

    comb <- cbind(m_left, m_body, m_right)
    neg_i <- which(sg$strand == "-")
    if (length(neg_i) > 0) comb[neg_i, ] <- comb[neg_i, N_TOT:1, drop = FALSE]
    out_m[idx, ] <- comb
  }
  out_m
}

meta_rle_keys <- c("A056_ATAC", "RB_ATAC", "A056_H3K4me3", "RB_H3K4me3",
                   "A056_H3K27ac", "RB_H3K27ac", "A056_H3K27me3", "RB_H3K27me3",
                   "A056_IgG", "RB_IgG")
meta_mats <- lapply(setNames(meta_rle_keys, meta_rle_keys), function(k) calc_metagene_rle(grp_rles[[k]], g_meta))

g_up_ext <- ifelse(g_meta$strand == "+", 2000L, 500L)
g_dn_ext <- ifelse(g_meta$strand == "+", 500L, 2000L)
g_meta_gr <- GRanges(g_meta$chr, IRanges(pmax(1L, g_meta$g_start - g_up_ext), pmin(g_meta$len, g_meta$g_end + g_dn_ext)))
smooth_k <- function(v, k = 4L) {
  n <- length(v)
  as.numeric(stats::filter(c(rep(v[1], k), v, rep(v[n], k)), rep(1 / (2 * k + 1), 2 * k + 1))[(k + 1):(k + n)])
}

meta_rows <- list()
for (gv in c("A056", "RB")) {
  igg_m <- meta_mats[[paste0(gv, "_IgG")]]
  tpm_v <- g_meta[[paste0("TPM_", gv)]]
  exp_idx <- which(tpm_v >= 1)
  me_pk <- to_gr(cs_obj$final_anno[[paste0(gv, "_H3K27me3")]])
  pc_idx <- which(overlapsAny(g_meta_gr, me_pk) & tpm_v < 1)

  for (as_nm in c("H3K4me3", "H3K27ac", "ATAC", "H3K27me3")) {
    use_idx <- if (as_nm == "H3K27me3") pc_idx else exp_idx
    ms <- colMeans(meta_mats[[paste0(gv, "_", as_nm)]][use_idx, , drop = FALSE])
    mi <- colMeans(igg_m[use_idx, , drop = FALSE])
    igg_sm <- smooth_k(mi, k = if (as_nm == "H3K27me3") 10L else 4L)
    sig_sm <- smooth_k(ms, k = if (as_nm == "H3K27me3") 2L else 1L)
    meta_rows[[length(meta_rows) + 1L]] <- data.table(
      genotype = gv,
      assay = ifelse(as_nm == "ATAC", "ATAC-seq", as_nm),
      n_genes = length(use_idx),
      bin_idx = seq_len(N_TOT),
      mean_CPM = round(ms, 4),
      igg_CPM = round(mi, 4),
      fold_over_IgG = round((sig_sm + 0.02) / (igg_sm + 0.02), 4)
    )
  }
}
metagene_dt <- rbindlist(meta_rows)
write_tsv_xlsx(metagene_dt, file.path(DIR_TABLE, "02_全基因体TSS至TES四组学信号富集曲线"), "Metagene_TSS_TES")

cat("==== [4/5] 统计四信号共定位 UpSet 模式 (Fig. 2C) ====\n")
upset_rows <- list()
macro_rows <- list()
for (gv in c("A056", "RB")) {
  g_atac <- to_gr(cs_obj$final_anno[[paste0(gv, "_ATAC")]])
  g_k4   <- to_gr(cs_obj$final_anno[[paste0(gv, "_H3K4me3")]])
  g_k27a <- to_gr(cs_obj$final_anno[[paste0(gv, "_H3K27ac")]])
  g_k27m <- to_gr(cs_obj$final_anno[[paste0(gv, "_H3K27me3")]])
  u <- reduce(c(g_atac, g_k4, g_k27a, g_k27m))
  du <- data.table(
    ATAC     = overlapsAny(u, g_atac),
    H3K4me3  = overlapsAny(u, g_k4),
    H3K27ac  = overlapsAny(u, g_k27a),
    H3K27me3 = overlapsAny(u, g_k27m)
  )
  du[, combo := paste(c("ATAC", "H3K4me3", "H3K27ac", "H3K27me3")[c(ATAC, H3K4me3, H3K27ac, H3K27me3)], collapse = "+"), by = .I]
  du[, state_class := fcase(
    H3K27me3 & (H3K4me3 | H3K27ac), "Bivalent / Mixed",
    H3K27me3,                       "Polycomb Repressive",
    H3K4me3 | H3K27ac,              "Active Chromatin",
    default =                       "Accessible-only"
  )]
  s_combo <- du[, .(count = .N), by = .(ATAC, H3K4me3, H3K27ac, H3K27me3, combo, state_class)]
  s_combo[, `:=`(genotype = gv, total_regions = nrow(du), pct = round(100 * count / nrow(du), 2))]
  upset_rows[[gv]] <- s_combo

  s_macro <- du[, .(count = .N), by = state_class]
  s_macro[, `:=`(genotype = gv, pct = round(100 * count / nrow(du), 2))]
  macro_rows[[gv]] <- s_macro
}
upset_dt <- rbindlist(upset_rows)
macro_state_dt <- rbindlist(macro_rows)
write_tsv_xlsx(upset_dt, file.path(DIR_TABLE, "03_四信号共定位UpSet组合统计表"), "UpSet_combinations")
write_tsv_xlsx(macro_state_dt, file.path(DIR_TABLE, "04_四大类染色质状态比例汇总表"), "Macro_states")

cat("==== [5/5] 四组学品种差异 DESeq2 (RB vs A056) + 差异峰热图矩阵 + 8类重点候选基因排查 (Fig. 2D) ====\n")
ann_gene <- fread(file.path(SHARED_ANNO, "merged_RNA_DEG_CUT_annotated.tsv"),
                  select = c("Gene_ID", "Preferred_name", "Description", "Ath_gene", "Ath_description"))
for (j in names(ann_gene)) set(ann_gene, which(ann_gene[[j]] %in% c("-", "")), j, NA_character_)
ann_gene[, Ath_gene := toupper(sub("\\.[0-9]+$", "", Ath_gene))]

classify_3 <- function(raw_anno) {
  fcase(grepl("^Promoter", raw_anno), "Promoter",
        grepl("^Distal", raw_anno),   "Distal Intergenic",
        default = "Genic")
}

# 提取任意区间中心 ±3 kb (60 bins × 100 bp) 矩阵
calc_center_profile <- function(rle_obj, chr_v, center_v, flank = 3000L, bin_w = 100L) {
  nb <- as.integer(2L * flank / bin_w)
  out_m <- matrix(0, nrow = length(chr_v), ncol = nb)
  offs <- seq(-flank, flank - bin_w, by = bin_w)
  len_map <- setNames(chrom_sizes$len, chrom_sizes$chr)
  for (c_nm in unique(chr_v)) {
    idx <- which(chr_v == c_nm)
    clen <- len_map[[c_nm]]
    ctrs <- pmax(flank + 1L, pmin(center_v[idx], clen - flank))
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

diff_specs <- list(
  list(assay = "ATAC-seq", fc = "02_ATAC_560/counts_diff/ATAC_counts.txt",       ga = "A056_ATAC",     gb = "RB_ATAC",     ra = "A056_ATAC",     rb = "RB_ATAC"),
  list(assay = "H3K4me3",  fc = "01_CUTTag_560/counts_diff/4me/4me_counts.txt",  ga = "A056_H3K4me3",  gb = "RB_H3K4me3",  ra = "A056_H3K4me3",  rb = "RB_H3K4me3"),
  list(assay = "H3K27ac",  fc = "01_CUTTag_560/counts_diff/27ac/27ac_counts.txt",ga = "A056_H3K27ac",  gb = "RB_H3K27ac",  ra = "A056_H3K27ac",  rb = "RB_H3K27ac"),
  list(assay = "H3K27me3", fc = "01_CUTTag_560/counts_diff/27me/27me_counts.txt",ga = "A056_H3K27me3", gb = "RB_H3K27me3", ra = "A056_H3K27me3", rb = "RB_H3K27me3")
)

diff_tables <- list()
diff_summary_rows <- list()
diff_curve_rows <- list()
diff_hm_list <- list()

wb_diff <- createWorkbook()

for (sp in diff_specs) {
  fc <- fread(file.path(DATA_ROOT, sp$fc), skip = 1)
  u_gr <- GRanges(fc$Chr, IRanges(fc$Start, fc$End))
  keep <- overlapsAny(u_gr, c(to_gr(cs_obj$final_anno[[sp$ga]]), to_gr(cs_obj$final_anno[[sp$gb]])))
  fc_sub <- fc[keep]
  u_sub_gr <- GRanges(fc_sub$Chr, IRanges(fc_sub$Start, fc_sub$End), union_id = fc_sub$Geneid)

  cnt_m <- as.matrix(fc_sub[, 7:10, with = FALSE])
  rownames(cnt_m) <- fc_sub$Geneid
  colnames(cnt_m) <- c("A056_rep1", "A056_rep2", "RB_rep1", "RB_rep2")
  cd <- data.frame(geno = factor(c("A056", "A056", "RB", "RB"), levels = c("A056", "RB")), row.names = colnames(cnt_m))
  dds <- DESeqDataSetFromMatrix(cnt_m, cd, ~ geno)
  dds <- DESeq(dds, quiet = TRUE)
  res <- as.data.table(as.data.frame(results(dds, contrast = c("geno", "RB", "A056"))), keep.rownames = "union_id")

  cs_u <- as.data.table(annotatePeak(u_sub_gr, tssRegion = c(-3000, 500), TxDb = txdb, level = "gene", verbose = FALSE))
  dt_u <- data.table(
    union_id = fc_sub$Geneid,
    assay = sp$assay,
    chr = fc_sub$Chr,
    start = fc_sub$Start,
    end = fc_sub$End,
    width = fc_sub$End - fc_sub$Start + 1L
  )
  dt_u <- merge(dt_u, res[, .(union_id, baseMean = round(baseMean, 2), log2FC_RB_vs_A056 = round(log2FoldChange, 4), pvalue, padj)], by = "union_id", sort = FALSE)
  dt_u[, diff_direction := fcase(
    !is.na(padj) & padj < 0.05 & log2FC_RB_vs_A056 >=  0.585, "RB_up",
    !is.na(padj) & padj < 0.05 & log2FC_RB_vs_A056 <= -0.585, "A056_up",
    default = "Stable"
  )]
  dt_u <- merge(dt_u, cs_u[, .(union_id, region_3 = classify_3(annotation), annotation, distanceToTSS, gene_id = geneId)], by = "union_id", sort = FALSE)
  dt_u <- merge(dt_u, ann_gene, by.x = "gene_id", by.y = "Gene_ID", all.x = TRUE, sort = FALSE)
  dt_u <- merge(dt_u, tpm_mean_dt, by = "gene_id", all.x = TRUE, sort = FALSE)
  setorder(dt_u, padj, na.last = TRUE)
  diff_tables[[sp$assay]] <- dt_u

  addWorksheet(wb_diff, sp$assay)
  writeData(wb_diff, sp$assay, dt_u, withFilter = TRUE)
  freezePane(wb_diff, sp$assay, firstRow = TRUE)

  n_rb <- sum(dt_u$diff_direction == "RB_up")
  n_a0 <- sum(dt_u$diff_direction == "A056_up")
  n_st <- sum(dt_u$diff_direction == "Stable")
  diff_summary_rows[[sp$assay]] <- data.table(
    assay = sp$assay, union_peaks = nrow(dt_u),
    RB_up = n_rb, A056_up = n_a0, Stable = n_st,
    RB_up_pct = round(100 * n_rb / nrow(dt_u), 2),
    A056_up_pct = round(100 * n_a0 / nrow(dt_u), 2)
  )

  # 提取差异峰中心 ±3 kb 信号曲线与热图抽样矩阵
  sig_sub <- dt_u[diff_direction %in% c("RB_up", "A056_up")]
  setorder(sig_sub, -log2FC_RB_vs_A056)
  ctrs <- as.integer((sig_sub$start + sig_sub$end) / 2)
  m_a056 <- calc_center_profile(grp_rles[[sp$ra]], sig_sub$chr, ctrs, flank = 3000L, bin_w = 100L)
  m_rb   <- calc_center_profile(grp_rles[[sp$rb]], sig_sub$chr, ctrs, flank = 3000L, bin_w = 100L)
  pos_kb <- seq(-2.95, 2.95, by = 0.10)

  for (dir_lbl in c("RB_up", "A056_up")) {
    ii <- which(sig_sub$diff_direction == dir_lbl)
    if (length(ii) == 0) next
    diff_curve_rows[[length(diff_curve_rows) + 1L]] <- data.table(
      assay = sp$assay, diff_group = dir_lbl, n_peaks = length(ii), pos_kb = pos_kb,
      A056_CPM = round(colMeans(m_a056[ii, , drop = FALSE]), 4),
      RB_CPM   = round(colMeans(m_rb[ii, , drop = FALSE]), 4)
    )
  }
  # 保存全部显著差异峰并按各自优势品种峰中心信号强度降序排列 (供 deepTools RdYlBu 风格丝滑热图渲染)
  idx_rb_all <- which(sig_sub$diff_direction == "RB_up")
  idx_a0_all <- which(sig_sub$diff_direction == "A056_up")
  if (length(idx_rb_all) > 1L) idx_rb_all <- idx_rb_all[order(rowMeans(m_rb[idx_rb_all, 25:36, drop = FALSE]), decreasing = TRUE)]
  if (length(idx_a0_all) > 1L) idx_a0_all <- idx_a0_all[order(rowMeans(m_a056[idx_a0_all, 25:36, drop = FALSE]), decreasing = TRUE)]
  hm_keep <- c(idx_rb_all, idx_a0_all)
  diff_hm_list[[sp$assay]] <- list(
    meta = sig_sub[hm_keep, .(union_id, diff_direction, log2FC_RB_vs_A056)],
    mat_A056 = m_a056[hm_keep, , drop = FALSE],
    mat_RB   = m_rb[hm_keep, , drop = FALSE],
    pos_kb   = pos_kb
  )
}

diff_summary_dt <- rbindlist(diff_summary_rows)
diff_curves_dt  <- rbindlist(diff_curve_rows)
write_tsv_xlsx(diff_summary_dt, file.path(DIR_TABLE, "05_四组学品种差异峰数量汇总表"), "Diff_summary")
write_tsv_xlsx(diff_curves_dt,  file.path(DIR_TABLE, "06_差异峰中心正负3kb信号平均曲线"), "Diff_peak_curves")
saveWorkbook(wb_diff, file.path(DIR_TABLE, "07_四组学品种差异峰DESeq2完整注释总表.xlsx"), overwrite = TRUE)

# 检索 Figure 2 列出的 8 类重点候选基因家族在 0d 的表达与表观修饰状态
cand_patterns <- list(
  "1_Tuberization_SP6A"     = "SP6A|FT|AT1G65480",
  "2_Photoperiod_BEL5_CDF1" = "BEL5|BLH1|CDF1|AT5G62430|AT5G02030",
  "3_Immunity_NPR1"         = "NPR1|AT1G64280",
  "4_Photosynthesis_LHC"    = "^LHCA|^LHCB",
  "5_Cytokinin_HK2_3_4"     = "AHK2|AHK3|AHK4|CRE1|AT5G35750|AT1G27320|AT2G01830",
  "6_Proliferation_CYCD_CDK"= "^CYCD|^CDKA|^CDKB",
  "7_Hormone_Wound_PIN_ARF" = "^PIN[1-8]|^ARF[1-9]|^IAA[1-9]|WIND1|RAP2\\.4|AT1G78080",
  "8_Regeneration_WUS_WOX"  = "^WUS$|WOX11|WOX5|AT2G17950|AT3G03660|AT3G11260"
)
all_diff_long <- rbindlist(diff_tables)
cand_hits <- list()
for (mod_nm in names(cand_patterns)) {
  pat <- cand_patterns[[mod_nm]]
  hit <- all_diff_long[
    grepl(pat, Preferred_name, ignore.case = TRUE) |
    grepl(pat, Ath_gene, ignore.case = TRUE) |
    grepl(pat, Description, ignore.case = TRUE)
  ]
  if (nrow(hit) > 0) {
    hit[, module_group := mod_nm]
    cand_hits[[mod_nm]] <- hit
  }
}
cand_genes_dt <- rbindlist(cand_hits, fill = TRUE)
if (nrow(cand_genes_dt) > 0) {
  write_tsv_xlsx(cand_genes_dt, file.path(DIR_TABLE, "08_代表性八类候选基因染色质状态与差异峰清单"), "Candidate_8_groups")
}
write_tsv_xlsx(cs_obj$dist_12, file.path(DIR_TABLE, "09_定稿峰与基因组背景12分类功能注释表"), "Genomic_12_classes")

saveRDS(list(
  tile_200k = tile_dt,
  metagene = metagene_dt,
  upset = upset_dt,
  macro_state = macro_state_dt,
  diff_summary = diff_summary_dt,
  diff_curves = diff_curves_dt,
  diff_hm = diff_hm_list,
  dist_12 = cs_obj$dist_12,
  cand_genes = cand_genes_dt
), file.path(DIR_CACHE, "fig2_all_data.rds"))

cat("==== Fig. 2 全套底层数据计算完毕! 目录:", OUT_ROOT, "====\n")
print(diff_summary_dt)
print(macro_state_dt)
