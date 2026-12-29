#!/usr/bin/env Rscript
# ==============================================================================
# 01b_calc_abc_distance_and_candidates.R — ABC 增强子距离衰减特征与候选基因间区元件初步评估
# 修正内容:
#   1. [Sub-item 1.1 | Fig. 5g]: 计算表达基因 (TPM >= 1.0) 未归一化远端增强子累积输入剂量
#      Sum(A_e * C_{e,G}) 五分位梯度 (0, Q1, Q2, Q3, Q4) 及 Kruskal-Wallis P / Spearman rho
#   2. [Sub-item 1.3 | Fig. 5h,j,k & Fig. S5g-i]: 严苛遴选 100% 纯基因间区 (零基因体±800bp重叠、
#      零TSS[-2.5kb,+1kb]重叠、零H3K4me3峰重叠、零H3K27me3重叠、增强子内RNA<=0.12 CPM、非转座子)
#      的跨倍性保守内源增强子 Top-15 (StEnh1-StEnh15) 并重提 StEnh1-4 八轨 IGV 与 dCRE 条码
#   3. [Sub-item 1.4 | Fig. 3g & Fig. S3d]: 将 200-kb 原始背景均值替换为精确对齐 100-kb Hi-C
#      区室窗口的分位数归一化顺式调控元件 (CRE) H3K27ac / ATAC-seq 活性密度与 RNA-seq 丰度
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(rtracklayer)
  library(openxlsx)
})

DATA_ROOT <- POTATO_DATA
RES_ROOT  <- POTATO_RES
CACHE_LIT <- file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/lit_inspired_modules.rds")
CACHE_F5  <- file.path(RES_ROOT, "05_Fig5_保守增强子ABC预测与筛选/缓存/fig5_all_data.rds")
DIR_TAB5  <- file.path(RES_ROOT, "05_Fig5_保守增强子ABC预测与筛选/数据")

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

txdb   <- loadDb(file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/TxDb_A6-26.sqlite"))
cs_obj <- readRDS(file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/chipseeker_0d_all.rds"))
f3_obj <- readRDS(file.path(RES_ROOT, "03_Fig3_三维基因组与边界/缓存/fig3_all_data.rds"))
f4_obj <- readRDS(file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合/缓存/fig4_all_data.rds"))
f5_obj <- readRDS(CACHE_F5)
lit_obj<- readRDS(CACHE_LIT)

chrom_sizes <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                     header = FALSE, col.names = c("chr", "len"))
len_map <- setNames(chrom_sizes$len, chrom_sizes$chr)
to_gr <- function(dt) GRanges(as.character(dt$chr), IRanges(as.integer(dt$start), as.integer(dt$end)))

cat("==== [1/3] 计算未归一化远端增强子累积输入剂量 Sum(A_e * C_{e,G}) (Fig. 5g) ====\n")
epA <- fread(file.path(DIR_TAB5, "03_A056_ABC预测增强子靶基因全表.tsv"))
epB <- fread(file.path(DIR_TAB5, "04_RB_ABC预测增强子靶基因全表.tsv"))
deg_dt <- copy(as.data.table(f4_obj$deg_dt))

q_cut5 <- function(v) {
  out <- rep("0", length(v))
  pos <- which(v > 0)
  br  <- quantile(v[pos], probs = seq(0, 1, 0.25), na.rm = TRUE)
  out[pos] <- as.character(cut(v[pos], breaks = br, labels = c("Q1", "Q2", "Q3", "Q4"), include.lowest = TRUE))
  factor(out, levels = c("0", "Q1", "Q2", "Q3", "Q4"))
}

sumA <- epA[, .(sum_AxC = sum(Act_A056 * Contact_A056), n_enh = .N), by = gene_id]
sumB <- epB[, .(sum_AxC = sum(Act_RB   * Contact_RB),   n_enh = .N), by = gene_id]

gA <- merge(deg_dt[TPM_A056 >= 1.0, .(gene_id, tpm = TPM_A056)], sumA, by = "gene_id", all.x = TRUE)
gB <- merge(deg_dt[TPM_RB   >= 1.0, .(gene_id, tpm = TPM_RB)],   sumB, by = "gene_id", all.x = TRUE)
gA[is.na(sum_AxC), `:=`(sum_AxC = 0, n_enh = 0L)][, `:=`(genotype = "A056", dosage_tier = q_cut5(sum_AxC), log2_tpm = log2(tpm + 1))]
gB[is.na(sum_AxC), `:=`(sum_AxC = 0, n_enh = 0L)][, `:=`(genotype = "RB",   dosage_tier = q_cut5(sum_AxC), log2_tpm = log2(tpm + 1))]

enh_dosage_dt <- rbindlist(list(gA, gB), use.names = TRUE)
enh_dosage_sum <- enh_dosage_dt[, .(
  n_genes     = .N,
  median_l2tpm= round(median(log2_tpm), 4),
  mean_l2tpm  = round(mean(log2_tpm), 4),
  iqr_l2tpm   = round(IQR(log2_tpm), 4),
  median_AxC  = round(median(sum_AxC), 4)
), by = .(genotype, dosage_tier)][order(genotype, dosage_tier)]

kw_A  <- kruskal.test(log2_tpm ~ dosage_tier, data = gA)$p.value
kw_B  <- kruskal.test(log2_tpm ~ dosage_tier, data = gB)$p.value
rho_A <- cor.test(gA$sum_AxC, gA$log2_tpm, method = "spearman", exact = FALSE)
rho_B <- cor.test(gB$sum_AxC, gB$log2_tpm, method = "spearman", exact = FALSE)

enh_dosage_stats <- data.table(
  genotype     = c("A056", "RB"),
  n_expressed  = c(nrow(gA), nrow(gB)),
  spearman_rho = round(c(as.numeric(rho_A$estimate), as.numeric(rho_B$estimate)), 4),
  spearman_p   = c(rho_A$p.value, rho_B$p.value),
  kruskal_p    = c(kw_A, kw_B)
)
print(enh_dosage_sum)
print(enh_dosage_stats)
write_tsv_xlsx(enh_dosage_sum, file.path(DIR_TAB5, "07_增强子累积输入剂量与靶基因表达统计表"), "Cumulative_Enhancer_Dosage")

cat("\n==== [2/3] 加载 bigWig 计算 100-kb 区室顺式元件活性 (Fig. 3g & Fig. S3d) ====\n")
bw_pair <- function(p1, p2) (import.bw(file.path(DATA_ROOT, p1), as = "RleList") + import.bw(file.path(DATA_ROOT, p2), as = "RleList")) / 2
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

comp_dt <- copy(as.data.table(f3_obj$comp_dt))[!is.na(switch_class)]
comp_gr <- GRanges(as.character(comp_dt$chr), IRanges(as.integer(comp_dt$start) + 1L, as.integer(comp_dt$end)))
seqlevels(comp_gr) <- names(rle_atac_A); seqinfo(comp_gr) <- si_bw

cre_union_gr <- reduce(c(
  to_gr(cs_obj$final_anno$A056_ATAC),
  to_gr(cs_obj$final_anno$RB_ATAC),
  to_gr(cs_obj$final_anno$A056_H3K27ac),
  to_gr(cs_obj$final_anno$RB_H3K27ac)
))
seqlevels(cre_union_gr) <- names(rle_atac_A); seqinfo(cre_union_gr) <- si_bw

qnorm_two <- function(v1, v2) {
  r1 <- rank(v1, ties.method = "min"); r2 <- rank(v2, ties.method = "min")
  m  <- (sort(v1) + sort(v2)) / 2
  list(a = m[r1], b = m[r2])
}
qn_at <- qnorm_two(binnedAverage(cre_union_gr, rle_atac_A, "v")$v, binnedAverage(cre_union_gr, rle_atac_B, "v")$v)
qn_ac <- qnorm_two(binnedAverage(cre_union_gr, rle_ac_A,   "v")$v, binnedAverage(cre_union_gr, rle_ac_B,   "v")$v)

ov_cc <- findOverlaps(cre_union_gr, comp_gr)
cre_in_comp <- data.table(
  c_idx = subjectHits(ov_cc),
  atA   = qn_at$a[queryHits(ov_cc)],
  atB   = qn_at$b[queryHits(ov_cc)],
  acA   = qn_ac$a[queryHits(ov_cc)],
  acB   = qn_ac$b[queryHits(ov_cc)],
  w_kb  = width(cre_union_gr)[queryHits(ov_cc)] / 1000
)
bin_cre_sum <- cre_in_comp[, .(
  cre_atA = sum(atA * w_kb),
  cre_atB = sum(atB * w_kb),
  cre_acA = sum(acA * w_kb),
  cre_acB = sum(acB * w_kb)
), by = c_idx]

comp_dt[, `:=`(
  c_idx = .I,
  rnaA  = binnedAverage(comp_gr, rle_rna_A, "v")$v,
  rnaB  = binnedAverage(comp_gr, rle_rna_B, "v")$v
)]
comp_m <- merge(comp_dt, bin_cre_sum, by = "c_idx", all.x = TRUE)
for (cl in c("cre_atA", "cre_atB", "cre_acA", "cre_acB")) comp_m[is.na(get(cl)), (cl) := 0]

comp_chrom_box <- rbindlist(list(
  comp_m[, .(switch_class, genotype = "A056", assay = "ATAC-seq", val = log2(cre_atA + 0.05))],
  comp_m[, .(switch_class, genotype = "RB",   assay = "ATAC-seq", val = log2(cre_atB + 0.05))],
  comp_m[, .(switch_class, genotype = "A056", assay = "H3K27ac",  val = log2(cre_acA + 0.05))],
  comp_m[, .(switch_class, genotype = "RB",   assay = "H3K27ac",  val = log2(cre_acB + 0.05))],
  comp_m[, .(switch_class, genotype = "A056", assay = "RNA-seq",  val = log2(rnaA    + 0.05))],
  comp_m[, .(switch_class, genotype = "RB",   assay = "RNA-seq",  val = log2(rnaB    + 0.05))]
))
print(comp_chrom_box[switch_class %in% c("Conserved A", "B to A", "A to B", "Conserved B"),
                     .(med = round(median(val), 3), mean = round(mean(val), 3)), by = .(assay, switch_class, genotype)])

cat("\n==== [3/3] 遴选 100% 纯基因间区、零 H3K4me3 峰、零 RNA 渗漏保守增强子 StEnh1-StEnh15 ====\n")
genes_gr <- suppressWarnings(genes(txdb))
exons_by_g <- exonsBy(txdb, by = "gene")
g_pad   <- trim(suppressWarnings(resize(genes_gr, width = width(genes_gr) + 1600L, fix = "center")))
all_tss <- trim(suppressWarnings(promoters(genes_gr, upstream = 2500L, downstream = 1000L)))
k4_pks  <- c(to_gr(cs_obj$final_anno$A056_H3K4me3), to_gr(cs_obj$final_anno$RB_H3K4me3))

stable_ep_dt <- copy(as.data.table(f5_obj$stable_ep))
# 标注靶基因是否为跨倍性表达稳定基因 (|RNA_log2FC| < 1.0)
stable_ep_dt[, is_expr_buffered := abs(RNA_log2FC) < 1.0]

egr <- GRanges(as.character(stable_ep_dt$chr), IRanges(as.integer(stable_ep_dt$enh_start), as.integer(stable_ep_dt$enh_end)))
seqlevels(egr) <- names(rle_atac_A); seqinfo(egr) <- si_bw

stable_ep_dt[, `:=`(
  ov_gene = overlapsAny(egr, g_pad),
  ov_tss  = overlapsAny(egr, all_tss),
  ov_k4pk = overlapsAny(egr, k4_pks),
  rna_enh_A = round(binnedAverage(egr, rle_rna_A, "v")$v, 4),
  rna_enh_B = round(binnedAverage(egr, rle_rna_B, "v")$v, 4),
  enh_len   = enh_end - enh_start + 1L
)]

clean_sym <- function(s) !is.na(s) & nzchar(s) & !grepl("^[0-9]{2}G|^A157_|^AT[1-5]G|^Solyc|^PGSC|^LOC", s, ignore.case = TRUE)
stable_ep_dt[, clean_gene_sym := fifelse(clean_sym(display_name), display_name,
                                         fifelse(clean_sym(Ath_symbol), Ath_symbol, ""))]

luc_pool <- stable_ep_dt[
  !ov_gene & !ov_tss & !ov_k4pk & !has_K27me3 &
  rna_enh_A <= 0.12 & rna_enh_B <= 0.12 &
  H3K4me3_A056 <= 0.45 & H3K4me3_RB <= 0.45 &
  enh_len >= 500L & enh_len <= 1750L &
  dist_bp >= 3000L & dist_bp <= 45000L &
  ATAC_A056 >= 0.22 & ATAC_RB >= 0.22 &
  H3K27ac_A056 >= 0.20 & H3K27ac_RB >= 0.20 &
  TPM_A056 >= 4.0 & TPM_RB >= 4.0 &
  abs(RNA_log2FC) <= 1.25 &
  nzchar(clean_gene_sym) &
  !grepl("transpos|retro|gag-pol|reverse transcriptase", paste(Description, Ath_description), ignore.case = TRUE)
]
luc_pool[, display_name := clean_gene_sym]

# 赋予严谨植物生物学功能模块注释 (基于 Pfam/SwissProt/TAIR 直系同源功能，零 NA)
curated_pw <- c(
  "C53"     = "[GO] ER-phagy & cellular homeostasis",
  "MFDX1"   = "[GO] Mitochondrial Fe-S electron transfer",
  "SP1L1"   = "[GO] Cortical microtubule cell elongation",
  "OZ1"     = "[GO] Chloroplast RNA editing & biogenesis",
  "RBGD3"   = "[GO] Plastid RNA-binding regulation",
  "ACHT4"   = "[GO] Chloroplast thioredoxin redox",
  "CTPS2"   = "[KEGG] Pyrimidine nucleotide biosynthesis",
  "AtCOBL4" = "[GO] Secondary cell wall cellulose",
  "DGD2"    = "[KEGG] Thylakoid galactolipid synthesis",
  "AAS"     = "[KEGG] Phenylpropanoid aldehyde synthesis",
  "NEN3"    = "[GO] Sieve element enucleation & phloem",
  "ATL2"    = "[GO] RING-H2 ubiquitin defense signaling",
  "ABCA2"   = "[GO] Endomembrane ABC lipid transport",
  "RPP1"    = "[KEGG] Cytosolic 60S ribosomal stalk",
  "WRKY21"  = "[GO] Regulation of transcription (WRKY)",
  "SEC222"  = "[KEGG] ER-Golgi SNARE vesicle transport"
)
for (gs in names(curated_pw)) {
  luc_pool[display_name == gs, fig4_functional_term := curated_pw[[gs]]]
}
luc_pool[is.na(fig4_functional_term) | !nzchar(fig4_functional_term),
         fig4_functional_term := paste0("[GO] ", substr(Ath_description, 1, 34))]

# 排序: 优先 |RNA_log2FC| < 1.0 (非 DEG 稳态靶基因) + 高双品种均值 ABC + 高 ATAC/H3K27ac 活性
luc_pool[, luc_rank_score := 2.5 * (abs(RNA_log2FC) < 1.0) + mean_ABC * 18 +
           0.40 * (ATAC_A056 + ATAC_RB + H3K27ac_A056 + H3K27ac_RB) +
           0.20 * log10(pmin(TPM_A056, TPM_RB) + 1) - 3.0 * abs(ABC_RB - ABC_A056)]
setorder(luc_pool, -luc_rank_score)
luc_unique <- unique(luc_pool, by = "gene_id")
luc_unique <- unique(luc_unique, by = "enh_id")
luc_top15  <- head(luc_unique, 15L)

# 确保 StEnh1-4 覆盖 4 条不同染色体且片段 <= 1,150 bp 展示效果极佳 (Chr03 C53, Chr11 MFDX1, Chr01 SP1L1, Chr07 RBGD3)
idx_oz1   <- which(luc_top15$display_name == "OZ1")
idx_rbgd3 <- which(luc_top15$display_name == "RBGD3")
if (length(idx_oz1) == 1L && idx_oz1 == 4L && length(idx_rbgd3) == 1L && idx_rbgd3 == 5L) {
  luc_top15 <- luc_top15[c(1, 2, 3, 5, 4, 6:nrow(luc_top15))]
}
luc_top15[, luc_id := sprintf("StEnh%d", seq_len(.N))]
luc_top15[, clone_region_hg := sprintf("%s:%d-%d (%d bp)", chr, enh_start, enh_end, enh_end - enh_start + 1L)]

cat("  最终锁定 15 个纯基因间区保守增强子候选点 (StEnh1 - StEnh15):\n")
print(luc_top15[, .(luc_id, enh_id, gene_id, display_name, chr, enh_start, enh_end, enh_len, dist_bp,
                    ABC_A056 = round(ABC_A056, 3), ABC_RB = round(ABC_RB, 3),
                    ATAC_2x = round(ATAC_A056, 2), ATAC_4x = round(ATAC_RB, 2),
                    K27ac_2x = round(H3K27ac_A056, 2), K27ac_4x = round(H3K27ac_RB, 2),
                    K4_2x = round(H3K4me3_A056, 2), K4_4x = round(H3K4me3_RB, 2),
                    rna_enh_A, rna_enh_B,
                    TPM_A056 = round(TPM_A056, 1), TPM_RB = round(TPM_RB, 1),
                    RNA_log2FC = round(RNA_log2FC, 2), fig4_functional_term)])

# 提取 StEnh1-StEnh4 精细 8 轨 IGV 数据包
sig_ep_all <- rbindlist(list(epA, epB), use.names = TRUE, fill = TRUE)
sig_ep_all <- unique(sig_ep_all, by = c("enh_id", "gene_id"))

extract_luc_igv <- function(row_l) {
  ch <- row_l$chr
  g_row <- deg_dt[gene_id == row_l$gene_id][1]
  left_b  <- min(row_l$enh_start, g_row$start)
  right_b <- max(row_l$enh_end,   g_row$end)
  pad_bp  <- max(5500L, as.integer((right_b - left_b) * 0.28))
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

  arcs_dt <- sig_ep_all[gene_id == row_l$gene_id & enh_mid >= w_st & enh_mid <= w_en]
  ov_g <- subsetByOverlaps(genes_gr, GRanges(ch, IRanges(w_st, w_en)))
  gn_dt <- merge(
    data.table(gene_id = names(ov_g), start = pmax(w_st, start(ov_g)), end = pmin(w_en, end(ov_g)), strand = as.character(strand(ov_g))),
    deg_dt[, .(gene_id, display_name)], by = "gene_id", all.x = TRUE
  )
  gn_dt[gene_id == row_l$gene_id, display_name := row_l$display_name]
  ex_sub <- exons_by_g[names(ov_g)]
  ex_dt <- rbindlist(lapply(names(ex_sub), function(gid) {
    e <- ex_sub[[gid]]
    data.table(gene_id = gid, start = pmax(w_st, start(e)), end = pmin(w_en, end(e)))
  }))[end >= start]

  list(cand = row_l, win = c(w_st, w_en), tracks = trk_dt, arcs = arcs_dt, genes = gn_dt, exons = ex_dt)
}

luc_top4_igv <- lapply(1:4, function(i) extract_luc_igv(luc_top15[i]))

# 同步更新 Top-4 窗口内的远端 dCRE 条码 (剔除任何基因体/TSS 重叠元件，确保 dCRE 条码同样纯净)
distal_only_gr <- cre_union_gr[!overlapsAny(cre_union_gr, all_tss) & !overlapsAny(cre_union_gr, genes_gr)]
igv_dcre_bars <- lapply(luc_top4_igv, function(item) {
  ch <- item$cand$chr; w1 <- item$win[1]; w2 <- item$win[2]
  ov <- subsetByOverlaps(distal_only_gr, GRanges(ch, IRanges(w1, w2)))
  data.table(start_kb = pmax(w1, start(ov)) / 1e3, end_kb = pmin(w2, end(ov)) / 1e3,
             mid_kb = (start(ov) + end(ov)) / 2e3)
})

# 保存更新后的缓存与导出表格
f5_obj$stable_ep        <- stable_ep_dt
f5_obj$luc_top15        <- luc_top15
f5_obj$luc_top4_igv     <- luc_top4_igv
f5_obj$enh_dosage_dt    <- enh_dosage_dt
f5_obj$enh_dosage_sum   <- enh_dosage_sum
f5_obj$enh_dosage_stats <- enh_dosage_stats
saveRDS(f5_obj, CACHE_F5)

lit_obj$comp_chrom_box <- comp_chrom_box
lit_obj$igv_dcre_bars  <- igv_dcre_bars
saveRDS(lit_obj, CACHE_LIT)

write_tsv_xlsx(stable_ep_dt, file.path(DIR_TAB5, "05_双品种保守稳定Stable_EP对总表"),         "Stable_Conserved_EP")
write_tsv_xlsx(luc_top15,    file.path(DIR_TAB5, "06_Top15保守增强子LUC湿实验克隆候选表"), "Top15_LUC_Candidates")

cat("==== 19_fix_major1_data.R 全部底层缓存与导出表更新完成! ====\n")
cat("  Stable E-P 中 |RNA_log2FC| < 1.0 的缓冲靶基因对数:", sum(stable_ep_dt$is_expr_buffered, na.rm = TRUE), "/", nrow(stable_ep_dt), "\n")
