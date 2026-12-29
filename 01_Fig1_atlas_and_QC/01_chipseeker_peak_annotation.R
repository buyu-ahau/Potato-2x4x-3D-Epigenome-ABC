#!/usr/bin/env Rscript
# ==============================================================================
# 01_chipseeker_peak_annotation.R — MACS3 调控峰集 ChIPseeker 基因组注释与重复一致性统计
# 用途:
#   1. 基于 A6-26.anno.gtf + A6-26.chrom.sizes 构建并缓存 TxDb_A6-26.sqlite
#   2. 对 8 套定稿峰集 (A056/RB × ATAC, H3K4me3, H3K27ac, H3K27me3) + ATAC可信子集 进行 ChIPseeker 注释
#   3. 对 16 个单重复 MACS3 q<0.05 峰集进行逐库注释与启动子基因重复一致性统计
#   4. 生成 200,000 个非细胞器插入区全基因组随机位点作为背景期望分布
#   5. 同时输出 3分类 (Fig.1C) / 7分类 / 12分类 (Fig.2E) 基因组分布汇总表及带功能与0d表达的完整注释总表
# 输入:
#   $POTATO_DATA/
#   $POTATO_ANNO/ (基因功能与GO/KEGG注释表)
# 输出:
#   缓存: $POTATO_RES/00_ChIPseeker_注释/缓存/{TxDb_A6-26.sqlite, chipseeker_0d_all.rds}
#   表格: $POTATO_RES/00_ChIPseeker_注释/数据/*.{tsv,xlsx}
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(txdbmaker)
  library(AnnotationDbi)
  library(ChIPseeker)
  library(org.At.tair.db)
  library(openxlsx)
})

options(ChIPseeker.downstreamDistance = 3000)
set.seed(20261124)

DATA_ROOT <- POTATO_DATA
SHARED_ANNO <- POTATO_ANNO
OUT_ROOT <- file.path(POTATO_RES, "00_ChIPseeker_注释")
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

cat("==== [1/6] 构建或加载 TxDb_A6-26.sqlite ====\n")
cs <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
            header = FALSE, col.names = c("chr", "len"))
txdb_file <- file.path(DIR_CACHE, "TxDb_A6-26.sqlite")
if (file.exists(txdb_file)) {
  txdb <- loadDb(txdb_file)
} else {
  ci <- Seqinfo(seqnames = cs$chr, seqlengths = cs$len, isCircular = rep(FALSE, nrow(cs)), genome = "A6-26")
  txdb <- suppressWarnings(makeTxDbFromGFF(
    file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.anno.gtf"),
    format = "gtf", chrominfo = ci
  ))
  saveDb(txdb, txdb_file)
}
cat(sprintf("  TxDb 就绪: %d 条染色体, %d 个基因\n", length(seqlevels(txdb)), length(genes(txdb))))

cat("==== [2/6] 加载基因功能注释与我方 0d RNA TPM ====\n")
ann <- fread(file.path(SHARED_ANNO, "merged_RNA_DEG_CUT_annotated.tsv"),
             select = c("Gene_ID", "Preferred_name", "Description", "Ath_gene", "Ath_description"))
for (j in names(ann)) set(ann, which(ann[[j]] %in% c("-", "")), j, NA_character_)
ann[, Ath_gene := toupper(sub("\\.[0-9]+$", "", Ath_gene))]
agi <- intersect(unique(na.omit(ann$Ath_gene)), keys(org.At.tair.db, keytype = "TAIR"))
sym_list <- mapIds(org.At.tair.db, keys = agi, column = "SYMBOL", keytype = "TAIR", multiVals = "list")
sym_vec <- vapply(sym_list, function(v) if (length(v) == 0 || all(is.na(v))) NA_character_ else as.character(v[1]), character(1))
ann[, Ath_symbol := unname(sym_vec[Ath_gene])]

go_dt <- fread(file.path(SHARED_ANNO, "go_long.tsv"), header = FALSE, col.names = c("go", "gene", "term"))
go_dt <- go_dt[!is.na(term) & !term %in% c("-", "")]
go_g <- go_dt[, .(GO_terms = paste(unique(term), collapse = "; ")), by = gene]
go_g[nchar(GO_terms) > 3000, GO_terms := paste0(substr(GO_terms, 1, 3000), " ...")]

kegg_dt <- fread(file.path(SHARED_ANNO, "kegg_long.tsv"), header = FALSE, col.names = c("pathway", "gene"))
kegg_dt <- kegg_dt[!is.na(pathway) & !pathway %in% c("-", "")]
bad_kegg <- "infect|disease|cancer|carcino|Parkinson|Alzheimer|Huntington|hepat|virus|viral|Human|sarcoma|leukemia|addict|cardio|diabet|depress|Estrogen|Melanoma|myeloid|Influenza|Measles|papilloma|prion|Salmonella|Shigel|Tubercul|Toxoplas|Leishman|Chagas|Malaria|Amphetamine|Morphine|Nicotine|Alcohol|Rheumat|lupus|asthma|thyroid|Insulin|Cushing|atheroscler|pertussis|Legionel|Staphyl|Vibrio|Yersinia|p53|FoxO|JAK-STAT|Apelin|Relaxin|GnRH|Prolactin|Oxytocin|Thermogen|Axon|Synap|neuro|Cholinergic|Dopamin|Serotonerg|GABAergic|Glutamatergic|Endocrine|Osteoclast|Platelet|Leukocyte|Antigen|Th17|cell receptor|NOD-like|Toll-like|Natural killer|Chemokine|Complement|Hematopoie|Adipocyt|Aldosterone|Renin|Vascular|Cardiac|Gastric|Pancreat|Bile|Salivary|Mineral absorption|digestion|cocaine|map[0-9]"
kegg_dt <- kegg_dt[!grepl(bad_kegg, pathway, ignore.case = TRUE)]
kegg_g <- kegg_dt[, .(KEGG_pathways = paste(unique(pathway), collapse = "; ")), by = gene]

tpm_dt <- fread(file.path(DATA_ROOT, "04_RNA_0d/counts_tpm/RNA_0d_TPM_matrix.tsv"))
tpm_dt[, `:=`(
  RNA_TPM_A056 = round((`A056-0d-1` + `A056-0d-2` + `A056-0d-3`) / 3, 3),
  RNA_TPM_RB   = round((`RB-0d-1`   + `RB-0d-2`   + `RB-0d-3`) / 3, 3)
)]
tpm_sub <- tpm_dt[, .(Gene_ID, RNA_TPM_A056, RNA_TPM_RB)]

bl_dt <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/organelle_numt_nupt.bed"), header = FALSE, select = 1:3)
bl_gr <- reduce(GRanges(bl_dt$V1, IRanges(bl_dt$V2 + 1L, bl_dt$V3)))

# 统一分类映射函数: 3类 (Fig.1C) / 7类 / 12类 (Fig.2E)
classify_regions <- function(raw_anno) {
  r12 <- fcase(
    grepl("^Promoter \\(<=1kb\\)", raw_anno), "Promoter (<=1kb)",
    grepl("^Promoter \\(1-2kb\\)", raw_anno), "Promoter (1-2kb)",
    grepl("^Promoter \\(2-3kb\\)", raw_anno), "Promoter (2-3kb)",
    grepl("^5' UTR", raw_anno),               "5' UTR",
    grepl("^Exon .* exon 1 of", raw_anno),    "1st Exon",
    grepl("^Exon ", raw_anno),                "Other Exon",
    grepl("^Intron .* intron 1 of", raw_anno),"1st Intron",
    grepl("^Intron ", raw_anno),              "Other Intron",
    grepl("^3' UTR", raw_anno),               "3' UTR",
    grepl("^Downstream \\(<1kb\\)|^Downstream \\(<=300", raw_anno), "Downstream (<=1kb)",
    grepl("^Downstream ", raw_anno),          "Downstream (1-3kb)",
    default = "Distal Intergenic"
  )
  r7 <- fcase(
    grepl("^Promoter", r12),   "Promoter",
    r12 == "5' UTR",           "5' UTR",
    grepl("Exon$", r12),       "Exon",
    grepl("Intron$", r12),     "Intron",
    r12 == "3' UTR",           "3' UTR",
    grepl("^Downstream", r12), "Downstream",
    default = "Distal Intergenic"
  )
  r3 <- fcase(
    r7 == "Promoter",          "Promoter",
    r7 == "Distal Intergenic", "Distal Intergenic",
    default = "Genic"
  )
  list(region_3 = r3, region_7 = r7, region_12 = r12)
}

LEV_3  <- c("Promoter", "Genic", "Distal Intergenic")
LEV_7  <- c("Promoter", "5' UTR", "Exon", "Intron", "3' UTR", "Downstream", "Distal Intergenic")
LEV_12 <- c("Promoter (<=1kb)", "Promoter (1-2kb)", "Promoter (2-3kb)",
            "5' UTR", "1st Exon", "Other Exon", "1st Intron", "Other Intron",
            "3' UTR", "Downstream (<=1kb)", "Downstream (1-3kb)", "Distal Intergenic")

read_bed_gr <- function(path) {
  d <- fread(path, header = FALSE)
  GRanges(d$V1, IRanges(d$V2 + 1L, d$V3))
}

cat("==== [3/6] 注释 8 套定稿峰集 (含四组学共定位标记与 CPM/IgG 定量) ====\n")
final_specs <- data.table(
  group_id = c("A056_ATAC", "RB_ATAC", "A056_H3K4me3", "RB_H3K4me3", "A056_H3K27ac", "RB_H3K27ac", "A056_H3K27me3", "RB_H3K27me3"),
  genotype = rep(c("A056", "RB"), 4),
  assay    = rep(c("ATAC", "H3K4me3", "H3K27ac", "H3K27me3"), each = 2),
  bed_path = c(
    file.path(DATA_ROOT, "02_ATAC_560/peaks_final/A056-ATAC.final.bed"),
    file.path(DATA_ROOT, "02_ATAC_560/peaks_final/RB-ATAC.final.bed"),
    file.path(DATA_ROOT, "01_CUTTag_560/peaks_final/A056-4me.final.bed"),
    file.path(DATA_ROOT, "01_CUTTag_560/peaks_final/RB-4me.final.bed"),
    file.path(DATA_ROOT, "01_CUTTag_560/peaks_final/A056-27ac.final.bed"),
    file.path(DATA_ROOT, "01_CUTTag_560/peaks_final/RB-27ac.final.bed"),
    file.path(DATA_ROOT, "01_CUTTag_560/peaks_final/A056-27me.final.bed"),
    file.path(DATA_ROOT, "01_CUTTag_560/peaks_final/RB-27me.final.bed")
  ),
  mbs_path = c(
    file.path(DATA_ROOT, "02_ATAC_560/peaks_final/A056-ATAC.mbs.tab"),
    file.path(DATA_ROOT, "02_ATAC_560/peaks_final/RB-ATAC.mbs.tab"),
    file.path(DATA_ROOT, "01_CUTTag_560/peaks_final/A056-4me.mbs.tab"),
    file.path(DATA_ROOT, "01_CUTTag_560/peaks_final/RB-4me.mbs.tab"),
    file.path(DATA_ROOT, "01_CUTTag_560/peaks_final/A056-27ac.mbs.tab"),
    file.path(DATA_ROOT, "01_CUTTag_560/peaks_final/RB-27ac.mbs.tab"),
    file.path(DATA_ROOT, "01_CUTTag_560/peaks_final/A056-27me.mbs.tab"),
    file.path(DATA_ROOT, "01_CUTTag_560/peaks_final/RB-27me.mbs.tab")
  )
)

gr_final_map <- list()
for (i in seq_len(nrow(final_specs))) {
  sp <- final_specs[i]
  if (sp$assay == "ATAC") {
    mbs <- fread(sp$mbs_path, header = FALSE, skip = 1,
                 col.names = c("chr", "start0", "end", "CPM_rep1", "CPM_rep2", "CPM_IgG"))
    for (col_nm in c("CPM_rep1", "CPM_rep2", "CPM_IgG")) {
      mbs[, (col_nm) := suppressWarnings(as.numeric(get(col_nm)))]
      set(mbs, which(is.na(mbs[[col_nm]])), col_nm, 0)
    }
    mbs[, ratio := ((CPM_rep1 + CPM_rep2) / 2 + 0.05) / (CPM_IgG + 0.05)]
    keep_mbs <- mbs[ratio >= 2.0]
    gr_final_map[[sp$group_id]] <- GRanges(keep_mbs$chr, IRanges(keep_mbs$start0 + 1L, keep_mbs$end))
  } else {
    gr_final_map[[sp$group_id]] <- read_bed_gr(sp$bed_path)
  }
}

final_anno_list <- list()
for (i in seq_len(nrow(final_specs))) {
  sp <- final_specs[i]
  bed <- fread(sp$bed_path, header = FALSE)
  if (ncol(bed) >= 4) {
    bed <- bed[, .(chr = V1, start0 = V2, end = V3, IgG_ratio = as.numeric(V4))]
  } else {
    bed <- bed[, .(chr = V1, start0 = V2, end = V3, IgG_ratio = NA_real_)]
  }
  setorder(bed, chr, start0)
  bed[, peak_id := sprintf("%s_%05d", sp$group_id, .I)]

  if (file.exists(sp$mbs_path)) {
    mbs <- fread(sp$mbs_path, header = FALSE, skip = 1,
                 col.names = c("chr", "start0", "end", "CPM_rep1", "CPM_rep2", "CPM_IgG"))
    for (col_nm in c("CPM_rep1", "CPM_rep2", "CPM_IgG")) {
      mbs[, (col_nm) := suppressWarnings(as.numeric(get(col_nm)))]
      set(mbs, which(is.na(mbs[[col_nm]])), col_nm, 0)
    }
    bed <- merge(bed, mbs, by = c("chr", "start0", "end"), all.x = TRUE, sort = FALSE)
    setorder(bed, chr, start0)
    bed[, CPM_mean := round((CPM_rep1 + CPM_rep2) / 2, 4)]
    bed[is.na(IgG_ratio), IgG_ratio := round((CPM_mean + 0.05) / (CPM_IgG + 0.05), 3)]
    # ATAC 与 CUT&Tag 统一采用信号/同品种IgG >= 2.0 过滤非特异热点
    if (sp$assay == "ATAC") {
      bed <- bed[IgG_ratio >= 2.0]
      bed[, peak_id := sprintf("%s_%05d", sp$group_id, .I)]
      fwrite(bed[, .(chr, start0, end, IgG_ratio)],
             file.path(DIR_TABLE, paste0(sp$genotype, "-ATAC.igg2.final.bed")),
             sep = "\t", col.names = FALSE)
    }
  } else {
    bed[, `:=`(CPM_rep1 = NA_real_, CPM_rep2 = NA_real_, CPM_mean = NA_real_, CPM_IgG = NA_real_)]
  }

  gr <- GRanges(bed$chr, IRanges(bed$start0 + 1L, bed$end), peak_id = bed$peak_id)
  cs_res <- as.data.table(annotatePeak(gr, tssRegion = c(-3000, 500), TxDb = txdb, level = "gene", verbose = FALSE))
  cls <- classify_regions(cs_res$annotation)
  cs_sub <- data.table(
    peak_id = cs_res$peak_id,
    annotation_raw = cs_res$annotation,
    region_3 = cls$region_3,
    region_7 = cls$region_7,
    region_12 = cls$region_12,
    in_promoter_2kb = fifelse(cs_res$distanceToTSS >= -2000 & cs_res$distanceToTSS <= 500, "yes", "no"),
    distanceToTSS = cs_res$distanceToTSS,
    gene_id = cs_res$geneId,
    gene_strand = fifelse(cs_res$geneStrand %in% c(1, "1", "+"), "+", "-")
  )

  dt <- merge(bed, cs_sub, by = "peak_id", sort = FALSE)
  setorder(dt, chr, start0)
  pg <- GRanges(dt$chr, IRanges(dt$start0 + 1L, dt$end))
  gv <- sp$genotype
  dt[, `:=`(
    group_id = sp$group_id,
    genotype = gv,
    assay = sp$assay,
    start = start0 + 1L,
    width = end - start0,
    overlap_ATAC     = fifelse(overlapsAny(pg, gr_final_map[[paste0(gv, "_ATAC")]]),     "yes", "no"),
    overlap_H3K4me3  = fifelse(overlapsAny(pg, gr_final_map[[paste0(gv, "_H3K4me3")]]),  "yes", "no"),
    overlap_H3K27ac  = fifelse(overlapsAny(pg, gr_final_map[[paste0(gv, "_H3K27ac")]]),  "yes", "no"),
    overlap_H3K27me3 = fifelse(overlapsAny(pg, gr_final_map[[paste0(gv, "_H3K27me3")]]), "yes", "no")
  )]
  dt[, ATAC_credible := fifelse(assay == "ATAC" & (overlap_H3K4me3 == "yes" | overlap_H3K27ac == "yes"), "yes",
                         fifelse(assay == "ATAC", "no", NA_character_))]

  dt <- merge(dt, ann, by.x = "gene_id", by.y = "Gene_ID", all.x = TRUE, sort = FALSE)
  dt <- merge(dt, tpm_sub, by.x = "gene_id", by.y = "Gene_ID", all.x = TRUE, sort = FALSE)
  dt <- merge(dt, go_g, by.x = "gene_id", by.y = "gene", all.x = TRUE, sort = FALSE)
  dt <- merge(dt, kegg_g, by.x = "gene_id", by.y = "gene", all.x = TRUE, sort = FALSE)
  setorder(dt, chr, start)

  dt <- dt[, .(
    peak_id, group_id, genotype, assay, chr, start, end, width,
    CPM_rep1, CPM_rep2, CPM_mean, CPM_IgG, IgG_ratio,
    overlap_ATAC, overlap_H3K4me3, overlap_H3K27ac, overlap_H3K27me3, ATAC_credible,
    region_3, region_7, region_12, in_promoter_2kb, annotation_raw, distanceToTSS,
    gene_id, gene_strand, gene_name = Preferred_name, gene_description = Description,
    Ath_AGI = Ath_gene, Ath_symbol, Ath_description,
    RNA_TPM_A056, RNA_TPM_RB, GO_terms, KEGG_pathways
  )]
  final_anno_list[[sp$group_id]] <- dt
  cat(sprintf("  [定稿峰] %-14s: %6d 峰 | Promoter(3kb)=%5.1f%% | Promoter(2kb)=%5.1f%% | Distal=%5.1f%%\n",
              sp$group_id, nrow(dt),
              100 * mean(dt$region_3 == "Promoter"),
              100 * mean(dt$in_promoter_2kb == "yes"),
              100 * mean(dt$region_3 == "Distal Intergenic")))
}

# 同时附一份 ATAC 可信子集 (与 H3K4me3 或 H3K27ac 重叠) 用于分布对照
for (gv in c("A056", "RB")) {
  sub_dt <- copy(final_anno_list[[paste0(gv, "_ATAC")]][ATAC_credible == "yes"])
  sub_dt[, group_id := paste0(gv, "_ATAC_credible")]
  final_anno_list[[paste0(gv, "_ATAC_credible")]] <- sub_dt
}

cat("==== [4/6] 注释 16 个单重复 MACS3 q<0.05 峰集 (去 NUMT/NUPT) ====\n")
q05_cut <- -log10(0.05)
rep_specs <- rbindlist(list(
  data.table(sample = c("A056-0d-1", "A056-0d-2", "RB-0d-1", "RB-0d-2"),
             genotype = c("A056", "A056", "RB", "RB"), assay = "ATAC", rep = c("rep1", "rep2", "rep1", "rep2"),
             path = file.path(DATA_ROOT, "02_ATAC_560/peaks_per_rep",
                              c("A056-0d-1_peaks.narrowPeak", "A056-0d-2_peaks.narrowPeak", "RB-0d-1_peaks.narrowPeak", "RB-0d-2_peaks.narrowPeak"))),
  data.table(sample = c("A056-4me-0d-1", "A056-4me-0d-2", "RB-4me-0d-1", "RB-4me-0d-2"),
             genotype = c("A056", "A056", "RB", "RB"), assay = "H3K4me3", rep = c("rep1", "rep2", "rep1", "rep2"),
             path = file.path(DATA_ROOT, "01_CUTTag_560/peaks_per_rep",
                              c("A056-4me-0d-1_peaks.narrowPeak", "A056-4me-0d-2_peaks.narrowPeak", "RB-4me-0d-1_peaks.narrowPeak", "RB-4me-0d-2_peaks.narrowPeak"))),
  data.table(sample = c("A056-27ac-0d-1", "A056-27ac-0d-2", "RB-27ac-0d-1", "RB-27ac-0d-2"),
             genotype = c("A056", "A056", "RB", "RB"), assay = "H3K27ac", rep = c("rep1", "rep2", "rep1", "rep2"),
             path = file.path(DATA_ROOT, "01_CUTTag_560/peaks_per_rep",
                              c("A056-27ac-0d-1_peaks.narrowPeak", "A056-27ac-0d-2_peaks.narrowPeak", "RB-27ac-0d-1_peaks.narrowPeak", "RB-27ac-0d-2_peaks.narrowPeak"))),
  data.table(sample = c("A056-27me-0d-1", "A056-27me-0d-2", "RB-27me-0d-1", "RB-27me-0d-2"),
             genotype = c("A056", "A056", "RB", "RB"), assay = "H3K27me3", rep = c("rep1", "rep2", "rep1", "rep2"),
             path = file.path(DATA_ROOT, "01_CUTTag_560/peaks_per_rep",
                              c("A056-27me-0d-1_peaks.broadPeak", "A056-27me-0d-2_peaks.broadPeak", "RB-27me-0d-1_peaks.broadPeak", "RB-27me-0d-2_peaks.broadPeak")))
))

rep_summary_rows <- list()
rep_prom_genes <- list()
for (i in seq_len(nrow(rep_specs))) {
  rs <- rep_specs[i]
  pk <- fread(rs$path, header = FALSE)
  n_raw_file <- nrow(pk)
  pk_q05 <- pk[V9 >= q05_cut]
  n_q05 <- nrow(pk_q05)
  gr_q05 <- GRanges(pk_q05$V1, IRanges(pk_q05$V2 + 1L, pk_q05$V3))
  keep <- !overlapsAny(gr_q05, bl_gr)
  gr_clean <- gr_q05[keep]
  cs_r <- as.data.table(annotatePeak(gr_clean, tssRegion = c(-3000, 500), TxDb = txdb, level = "gene", verbose = FALSE))
  cls_r <- classify_regions(cs_r$annotation)
  p3_genes <- unique(cs_r[cls_r$region_3 == "Promoter", geneId])
  p2_genes <- unique(cs_r[distanceToTSS >= -2000 & distanceToTSS <= 500, geneId])
  rep_prom_genes[[paste0(rs$genotype, "_", rs$assay, "_", rs$rep)]] <- list(g3 = p3_genes, g2 = p2_genes)
  rep_summary_rows[[i]] <- data.table(
    sample = rs$sample, genotype = rs$genotype, assay = rs$assay, replicate = rs$rep,
    macs3_q05_peaks = n_q05,
    numt_removed_peaks = length(gr_clean),
    promoter_3kb_pct = round(100 * mean(cls_r$region_3 == "Promoter"), 2),
    promoter_2kb_pct = round(100 * mean(cs_r$distanceToTSS >= -2000 & cs_r$distanceToTSS <= 500), 2),
    genic_pct = round(100 * mean(cls_r$region_3 == "Genic"), 2),
    distal_pct = round(100 * mean(cls_r$region_3 == "Distal Intergenic"), 2),
    promoter_3kb_unique_genes = length(p3_genes),
    promoter_2kb_unique_genes = length(p2_genes)
  )
}
rep_summary_dt <- rbindlist(rep_summary_rows)

# 计算单重复启动子基因一致性 (Jaccard 与 交集数)
rep_concord_rows <- list()
for (gv in c("A056", "RB")) {
  for (as in c("ATAC", "H3K4me3", "H3K27ac", "H3K27me3")) {
    r1 <- rep_prom_genes[[paste0(gv, "_", as, "_rep1")]]
    r2 <- rep_prom_genes[[paste0(gv, "_", as, "_rep2")]]
    i3 <- length(intersect(r1$g3, r2$g3)); u3 <- length(union(r1$g3, r2$g3))
    i2 <- length(intersect(r1$g2, r2$g2)); u2 <- length(union(r1$g2, r2$g2))
    rep_concord_rows[[length(rep_concord_rows) + 1L]] <- data.table(
      genotype = gv, assay = as,
      rep1_prom3kb_genes = length(r1$g3), rep2_prom3kb_genes = length(r2$g3),
      shared_prom3kb_genes = i3, jaccard_prom3kb = round(i3 / max(u3, 1L), 3),
      rep1_prom2kb_genes = length(r1$g2), rep2_prom2kb_genes = length(r2$g2),
      shared_prom2kb_genes = i2, jaccard_prom2kb = round(i2 / max(u2, 1L), 3)
    )
  }
}
rep_concord_dt <- rbindlist(rep_concord_rows)

cat("==== [5/6] 生成 200,000 个非细胞器基因组随机位点背景 ====\n")
n_bg <- 250000L
bg_chr <- sample(cs$chr, n_bg, replace = TRUE, prob = as.numeric(cs$len))
len_map <- setNames(cs$len, cs$chr)
bg_pos <- vapply(bg_chr, function(c) sample.int(len_map[[c]], 1L), integer(1))
bg_gr <- GRanges(bg_chr, IRanges(bg_pos, bg_pos))
bg_gr <- bg_gr[!overlapsAny(bg_gr, bl_gr)][seq_len(200000L)]
bg_cs <- as.data.table(annotatePeak(bg_gr, tssRegion = c(-3000, 500), TxDb = txdb, level = "gene", verbose = FALSE))
bg_cls <- classify_regions(bg_cs$annotation)
bg_dt <- data.table(
  group_id = "Genome_Background",
  genotype = "Background",
  assay = "Random_200k",
  region_3 = bg_cls$region_3,
  region_7 = bg_cls$region_7,
  region_12 = bg_cls$region_12,
  in_promoter_2kb = fifelse(bg_cs$distanceToTSS >= -2000 & bg_cs$distanceToTSS <= 500, "yes", "no"),
  distanceToTSS = bg_cs$distanceToTSS
)

cat("==== [6/6] 汇总 3分类 / 7分类 / 12分类 分布表并写出 TSV + XLSX ====\n")
all_dist_input <- rbindlist(list(
  rbindlist(lapply(final_anno_list, function(d) d[, .(group_id, genotype, assay, region_3, region_7, region_12, in_promoter_2kb, distanceToTSS)])),
  bg_dt
))

make_dist_table <- function(dt, col_name, levels_vec) {
  cnt <- dt[, .N, by = c("group_id", col_name)]
  cnt[, pct := round(100 * N / sum(N), 2), by = group_id]
  cnt[, (col_name) := factor(get(col_name), levels = levels_vec)]
  wide_pct <- dcast(cnt, group_id ~ get(col_name), value.var = "pct", fill = 0)
  tot <- dt[, .(total_peaks = .N, promoter_2kb_pct = round(100 * mean(in_promoter_2kb == "yes"), 2)), by = group_id]
  out <- merge(tot, wide_pct, by = "group_id", sort = FALSE)
  ord <- c("A056_H3K4me3", "RB_H3K4me3", "A056_H3K27ac", "RB_H3K27ac",
           "A056_H3K27me3", "RB_H3K27me3", "A056_ATAC", "RB_ATAC",
           "A056_ATAC_credible", "RB_ATAC_credible", "Genome_Background")
  out[match(ord, group_id)]
}

dist_3_dt  <- make_dist_table(all_dist_input, "region_3",  LEV_3)
dist_7_dt  <- make_dist_table(all_dist_input, "region_7",  LEV_7)
dist_12_dt <- make_dist_table(all_dist_input, "region_12", LEV_12)

write_tsv_xlsx(dist_3_dt,      file.path(DIR_TABLE, "01_定稿峰_3分类分布汇总_Fig1C口径"), "3_classes")
write_tsv_xlsx(dist_7_dt,      file.path(DIR_TABLE, "02_定稿峰_7分类分布汇总"),           "7_classes")
write_tsv_xlsx(dist_12_dt,     file.path(DIR_TABLE, "03_定稿峰_12分类分布汇总_Fig2E口径"), "12_classes")
write_tsv_xlsx(rep_summary_dt, file.path(DIR_TABLE, "04_单重复q05峰_ChIPseeker注释汇总"), "per_replicate_q05")
write_tsv_xlsx(rep_concord_dt, file.path(DIR_TABLE, "05_单重复启动子基因一致性汇总"),     "promoter_concordance")

# 写出 8 套定稿峰逐峰注释 TSV 及综合多 Sheet XLSX
wb_all <- createWorkbook()
addWorksheet(wb_all, "12分类分布汇总")
writeData(wb_all, "12分类分布汇总", dist_12_dt, withFilter = TRUE)
addWorksheet(wb_all, "3分类分布汇总")
writeData(wb_all, "3分类分布汇总", dist_3_dt, withFilter = TRUE)
addWorksheet(wb_all, "单重复启动子一致性")
writeData(wb_all, "单重复启动子一致性", rep_concord_dt, withFilter = TRUE)

for (gid in final_specs$group_id) {
  d <- final_anno_list[[gid]]
  fwrite(d, file.path(DIR_TABLE, paste0("定稿峰注释_", gid, ".tsv")), sep = "\t", quote = FALSE, na = "")
  addWorksheet(wb_all, gid)
  writeData(wb_all, gid, d, withFilter = TRUE)
  freezePane(wb_all, gid, firstRow = TRUE)
}
saveWorkbook(wb_all, file.path(DIR_TABLE, "00_0d四组学定稿峰_ChIPseeker注释总表.xlsx"), overwrite = TRUE)

saveRDS(list(
  final_anno = final_anno_list,
  bg_dt = bg_dt,
  dist_3 = dist_3_dt,
  dist_7 = dist_7_dt,
  dist_12 = dist_12_dt,
  rep_summary = rep_summary_dt,
  rep_concord = rep_concord_dt
), file.path(DIR_CACHE, "chipseeker_0d_all.rds"))

cat("\n=== 12分类分布汇总 (%) ===\n")
print(dist_12_dt)
cat("\n=== 单重复启动子基因一致性 ===\n")
print(rep_concord_dt)
cat("\n==== 全部注释完成! 输出目录:", OUT_ROOT, "====\n")
