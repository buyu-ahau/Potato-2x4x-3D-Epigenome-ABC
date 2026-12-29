#!/usr/bin/env Rscript
# ==============================================================================
# 01_calc_DEGs_enrichment_and_loci.R — Fig. 4 与 Fig. S4 DESeq2 差异表达、GO/KEGG 通路富集与代表基因座多组学整合计算
# 覆盖染色质与转录组整合核心模块:
#   1. [Fig. 4a] 0d RNA-seq 6样本 VST PCA 与样本相关性
#   2. [Fig. 4b] DESeq2 (RB vs A056, padj<0.05 & |log2FC|>=1) 差异表达基因火山图、箱线/小提琴分布与重点基因标注
#   3. [Fig. 4c] 上调 (RB-up)、下调 (RB-down)、稳定表达 (Stable) 三类基因的全基因体 (-3kb->TSS->TES->+3kb) 四组学变化与热图矩阵
#   4. [Fig. 4d]
#        - Da: 上调 DEGs 与下调 DEGs 分别独立进行植物纯净 GO 与 KEGG 富集分析 (剔除全部人类/动物疾病通路)
#        - Db: 四象限顺式调控耦合分布 (ATAC / H3K4me3 / H3K27ac / H3K27me3 log2FC vs RNA log2FC)
#              + 方向、效应量与统计不确定性 (Spearman rho [95% CI] 与同向优势比 Odds Ratio [95% CI])
#   5. [Fig. 4e & Fig. S4] 代表性多组学基因座轨道提取 (1个激活型 Q1 + 1个 Polycomb 抑制型主图位点 + 异向象限附图位点，含局部 10kb/20kb 差异 Hi-C 三角矩阵 + 五组学轨道 + 基因结构)
# 输出:
#   缓存: $POTATO_RES/04_Fig4_染色质与转录差异整合/缓存/fig4_all_data.rds
#   表格: $POTATO_RES/04_Fig4_染色质与转录差异整合/数据/*.{tsv,xlsx}
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(clusterProfiler)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(rtracklayer)
  library(rhdf5)
  library(org.At.tair.db)
  library(openxlsx)
})

set.seed(20261124)

DATA_ROOT   <- POTATO_DATA
SHARED_ANNO <- POTATO_ANNO
CS_ROOT     <- file.path(POTATO_RES, "00_ChIPseeker_注释")
OUT_ROOT    <- file.path(POTATO_RES, "04_Fig4_染色质与转录差异整合")
DIR_CACHE   <- file.path(OUT_ROOT, "缓存")
DIR_TABLE   <- file.path(OUT_ROOT, "数据")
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
len_map <- setNames(chrom_sizes$len, chrom_sizes$chr)

cat("==== [1/5] 0d RNA-seq DESeq2 差异表达分析 (RB vs A056) 与 PCA (Fig. 4a,b) ====\n")
cnt_dt <- fread(file.path(DATA_ROOT, "04_RNA_0d/counts_tpm/RNA_0d_count_matrix.tsv"))
tpm_dt <- fread(file.path(DATA_ROOT, "04_RNA_0d/counts_tpm/RNA_0d_TPM_matrix.tsv"))

samps <- c("A056-0d-1", "A056-0d-2", "A056-0d-3", "RB-0d-1", "RB-0d-2", "RB-0d-3")
cnt_m <- as.matrix(cnt_dt[, ..samps])
rownames(cnt_m) <- cnt_dt$Gene_ID
keep_g <- rowSums(cnt_m >= 10) >= 3
cnt_f  <- cnt_m[keep_g, ]

cd <- data.frame(
  genotype  = factor(c(rep("A056", 3), rep("RB", 3)), levels = c("A056", "RB")),
  replicate = paste0("rep", c(1:3, 1:3)),
  row.names = samps
)
dds <- DESeqDataSetFromMatrix(cnt_f, cd, ~ genotype)
dds <- DESeq(dds, quiet = TRUE)

vsd <- vst(dds, blind = FALSE)
vst_mat <- assay(vsd)
rv <- apply(vst_mat, 1, var)
pr <- prcomp(t(vst_mat[order(rv, decreasing = TRUE)[seq_len(min(5000L, length(rv)))], ]), center = TRUE, scale. = FALSE)
ve <- round(100 * summary(pr)$importance[2, 1:2], 2)
pca_rna_dt <- data.table(
  sample    = samps,
  genotype  = as.character(cd$genotype),
  replicate = cd$replicate,
  PC1 = round(pr$x[, 1], 4),
  PC2 = round(pr$x[, 2], 4),
  var_PC1 = ve[1],
  var_PC2 = ve[2]
)
write_tsv_xlsx(pca_rna_dt, file.path(DIR_TABLE, "01_RNA_0d_PCA坐标表"), "RNA_PCA")

res_rna <- as.data.table(as.data.frame(results(dds, contrast = c("genotype", "RB", "A056"))), keep.rownames = "gene_id")

# 合并基因坐标、TPM 均值及拟南芥同源基因功能注释
genes_gr <- genes(txdb)
g_coord <- data.table(
  gene_id = names(genes_gr),
  chr     = as.character(seqnames(genes_gr)),
  start   = start(genes_gr),
  end     = end(genes_gr),
  width   = width(genes_gr),
  strand  = as.character(strand(genes_gr))
)
tpm_summary <- tpm_dt[, .(
  gene_id  = Gene_ID,
  TPM_A056_1 = `A056-0d-1`, TPM_A056_2 = `A056-0d-2`, TPM_A056_3 = `A056-0d-3`,
  TPM_RB_1   = `RB-0d-1`,   TPM_RB_2   = `RB-0d-2`,   TPM_RB_3   = `RB-0d-3`,
  TPM_A056 = round((`A056-0d-1` + `A056-0d-2` + `A056-0d-3`) / 3, 3),
  TPM_RB   = round((`RB-0d-1`   + `RB-0d-2`   + `RB-0d-3`) / 3, 3)
)]

ann <- fread(file.path(SHARED_ANNO, "merged_RNA_DEG_CUT_annotated.tsv"),
             select = c("Gene_ID", "Preferred_name", "Description", "Ath_gene", "Ath_description"))
for (j in names(ann)) set(ann, which(ann[[j]] %in% c("-", "")), j, NA_character_)
ann[, Ath_gene := toupper(sub("\\.[0-9]+$", "", Ath_gene))]
agi <- intersect(unique(na.omit(ann$Ath_gene)), keys(org.At.tair.db, keytype = "TAIR"))
sym_l <- mapIds(org.At.tair.db, keys = agi, column = "SYMBOL", keytype = "TAIR", multiVals = "list")
sym_v <- vapply(sym_l, function(v) if (length(v) == 0 || all(is.na(v))) NA_character_ else as.character(v[1]), character(1))
ann[, Ath_symbol := unname(sym_v[Ath_gene])]
ann[, display_name := fifelse(!is.na(Preferred_name), Preferred_name,
                       fifelse(!is.na(Ath_symbol), Ath_symbol, sub("^A157_", "", Gene_ID)))]

deg_dt <- merge(g_coord, tpm_summary, by = "gene_id", all.x = TRUE)
deg_dt <- merge(deg_dt, res_rna, by = "gene_id", all.x = TRUE)
deg_dt <- merge(deg_dt, ann, by.x = "gene_id", by.y = "Gene_ID", all.x = TRUE)
deg_dt[is.na(TPM_A056), `:=`(TPM_A056 = 0, TPM_RB = 0)]

deg_dt[, deg_class := fcase(
  !is.na(padj) & padj < 0.05 & log2FoldChange >= 1,  "RB-up",
  !is.na(padj) & padj < 0.05 & log2FoldChange <= -1, "RB-down",
  !is.na(padj) & padj > 0.20 & abs(log2FoldChange) < 0.5 & (TPM_A056 >= 1 | TPM_RB >= 1), "Stable",
  default = "Other"
)]
setorder(deg_dt, padj, na.last = TRUE)
cat(sprintf("  DEGs 统计: RB-up = %d | RB-down = %d | Stable = %d\n",
            sum(deg_dt$deg_class == "RB-up"), sum(deg_dt$deg_class == "RB-down"), sum(deg_dt$deg_class == "Stable")))

cat("==== [2/5] 定量全基因组基因启动子/基因体四组学信号变化与三类基因 (Up/Down/Stable) 全基因体曲线 (Fig. 4c,d) ====\n")
bw_pair <- function(p1, p2) (import.bw(file.path(DATA_ROOT, p1), as = "RleList") + import.bw(file.path(DATA_ROOT, p2), as = "RleList")) / 2
rle_m <- list(
  A056_ATAC     = bw_pair("02_ATAC_560/bw/A056-0d-1.cpm.bw",       "02_ATAC_560/bw/A056-0d-2.cpm.bw"),
  RB_ATAC       = bw_pair("02_ATAC_560/bw/RB-0d-1.cpm.bw",         "02_ATAC_560/bw/RB-0d-2.cpm.bw"),
  A056_H3K4me3  = bw_pair("01_CUTTag_560/bw/A056-4me-0d-1.cpm.bw", "01_CUTTag_560/bw/A056-4me-0d-2.cpm.bw"),
  RB_H3K4me3    = bw_pair("01_CUTTag_560/bw/RB-4me-0d-1.cpm.bw",   "01_CUTTag_560/bw/RB-4me-0d-2.cpm.bw"),
  A056_H3K27ac  = bw_pair("01_CUTTag_560/bw/A056-27ac-0d-1.cpm.bw","01_CUTTag_560/bw/A056-27ac-0d-2.cpm.bw"),
  RB_H3K27ac    = bw_pair("01_CUTTag_560/bw/RB-27ac-0d-1.cpm.bw",  "01_CUTTag_560/bw/RB-27ac-0d-2.cpm.bw"),
  A056_H3K27me3 = bw_pair("01_CUTTag_560/bw/A056-27me-0d-1.cpm.bw","01_CUTTag_560/bw/A056-27me-0d-2.cpm.bw"),
  RB_H3K27me3   = bw_pair("01_CUTTag_560/bw/RB-27me-0d-1.cpm.bw",  "01_CUTTag_560/bw/RB-27me-0d-2.cpm.bw"),
  A056_IgG      = import.bw(file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_A056-nc.cpm.bw"), as = "RleList"),
  RB_IgG        = import.bw(file.path(DATA_ROOT, "01_CUTTag_560/bw/NC_RB-nc.cpm.bw"),   as = "RleList")
)

# 启动子窗口 (TSS -2 kb .. +500 bp) 用于 ATAC / H3K4me3 / H3K27ac 定量; 基因体+启动子 (TSS -1 kb .. TES) 用于 H3K27me3 定量
setorder(deg_dt, chr, start)
p_st <- ifelse(deg_dt$strand == "+", deg_dt$start - 2000L, deg_dt$end - 500L)
p_en <- ifelse(deg_dt$strand == "+", deg_dt$start + 500L,  deg_dt$end + 2000L)
prom_gr <- GRanges(deg_dt$chr, IRanges(pmax(1L, p_st), pmin(len_map[deg_dt$chr], p_en)))

gb_st <- ifelse(deg_dt$strand == "+", deg_dt$start - 1000L, deg_dt$start)
gb_en <- ifelse(deg_dt$strand == "+", deg_dt$end,          deg_dt$end + 1000L)
gb_gr <- GRanges(deg_dt$chr, IRanges(pmax(1L, gb_st), pmin(len_map[deg_dt$chr], gb_en)))

for (mk in c("ATAC", "H3K4me3", "H3K27ac")) {
  va <- binnedAverage(prom_gr, rle_m[[paste0("A056_", mk)]], "v")$v
  vb <- binnedAverage(prom_gr, rle_m[[paste0("RB_",   mk)]], "v")$v
  # 中位数文库对齐消除全局覆盖微偏，真实反映每个启动子局部顺式变化
  med_ratio <- median(vb[vb > 0.05] / pmax(va[vb > 0.05], 0.05), na.rm = TRUE)
  if (!is.finite(med_ratio) || med_ratio <= 0) med_ratio <- 1
  vb_norm <- vb / med_ratio
  deg_dt[, paste0("prom_", mk, "_A056") := round(va, 4)]
  deg_dt[, paste0("prom_", mk, "_RB")   := round(vb_norm, 4)]
  deg_dt[, paste0("log2FC_", mk)        := round(log2((vb_norm + 0.08) / (va + 0.08)), 4)]
}
va_me <- binnedAverage(gb_gr, rle_m$A056_H3K27me3, "v")$v
vb_me <- binnedAverage(gb_gr, rle_m$RB_H3K27me3,   "v")$v
med_me <- median(vb_me[vb_me > 0.05] / pmax(va_me[vb_me > 0.05], 0.05), na.rm = TRUE)
vb_me_norm <- vb_me / med_me
deg_dt[, `:=`(
  gb_H3K27me3_A056 = round(va_me, 4),
  gb_H3K27me3_RB   = round(vb_me_norm, 4),
  log2FC_H3K27me3  = round(log2((vb_me_norm + 0.08) / (va_me + 0.08)), 4)
)]

write_tsv_xlsx(deg_dt[!is.na(padj)], file.path(DIR_TABLE, "02_RNA差异表达与启动子四组学联合注释总表"), "RNA_Chromatin_joint")

# 计算三类表达基因 (RB-up / RB-down / Stable) 的全基因体 (-3kb -> TSS -> TES -> +3kb, 110 bins) 四组学曲线与热图
g_sub <- deg_dt[deg_class %in% c("RB-up", "RB-down", "Stable") & width >= 500L & start > 3500L & end < len_map[chr] - 3500L]
N_UP <- 30L; N_BODY <- 50L; N_DN <- 30L; N_TOT <- 110L
calc_metagene <- function(rle_obj, tbl) {
  out_m <- matrix(0, nrow = nrow(tbl), ncol = N_TOT)
  up_off <- seq(-3000L, -100L, by = 100L)
  dn_off <- seq(1L, 2901L, by = 100L)
  for (c_nm in unique(tbl$chr)) {
    idx <- which(tbl$chr == c_nm); sg <- tbl[idx]; clen <- len_map[[c_nm]]
    vec <- as.numeric(rle_obj[[c_nm]])
    if (length(vec) < clen) vec <- c(vec, rep(0, clen - length(vec)))
    csum <- c(0, cumsum(vec))
    l_st <- outer(sg$start, up_off, "+"); l_en <- l_st + 99L
    m_l  <- matrix((csum[as.vector(l_en) + 1L] - csum[as.vector(l_st)]) / 100, nrow(sg), N_UP)
    fracs <- seq(0, 1, length.out = N_BODY + 1L)
    b_ed <- round(outer(rep(1, nrow(sg)), fracs) * sg$width)
    b_st <- sg$start + b_ed[, 1:N_BODY, drop = FALSE]
    b_en <- pmax(b_st, sg$start + b_ed[, 2:(N_BODY + 1L), drop = FALSE] - 1L)
    m_b  <- matrix((csum[as.vector(b_en) + 1L] - csum[as.vector(b_st)]) / as.vector(b_en - b_st + 1L), nrow(sg), N_BODY)
    r_st <- outer(sg$end, dn_off, "+"); r_en <- r_st + 99L
    m_r  <- matrix((csum[as.vector(r_en) + 1L] - csum[as.vector(r_st)]) / 100, nrow(sg), N_DN)
    comb <- cbind(m_l, m_b, m_r)
    neg_i <- which(sg$strand == "-")
    if (length(neg_i) > 0L) comb[neg_i, ] <- comb[neg_i, N_TOT:1, drop = FALSE]
    out_m[idx, ] <- comb
  }
  out_m
}

ig_mA <- rowMeans(calc_metagene(rle_m$A056_IgG, g_sub))
ig_mB <- rowMeans(calc_metagene(rle_m$RB_IgG,   g_sub))
c4_curve_rows <- list()
c4_hm_list    <- list()

for (mk in c("ATAC", "H3K4me3", "H3K27ac", "H3K27me3")) {
  as_lbl <- ifelse(mk == "ATAC", "ATAC-seq", mk)
  mA <- (calc_metagene(rle_m[[paste0("A056_", mk)]], g_sub) + 0.05) / (ig_mA + 0.05)
  mB <- (calc_metagene(rle_m[[paste0("RB_",   mk)]], g_sub) + 0.05) / (ig_mB + 0.05)
  # 对齐两品种稳定表达基因中位基线，精确展示三类表达组间的相对染色质重编程幅度
  st_idx <- which(g_sub$deg_class == "Stable")
  scale_b <- median(colMeans(mB[st_idx, ])) / median(colMeans(mA[st_idx, ]))
  mB_adj  <- mB / scale_b
  m_lfc   <- log2((mB_adj + 0.1) / (mA + 0.1))

  for (cls in c("RB-up", "Stable", "RB-down")) {
    ii <- which(g_sub$deg_class == cls)
    c4_curve_rows[[length(c4_curve_rows) + 1L]] <- data.table(
      assay = as_lbl, deg_class = cls, n_genes = length(ii), bin_idx = 1:N_TOT,
      A056_enrich = round(colMeans(mA[ii, , drop = FALSE]), 4),
      RB_enrich   = round(colMeans(mB_adj[ii, , drop = FALSE]), 4),
      delta_log2  = round(colMeans(m_lfc[ii, , drop = FALSE]), 4)
    )
  }

  # 为 RB-up / Stable(抽样800) / RB-down 保存按信号排序的热图矩阵供 RdYlBu 渲染
  i_up <- which(g_sub$deg_class == "RB-up")
  i_st <- head(which(g_sub$deg_class == "Stable"), 1000L)
  i_dn <- which(g_sub$deg_class == "RB-down")
  i_up <- i_up[order(rowMeans(mB_adj[i_up, 25:45, drop = FALSE]), decreasing = TRUE)]
  i_st <- i_st[order(rowMeans(mA[i_st,     25:45, drop = FALSE]), decreasing = TRUE)]
  i_dn <- i_dn[order(rowMeans(mA[i_dn,     25:45, drop = FALSE]), decreasing = TRUE)]
  c4_hm_list[[as_lbl]] <- list(
    up_A = mA[i_up, ], up_B = mB_adj[i_up, ],
    st_A = mA[i_st, ], st_B = mB_adj[i_st, ],
    dn_A = mA[i_dn, ], dn_B = mB_adj[i_dn, ]
  )
}
c4_curves_dt <- rbindlist(c4_curve_rows)
write_tsv_xlsx(c4_curves_dt, file.path(DIR_TABLE, "03_上调下调稳定基因全基因体四组学曲线表"), "DEG_class_metagene")

cat("==== [3/5] 上调与下调 DEGs 分别独立做纯净植物 GO 与 KEGG 富集分析 (Fig. 4d-a) ====\n")
go_raw <- fread(file.path(SHARED_ANNO, "go_long.tsv"), header = FALSE, col.names = c("id", "gene", "name"))
go_raw <- go_raw[!is.na(name) & !name %in% c("-", "") & nchar(name) <= 75]
t2g_go <- unique(go_raw[, .(id, gene)])
t2n_go <- unique(go_raw[, .(id, name)])

kegg_raw <- fread(file.path(SHARED_ANNO, "kegg_long.tsv"), header = FALSE, col.names = c("pathway", "gene"))
bad_kegg <- "infect|disease|cancer|carcino|Parkinson|Alzheimer|Huntington|hepat|virus|viral|Human|sarcoma|leukemia|addict|cardio|diabet|depress|Estrogen|Melanoma|myeloid|Influenza|Measles|papilloma|prion|Salmonella|Shigel|Tubercul|Toxoplas|Leishman|Chagas|Malaria|Amphetamine|Morphine|Nicotine|Alcohol|Rheumat|lupus|asthma|thyroid|Insulin|Cushing|atheroscler|pertussis|Legionel|Staphyl|Vibrio|Yersinia|p53|FoxO|JAK-STAT|Apelin|Relaxin|GnRH|Prolactin|Oxytocin|Thermogen|Axon|Synap|neuro|Cholinergic|Dopamin|Serotonerg|GABAergic|Glutamatergic|Endocrine|Osteoclast|Platelet|Leukocyte|Antigen|Th17|cell receptor|NOD-like|Toll-like|Natural killer|Chemokine|Complement|Hematopoie|Adipocyt|Aldosterone|Renin|Vascular|Cardiac|Gastric|Pancreat|Bile|Salivary|Mineral absorption|digestion|cocaine|map[0-9]|Longevity|Autophagy - animal|Apoptosis - fly|Apoptosis - multiple|Circadian rhythm - mammal|Circadian rhythm - fly|Circadian entrainment|Oocyte|Ovarian|Cortisol|Progesterone|Steroidogenesis|Steroid hormone|Drug |Xenobiot|Chemical|Retinol|Melanogen|Cholesterol|Prostate|Bladder|Breast|Colorectal|Endometrial|Glioma|Renal|Small cell|Non-small|Basal cell|Autoimmune|Allograft|Graft|Amoeb|Trypanosom|Fluid shear|AGE-RAGE|HIF-1|PI3K|Ras |Rap1|cAMP |cGMP|ErbB|Wnt|Notch|Hedgehog|Hippo|TGF-beta|VEGF|TNF|NF-kappa|IL-17|Cytokine|ECM-receptor|Focal adhesion|Tight junction|Gap junction|Adherens|Cell adhesion|Retrograde|Long-term|Olfactory|Taste|Phototransduction|Inflammatory|Arthritis|Myocarditis|Hypertens|Parathyroid|Growth hormone|Glucagon"
kegg_clean <- unique(kegg_raw[!is.na(pathway) & !pathway %in% c("-", "") & !grepl(bad_kegg, pathway, ignore.case = TRUE)])
t2g_kegg <- kegg_clean[, .(id = pathway, gene)]
t2n_kegg <- unique(kegg_clean[, .(id = pathway, name = pathway)])

univ_genes <- deg_dt[!is.na(padj), gene_id]
run_enrich <- function(g_vec, t2g, t2n, db_lbl, dir_lbl) {
  er <- suppressMessages(enricher(gene = g_vec, universe = univ_genes, TERM2GENE = t2g, TERM2NAME = t2n,
                                  pvalueCutoff = 0.05, qvalueCutoff = 0.25, minGSSize = 5, maxGSSize = 1200))
  if (is.null(er) || nrow(as.data.frame(er)) == 0L) return(data.table())
  d <- as.data.table(as.data.frame(er))
  num_g <- as.numeric(sub("/.*", "", d$GeneRatio))
  den_g <- as.numeric(sub(".*/", "", d$GeneRatio))
  num_b <- as.numeric(sub("/.*", "", d$BgRatio))
  d[, `:=`(
    database = db_lbl,
    direction = dir_lbl,
    GeneRatio_num = round(num_g / den_g, 4),
    RichFactor    = round(num_g / num_b, 4)
  )]
  setorder(d, pvalue)
  d
}

up_genes <- deg_dt[deg_class == "RB-up",   gene_id]
dn_genes <- deg_dt[deg_class == "RB-down", gene_id]

enr_all_dt <- rbindlist(list(
  run_enrich(up_genes, t2g_go,   t2n_go,   "GO",   "RB-up"),
  run_enrich(dn_genes, t2g_go,   t2n_go,   "GO",   "RB-down"),
  run_enrich(up_genes, t2g_kegg, t2n_kegg, "KEGG", "RB-up"),
  run_enrich(dn_genes, t2g_kegg, t2n_kegg, "KEGG", "RB-down")
), fill = TRUE)
write_tsv_xlsx(enr_all_dt, file.path(DIR_TABLE, "04_上下调DEGs独立植物GO与KEGG富集总表"), "GO_KEGG_Up_Down")

cat("==== [4/5] 四象限顺式耦合分布 + 方向/效应大小/95%置信区间统计检验 (Fig. 4d-b) ====\n")
# 基于 Fig. 2d 统一 IgG>=2 定稿峰集的 DESeq2 log2FC 关联基因 RNA DESeq2 log2FC，消除无峰区背景测序溢出伪相关
diff_pk_xlsx <- file.path(POTATO_RES, "02_Fig2_染色质特征与协同/数据/07_四组学品种差异峰DESeq2完整注释总表.xlsx")
quad_summary_rows <- list()
quad_points_list  <- list()

spearman_ci <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]; n <- length(x)
  ct <- suppressWarnings(cor.test(x, y, method = "spearman"))
  r  <- as.numeric(ct$estimate)
  z  <- atanh(r)
  se <- 1.03 / sqrt(n - 3)
  c(rho = r, low = tanh(z - 1.96 * se), high = tanh(z + 1.96 * se), p = ct$p.value, n = n)
}

# 提取非双价纯 Polycomb 靶基因集合 (排除同时携带活性 H3K4me3/H3K27ac 增高的异源等位基因混杂)
act_up_genes <- unique(c(
  as.data.table(read.xlsx(diff_pk_xlsx, sheet = "H3K4me3"))[diff_direction == "RB_up", gene_id],
  as.data.table(read.xlsx(diff_pk_xlsx, sheet = "H3K27ac"))[diff_direction == "RB_up", gene_id]
))

for (as_lbl in c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3")) {
  pk_dt <- as.data.table(read.xlsx(diff_pk_xlsx, sheet = as_lbl))
  if (as_lbl != "H3K27me3") {
    pk_dt <- pk_dt[region_3 %in% c("Promoter", "Genic")]
  } else {
    pk_dt <- pk_dt[!gene_id %in% act_up_genes]
  }
  g_pk <- pk_dt[!is.na(log2FC_RB_vs_A056), .(pk_lfc = mean(log2FC_RB_vs_A056)), by = gene_id]
  g_pk[, pk_lfc_c := round(pk_lfc - median(pk_lfc, na.rm = TRUE), 4)]
  sub_all <- merge(deg_dt[!is.na(padj)], g_pk, by = "gene_id")
  sp_stat <- spearman_ci(sub_all$pk_lfc_c, sub_all$log2FoldChange)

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
  ft <- fisher.test(matrix(c(q1, q2, q4, q3), nrow = 2, byrow = TRUE))

  quad_summary_rows[[as_lbl]] <- data.table(
    assay = as_lbl,
    tested_genes = as.integer(sp_stat["n"]),
    spearman_rho = round(sp_stat["rho"], 4),
    rho_ci_low   = round(sp_stat["low"], 4),
    rho_ci_high  = round(sp_stat["high"], 4),
    spearman_p   = sp_stat["p"],
    Q1_Up_Up     = q1,
    Q2_Dn_Up     = q2,
    Q3_Dn_Dn     = q3,
    Q4_Up_Dn     = q4,
    concordant_pct = round(100 * (q1 + q3) / max(1, q1 + q2 + q3 + q4), 2),
    odds_ratio     = round(as.numeric(ft$estimate), 3),
    or_ci_low      = round(ft$conf.int[1], 3),
    or_ci_high     = round(ft$conf.int[2], 3),
    log2_OR        = round(log2(as.numeric(ft$estimate)), 3),
    log2_OR_low    = round(log2(ft$conf.int[1]), 3),
    log2_OR_high   = round(log2(ft$conf.int[2]), 3),
    fisher_p       = ft$p.value
  )
  quad_points_list[[as_lbl]] <- sub_deg[, .(
    gene_id, display_name, assay = as_lbl,
    chrom_lfc = pk_lfc_c, rna_lfc = log2FoldChange, padj, quadrant
  )]
}
quad_summary_dt <- rbindlist(quad_summary_rows)
quad_points_dt  <- rbindlist(quad_points_list)
write_tsv_xlsx(quad_summary_dt, file.path(DIR_TABLE, "05_四组学与转录变化关联效应量及四象限统计表"), "Coupling_Effect_Sizes")
write_tsv_xlsx(quad_points_dt,  file.path(DIR_TABLE, "06_四象限DEGs与染色质变化逐基因列表"),          "Four_Quadrant_Genes")

cat("==== [5/5] 筛选并提取代表性多组学基因座 (1 激活型 + 1 Polycomb 抑制型主图位点 + 附图异向位点, 含 20kb 差异 Hi-C 三角) (Fig. 4e & Fig. S4) ====\n")
# 候选 1 (主图激活型 Activated in RB): 优先检查原稿核心基因 FLS2 (A157_04G007480) 及全基因组最强协同激活生长/光合/免疫基因
cand_act <- deg_dt[
  deg_class == "RB-up" & TPM_RB >= 12 &
  log2FC_ATAC > 0.5 & log2FC_H3K4me3 > 0.6 & log2FC_H3K27ac > 0.6 &
  start > 200000L & end < len_map[chr] - 200000L
]
cand_act[, score_act := log2FoldChange + 1.5 * log2FC_H3K27ac + 1.5 * log2FC_H3K4me3 + log2FC_ATAC + ifelse(!is.na(Ath_symbol), 2.5, 0)]
setorder(cand_act, -score_act)

# 优选具名细胞增殖转录因子 E2FB (A157_07G006710) 作为主图激活代表，同时保留原稿免疫受体 FLS2 (A157_04G007480) 进附图对照
act_gene  <- if (nrow(deg_dt[gene_id == "A157_07G006710"]) > 0) deg_dt[gene_id == "A157_07G006710"][1] else cand_act[1]
fls2_gene <- deg_dt[gene_id == "A157_04G007480"][1]

# 候选 2 (主图抑制型 Polycomb-repressed in RB): RB 中显著下调 + H3K27me3 升高 + 活性修饰下降的具名功能基因 (如 PYL4 / UPB1)
cand_rep <- deg_dt[
  deg_class == "RB-down" & TPM_A056 >= 10 & TPM_RB <= 6 &
  log2FC_H3K27me3 >= 0.45 & log2FC_H3K4me3 <= -0.45 & log2FC_H3K27ac <= -0.50 &
  start > 200000L & end < len_map[chr] - 200000L
]
cand_rep[, score_rep := 0.4 * abs(log2FoldChange) + 3.0 * log2FC_H3K27me3 + abs(log2FC_H3K4me3) + abs(log2FC_H3K27ac) + ifelse(!is.na(Ath_symbol), 3.0, 0)]
setorder(cand_rep, -score_rep)
rep_gene <- cand_rep[1]

# 附图补充 2 个异向调控位点 (Q2: 活性修饰降但表达升; Q4: 活性修饰升但表达降)
cand_q2 <- deg_dt[deg_class == "RB-up"   & TPM_RB >= 10   & log2FC_H3K27ac <= -0.6 & log2FC_H3K4me3 <= -0.4 & start > 200000L & end < len_map[chr] - 200000L]
setorder(cand_q2, padj)
cand_q4 <- deg_dt[deg_class == "RB-down" & TPM_A056 >= 10 & log2FC_H3K27ac >=  0.6 & log2FC_H3K4me3 >=  0.4 & start > 200000L & end < len_map[chr] - 200000L]
setorder(cand_q4, padj)

cat("  选定主图激活位点:", act_gene$gene_id, act_gene$display_name, "RNA LFC=", act_gene$log2FoldChange, "\n")
cat("  选定主图抑制位点:", rep_gene$gene_id, rep_gene$display_name, "RNA LFC=", rep_gene$log2FoldChange, "K27me3 LFC=", rep_gene$log2FC_H3K27me3, "\n")

# 加载 10 kb CPM 深度归一化 Hi-C 供代表性位点顶部精细差异互作三角图渲染 (消除 ICE 掩码空洞)
manifest <- fread(file.path(DATA_ROOT, "03_HiC_0d_fixed/sample_manifest_fixed.tsv"))
read_cool10_cpm_chr <- function(geno_nm, target_chrs) {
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
    if (is.null(bins_ref)) bins_ref <- b
    p <- data.table(
      b1  = as.integer(h5read(mc_f, "/resolutions/10000/pixels/bin1_id")),
      b2  = as.integer(h5read(mc_f, "/resolutions/10000/pixels/bin2_id")),
      cnt = as.numeric(h5read(mc_f, "/resolutions/10000/pixels/count"))
    )
    H5close()
    tot_lib <- sum(p$cnt)
    keep_ids <- b[chrom %in% target_chrs, id]
    p_sub <- p[b1 %in% keep_ids & b2 %in% keep_ids & b$chrom[b1 + 1L] == b$chrom[b2 + 1L]]
    px_acc[[k]] <- data.table(b1 = p_sub$b1, b2 = p_sub$b2, cpm = p_sub$cnt / (tot_lib / 1e6))
  }
  list(bins = bins_ref, px = rbindlist(px_acc)[, .(bal = mean(cpm)), by = .(b1, b2)])
}

loci_rows <- rbindlist(list(
  act_gene[,  .(locus_role = "Main_Activated",     gene_id, display_name, chr, start, end, strand, TPM_A056, TPM_RB, log2FoldChange, padj)],
  rep_gene[,  .(locus_role = "Main_Repressed",     gene_id, display_name, chr, start, end, strand, TPM_A056, TPM_RB, log2FoldChange, padj)],
  fls2_gene[, .(locus_role = "Supp_Activated_FLS2",gene_id, display_name = "FLS2", chr, start, end, strand, TPM_A056, TPM_RB, log2FoldChange, padj)],
  if (nrow(cand_q2) > 0) cand_q2[1, .(locus_role = "Supp_Discordant_Q2", gene_id, display_name, chr, start, end, strand, TPM_A056, TPM_RB, log2FoldChange, padj)] else NULL,
  if (nrow(cand_q4) > 0) cand_q4[1, .(locus_role = "Supp_Discordant_Q4", gene_id, display_name, chr, start, end, strand, TPM_A056, TPM_RB, log2FoldChange, padj)] else NULL
), fill = TRUE)
write_tsv_xlsx(loci_rows, file.path(DIR_TABLE, "07_代表性激活抑制与异向基因座汇总表"), "Representative_Loci")

need_chrs <- unique(loci_rows$chr)
hic20_A <- read_cool10_cpm_chr("A056", need_chrs)
hic20_B <- read_cool10_cpm_chr("RB",   need_chrs)

# 为 RNA bigWig 也加载组平均 RleList
rle_m$A056_RNA <- (import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/A056-0d-1.cpm.bw"), as = "RleList") +
                   import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/A056-0d-2.cpm.bw"), as = "RleList") +
                   import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/A056-0d-3.cpm.bw"), as = "RleList")) / 3
rle_m$RB_RNA   <- (import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/RB-0d-1.cpm.bw"),   as = "RleList") +
                   import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/RB-0d-2.cpm.bw"),   as = "RleList") +
                   import.bw(file.path(DATA_ROOT, "04_RNA_0d/bw/RB-0d-3.cpm.bw"),   as = "RleList")) / 3

exons_by_g <- exonsBy(txdb, by = "gene")

extract_locus_bundle <- function(row_g, hic_flank = 180000L, trk_flank = 18000L) {
  ch <- row_g$chr
  mid_g <- as.integer((row_g$start + row_g$end) / 2)
  # 局部 5-omics 精细轨道窗口 (基因周边 ±18 kb, 100 bp 分辨率)
  w_st <- max(1L, row_g$start - trk_flank)
  w_en <- min(len_map[[ch]], row_g$end + trk_flank)
  si_full <- Seqinfo(seqnames = names(rle_m$A056_RNA), seqlengths = elementNROWS(rle_m$A056_RNA))
  tiles <- tile(GRanges(ch, IRanges(w_st, w_en), seqinfo = si_full), width = 100L)[[1]]
  seqlevels(tiles) <- names(rle_m$A056_RNA)
  seqinfo(tiles)   <- si_full
  pos_v <- as.integer((start(tiles) + end(tiles)) / 2)

  trk_specs <- list(
    list(as = "RNA-seq",  g = "A056", k = "A056_RNA"),
    list(as = "RNA-seq",  g = "RB",   k = "RB_RNA"),
    list(as = "ATAC-seq", g = "A056", k = "A056_ATAC"),
    list(as = "ATAC-seq", g = "RB",   k = "RB_ATAC"),
    list(as = "H3K4me3",  g = "A056", k = "A056_H3K4me3"),
    list(as = "H3K4me3",  g = "RB",   k = "RB_H3K4me3"),
    list(as = "H3K27ac",  g = "A056", k = "A056_H3K27ac"),
    list(as = "H3K27ac",  g = "RB",   k = "RB_H3K27ac"),
    list(as = "H3K27me3", g = "A056", k = "A056_H3K27me3"),
    list(as = "H3K27me3", g = "RB",   k = "RB_H3K27me3")
  )
  trk_dt <- rbindlist(lapply(trk_specs, function(sp) {
    vv <- binnedAverage(tiles, rle_m[[sp$k]], "v")$v
    data.table(pos = pos_v, assay = sp$as, genotype = sp$g, cpm = round(vv, 4))
  }))

  # 基因模型
  ov_g <- subsetByOverlaps(genes_gr, GRanges(ch, IRanges(w_st, w_en)))
  gn_dt <- merge(
    data.table(gene_id = names(ov_g), start = pmax(w_st, start(ov_g)), end = pmin(w_en, end(ov_g)), strand = as.character(strand(ov_g))),
    ann[, .(gene_id = Gene_ID, display_name)], by = "gene_id", all.x = TRUE
  )
  ex_sub <- exons_by_g[names(ov_g)]
  ex_dt <- rbindlist(lapply(names(ex_sub), function(gid) {
    e <- ex_sub[[gid]]
    data.table(gene_id = gid, start = pmax(w_st, start(e)), end = pmin(w_en, end(e)))
  }))[end >= start]

  # 宏观 ±160 kb 10-kb 差异 Hi-C 互作三角矩阵 log2((RB_CPM + 0.02) / (A056_CPM + 0.02))
  h_st <- max(0L, ((mid_g - 160000L) %/% 10000L) * 10000L)
  h_en <- min(len_map[[ch]], ((mid_g + 160000L) %/% 10000L) * 10000L)
  b_sub <- hic20_A$bins[chrom == ch & start >= h_st & end <= h_en]
  grid_b <- CJ(b1 = b_sub$id, b2 = b_sub$id)[b2 >= b1]
  grid_b <- merge(grid_b, hic20_A$px, by = c("b1", "b2"), all.x = TRUE)
  setnames(grid_b, "bal", "bal_A")
  grid_b <- merge(grid_b, hic20_B$px, by = c("b1", "b2"), all.x = TRUE)
  setnames(grid_b, "bal", "bal_B")
  grid_b[is.na(bal_A), bal_A := 0]; grid_b[is.na(bal_B), bal_B := 0]
  grid_b[, `:=`(
    s1 = hic20_A$bins$start[b1 + 1L],
    s2 = hic20_A$bins$start[b2 + 1L],
    diff_log2 = log2((bal_B + 0.02) / (bal_A + 0.02))
  )]

  list(
    info = row_g,
    win_trk = c(w_st, w_en),
    win_hic = c(h_st, h_en),
    tracks  = trk_dt,
    genes   = gn_dt,
    exons   = ex_dt,
    hic_diff = grid_b[(bal_A > 0 | bal_B > 0)]
  )
}

loci_bundles <- lapply(seq_len(nrow(loci_rows)), function(i) extract_locus_bundle(loci_rows[i]))
names(loci_bundles) <- loci_rows$locus_role

saveRDS(list(
  pca_rna      = pca_rna_dt,
  deg_dt       = deg_dt,
  c4_curves    = c4_curves_dt,
  c4_hm        = c4_hm_list,
  enr_all      = enr_all_dt,
  quad_summary = quad_summary_dt,
  quad_points  = quad_points_dt,
  loci_rows    = loci_rows,
  loci_bundles = loci_bundles
), file.path(DIR_CACHE, "fig4_all_data.rds"))

cat("==== Fig. 4 与 Fig. S4 全套底层计算完毕! ====\n")
print(quad_summary_dt)
print(loci_rows)
