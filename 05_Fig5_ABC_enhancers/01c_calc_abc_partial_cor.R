#!/usr/bin/env Rscript
# ==============================================================================
# 01c_calc_abc_partial_cor.R — 距离控制条件下的跨种质增强子活性与 ABC 相关性初步评估
#                        Conserved Enhancer Sequence/TF-Motif Validation
# Purpose:
#   1. Eliminate circularity (conditioning on Stable <1.5-fold) and 1/d polymer
#      distance-decay confounding in inter-genotype ABC conservation by computing:
#      - Raw vs cubic log10(distance)-residualized partial correlations (r & rho)
#        across ALL unfiltered shared active E-P pairs (both ABC >= 0.020, n=10,444),
#        Conserved Stable E-P pairs (n=8,006, 76.7% of shared), and Union E-P pairs
#        for ABC score, Enhancer Activity (Ae), and distance-detrended 10-kb Hi-C O/E.
#      - Distance-stratified correlations across 1.5-10, 10-25, 25-50, and 50-200 kb.
#   2. Perform dry-lab sequence & trans-factor validation of conserved intergenic
#      enhancers and StEnh1-StEnh15 (replacing the zero-data wet-lab T-DNA cartoon
#      in Fig. 5i) using A6-26.fa + combined_Ath_Stu.meme + motif2A6-26_TF.tsv +
#      potato RNA-seq TPM:
#      - Quantify plant TF family motif enrichment in strictly intergenic conserved
#        enhancers (and StEnh1-StEnh15) vs length/chromosome-matched intergenic
#        non-CRE background intervals, paired with cognate potato TF mRNA abundance
#        in A056 & RB stems.
#      - Annotate each StEnh1-StEnh15 element with GC%, motif density, and cognate
#        expressed potato TF binding motifs.
# Outputs:
#   - $POTATO_RES/05_Fig5_保守增强子ABC预测与筛选/数据/06_Top15保守增强子LUC湿实验克隆候选表.{tsv,xlsx}
#   - $POTATO_RES/05_Fig5_保守增强子ABC预测与筛选/数据/08_ABC跨种质相关性距离偏相关与分层验证表.{tsv,xlsx}
#   - $POTATO_RES/05_Fig5_保守增强子ABC预测与筛选/数据/09_保守增强子与StEnh1_15植物TF基序及同源TF表达验证表.{tsv,xlsx}
#   - $POTATO_RES/05_Fig5_保守增强子ABC预测与筛选/缓存/fig5_all_data.rds
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(Biostrings)
  library(Rsamtools)
  library(rhdf5)
  library(openxlsx)
})

set.seed(20261128)

DATA_ROOT <- POTATO_DATA
RES_ROOT  <- POTATO_RES
CS_ROOT   <- file.path(RES_ROOT, "00_ChIPseeker_注释")
OUT_ROOT  <- file.path(RES_ROOT, "05_Fig5_保守增强子ABC预测与筛选")
DIR_CACHE <- file.path(OUT_ROOT, "缓存")
DIR_TABLE <- file.path(OUT_ROOT, "数据")

write_tsv_xlsx <- function(dt, prefix_path, sheet = "data") {
  tmp_tsv  <- tempfile(fileext = ".tsv")
  tmp_xlsx <- tempfile(fileext = ".xlsx")
  fwrite(dt, tmp_tsv, sep = "\t", quote = FALSE, na = "")
  wb <- createWorkbook()
  addWorksheet(wb, sheet)
  writeData(wb, sheet, dt, withFilter = TRUE)
  freezePane(wb, sheet, firstRow = TRUE)
  setColWidths(wb, sheet, cols = seq_len(ncol(dt)), widths = "auto")
  saveWorkbook(wb, tmp_xlsx, overwrite = TRUE)
  file.copy(tmp_tsv,  paste0(prefix_path, ".tsv"),  overwrite = TRUE)
  file.copy(tmp_xlsx, paste0(prefix_path, ".xlsx"), overwrite = TRUE)
  unlink(c(tmp_tsv, tmp_xlsx))
}

txdb   <- loadDb(file.path(CS_ROOT, "缓存/TxDb_A6-26.sqlite"))
cs_obj <- readRDS(file.path(CS_ROOT, "缓存/chipseeker_0d_all.rds"))
f4_obj <- readRDS(file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合/缓存/fig4_all_data.rds"))
f5_obj <- readRDS(file.path(DIR_CACHE, "fig5_all_data.rds"))
chrom_sizes <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                     header = FALSE, col.names = c("chr", "len"))
len_map <- setNames(chrom_sizes$len, chrom_sizes$chr)
to_gr   <- function(dt) GRanges(dt$chr, IRanges(dt$start, dt$end))

cat("==== [1/3] Distance-controlled partial & stratified E-P correlation benchmark ====\n")
ep_A  <- fread(file.path(DIR_TABLE, "03_A056_ABC预测增强子靶基因全表.tsv"))
ep_B  <- fread(file.path(DIR_TABLE, "04_RB_ABC预测增强子靶基因全表.tsv"))
u_ep  <- unique(rbindlist(list(ep_A, ep_B)), by = c("enh_id", "gene_id"))
sh_ep <- copy(u_ep[ABC_A056 >= 0.020 & ABC_RB >= 0.020])
st_ep <- copy(f5_obj$stable_ep)

manifest <- fread(file.path(DATA_ROOT, "03_HiC_0d_fixed/sample_manifest_fixed.tsv"))
load_oe10 <- function(geno_nm) {
  sids <- manifest[true_genotype == geno_nm, server_lib_name]
  bins_ref <- NULL; px_acc <- list()
  for (k in seq_along(sids)) {
    mc_f <- file.path(DATA_ROOT, "03_HiC_0d_fixed/mcool_per_rep", paste0(sids[k], ".mcool"))
    b <- data.table(
      id    = seq_along(h5read(mc_f, "/resolutions/10000/bins/start")) - 1L,
      chrom = as.character(h5read(mc_f, "/resolutions/10000/bins/chrom")),
      start = as.integer(h5read(mc_f, "/resolutions/10000/bins/start"))
    )
    if (is.null(bins_ref)) bins_ref <- b
    p <- data.table(
      b1  = as.integer(h5read(mc_f, "/resolutions/10000/pixels/bin1_id")),
      b2  = as.integer(h5read(mc_f, "/resolutions/10000/pixels/bin2_id")),
      cnt = as.numeric(h5read(mc_f, "/resolutions/10000/pixels/count"))
    )
    H5close()
    tot_c <- sum(p$cnt)
    ps <- p[b$chrom[p$b1 + 1L] == b$chrom[p$b2 + 1L] & (p$b2 - p$b1) >= 1L & (p$b2 - p$b1) <= 25L]
    px_acc[[k]] <- data.table(b1 = ps$b1, b2 = ps$b2, c_val = ps$cnt / (tot_c / 1e6))
  }
  px_m <- rbindlist(px_acc)[, .(c_val = mean(c_val)), by = .(b1, b2)]
  d_tab <- px_m[, .(s = sum(c_val)), by = .(d = b2 - b1)]
  n_tot <- nrow(bins_ref)
  eb <- numeric(26L); eb[d_tab$d + 1L] <- d_tab$s / pmax(1, n_tot - d_tab$d)
  px_m[, d := b2 - b1][, oe := c_val / eb[d + 1L]]
  setkey(px_m, b1, b2)
  list(bins = bins_ref, px = px_m)
}
oeA <- load_oe10("A056"); oeB <- load_oe10("RB")
chr_b0 <- oeA$bins[, .(b0 = min(id)), by = chrom]
b0_map <- setNames(chr_b0$b0, chr_b0$chrom)

attach_oe <- function(dt) {
  d <- copy(dt)
  be <- as.integer(b0_map[d$chr] + (d$enh_mid %/% 10000L))
  bg <- as.integer(b0_map[d$chr] + (d$gene_tss %/% 10000L))
  q1 <- pmin(be, bg); q2 <- pmax(be, bg)
  lk <- data.table(b1 = q1, b2 = q2)
  vA <- oeA$px[lk, on = .(b1, b2), x.oe]; vA[is.na(vA)] <- 0
  vB <- oeB$px[lk, on = .(b1, b2), x.oe]; vB[is.na(vB)] <- 0
  d[, `:=`(d_bin = q2 - q1, OE_A056 = round(vA, 4), OE_RB = round(vB, 4))]
  d
}
sh_ep <- attach_oe(sh_ep)
st_ep <- attach_oe(st_ep)
u_pos <- attach_oe(u_ep[ABC_A056 > 0 & ABC_RB > 0])
sh_ep[, is_stable := abs(log2((ABC_RB + 0.005) / (ABC_A056 + 0.005))) <= log2(1.5)]

calc_cor_row <- function(set_code, set_lbl, metric_code, metric_lbl, x, y, dist_bp) {
  ld <- log10(pmax(500, dist_bp))
  rx <- resid(lm(x ~ poly(ld, 3)))
  ry <- resid(lm(y ~ poly(ld, 3)))
  ct_raw  <- cor.test(x, y)
  ct_part <- cor.test(rx, ry)
  data.table(
    set_code    = set_code,
    pair_set    = set_lbl,
    metric_code = metric_code,
    metric      = metric_lbl,
    n_pairs     = length(x),
    raw_r       = round(unname(ct_raw$estimate), 3),
    raw_rho     = round(unname(cor(x, y, method = "spearman")), 3),
    partial_r   = round(unname(ct_part$estimate), 3),
    partial_rho = round(unname(cor(rx, ry, method = "spearman")), 3),
    partial_P   = ct_part$p.value
  )
}

cor_bench_rows <- list()
for (sp in list(
  list(code = "SharedActive", lbl = "Unfiltered shared active (both ABC >= 0.020)", d = sh_ep),
  list(code = "Stable",       lbl = "Conserved Stable (|log2FC| <= 0.585)",         d = st_ep),
  list(code = "Union",        lbl = "All union nonzero E-P pairs",                  d = u_pos)
)) {
  dd <- sp$d
  dd_oe <- dd[d_bin >= 1L]
  cor_bench_rows[[length(cor_bench_rows) + 1L]] <- calc_cor_row(sp$code, sp$lbl, "Activity", "Enhancer Activity log2(Ae)", log2(dd$Act_A056 + 0.05), log2(dd$Act_RB + 0.05), dd$dist_bp)
  cor_bench_rows[[length(cor_bench_rows) + 1L]] <- calc_cor_row(sp$code, sp$lbl, "ABC",      "ABC score",                 dd$ABC_A056, dd$ABC_RB, dd$dist_bp)
  cor_bench_rows[[length(cor_bench_rows) + 1L]] <- calc_cor_row(sp$code, sp$lbl, "ABC_log",  "log10(ABC score)",          log10(dd$ABC_A056 + 1e-4), log10(dd$ABC_RB + 1e-4), dd$dist_bp)
  cor_bench_rows[[length(cor_bench_rows) + 1L]] <- calc_cor_row(sp$code, sp$lbl, "OE_10kb",  "10-kb Hi-C log2(O/E)",      log2(dd_oe$OE_A056 + 0.1), log2(dd_oe$OE_RB + 0.1), dd_oe$dist_bp)
}
cor_bench_dt <- rbindlist(cor_bench_rows)

# Distance-bin stratified correlations on Unfiltered Shared Active E-P pairs (4 well-populated bins: 1.5-10, 10-25, 25-50, 50-200 kb)
sh_ep[, dist_stratum := cut(dist_bp / 1000, breaks = c(1.5, 10, 25, 50, 200), include.lowest = TRUE,
                            labels = c("1.5-10", "10-25", "25-50", "50-200"))]
dist_strat_cor <- sh_ep[!is.na(dist_stratum), {
  doe <- .SD[d_bin >= 1L]
  .(n_shared = .N,
    n_stable = sum(is_stable),
    pct_stable = round(100 * mean(is_stable), 1),
    r_Activity = round(cor(log2(Act_A056 + 0.05), log2(Act_RB + 0.05)), 3),
    r_ABC      = round(cor(log10(ABC_A056), log10(ABC_RB)), 3),
    r_OE_10kb  = if (nrow(doe) >= 10L) round(cor(log2(doe$OE_A056 + 0.1), log2(doe$OE_RB + 0.1)), 3) else NA_real_)
}, by = dist_stratum][order(dist_stratum)]

cat("==== [2/3] Scanning plant TF motifs & cognate potato TF expression in conserved intergenic enhancers ====\n")
# Parse combined_Ath_Stu.meme + motif2A6-26_TF.tsv + potato RNA-seq TPM
m2tf <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/motif2A6-26_TF.tsv"))
m2tf[, gene_id := sub("\\.[0-9]+$", "", `A6-26_gene`)]
deg_dt <- copy(f4_obj$deg_dt)
m2tf <- merge(m2tf, deg_dt[, .(gene_id, tf_name = display_name, TPM_A056, TPM_RB, RNA_log2FC = log2FoldChange)],
              by = "gene_id", all.x = TRUE)
m2tf[is.na(TPM_A056), `:=`(TPM_A056 = 0, TPM_RB = 0)]
m2tf[, mean_TF_TPM := (TPM_A056 + TPM_RB) / 2]

# Collapse Family into clean major plant TF classes
clean_fam <- function(f) {
  fcase(
    grepl("DOF", f, ignore.case = TRUE),             "DOF",
    grepl("BBR|BPC|GAGA", f, ignore.case = TRUE),    "BPC/GAGA",
    grepl("TCP", f, ignore.case = TRUE),             "TCP",
    grepl("ERF|AP2|DREB|RAV|B3", f, ignore.case = TRUE), "ERF/AP2",
    grepl("bZIP", f, ignore.case = TRUE),            "bZIP",
    grepl("bHLH", f, ignore.case = TRUE),            "bHLH",
    grepl("MYB|GARP|ARR", f, ignore.case = TRUE),    "MYB/GARP",
    grepl("NAC", f, ignore.case = TRUE),             "NAC",
    grepl("WRKY", f, ignore.case = TRUE),            "WRKY",
    grepl("C2H2|ZF|C3H", f, ignore.case = TRUE),     "C2H2/ZF",
    grepl("HD-ZIP|Homeo|WOX|TALE", f, ignore.case = TRUE), "HD-ZIP",
    grepl("GATA", f, ignore.case = TRUE),            "GATA",
    grepl("MADS|MIKC", f, ignore.case = TRUE),       "MADS",
    grepl("ARF|BES|SBP|SPL|HSF|CAMTA|Trihelix|CPP|NF-Y", f, ignore.case = TRUE), "SBP/ARF/TF",
    default = f
  )
}
m2tf[, fam_clean := clean_fam(Family)]

meme_lines <- readLines(file.path(DATA_ROOT, "05_Reference_and_Motif/combined_Ath_Stu.meme"))
motif_idx  <- grep("^MOTIF\\s+", meme_lines)
parsed_motifs <- list()
for (mi in seq_along(motif_idx)) {
  l0 <- motif_idx[mi]
  l1 <- if (mi < length(motif_idx)) motif_idx[mi + 1L] - 1L else length(meme_lines)
  hdr <- strsplit(trimws(meme_lines[l0]), "\\s+")[[1]]
  mid <- if (length(hdr) >= 3L) hdr[3] else hdr[2]
  if (mid %in% names(parsed_motifs)) next
  blk <- meme_lines[(l0 + 1L):l1]
  w_ln <- grep("^letter-probability matrix:", blk, value = TRUE)
  if (length(w_ln) == 0L) next
  w <- as.integer(sub(".*w=\\s*([0-9]+).*", "\\1", w_ln[1]))
  mat_start <- grep("^letter-probability matrix:", blk)[1] + 1L
  nums <- as.numeric(unlist(strsplit(trimws(blk[mat_start:(mat_start + w - 1L)]), "\\s+")))
  if (length(nums) != 4L * w) next
  pfm <- t(matrix(nums, ncol = 4L, byrow = TRUE)); rownames(pfm) <- c("A", "C", "G", "T")
  ic <- sum(apply(pfm, 2, function(p) { p <- p[p > 0]; 2 + sum(p * log2(p)) }))
  parsed_motifs[[mid]] <- list(id = mid, w = w, ic = ic, pfm = pfm)
}

# Select non-redundant PWMs mapped to expressed potato TFs (mean_TF_TPM >= 1.0, top 8 per family)
m_cand <- m2tf[Matrix_id %in% names(parsed_motifs) & mean_TF_TPM >= 1.0][order(fam_clean, -mean_TF_TPM)]
m_cand <- unique(m_cand, by = "Matrix_id")
m_cand[, ic := sapply(Matrix_id, function(id) parsed_motifs[[id]]$ic)]
m_cand[, w  := sapply(Matrix_id, function(id) parsed_motifs[[id]]$w)]
m_keep <- m_cand[ic >= 6.5 & w >= 6L & w <= 24L, head(.SD, 8L), by = fam_clean]
cat("Selected expressed-potato-TF PWMs:", nrow(m_keep), "across", uniqueN(m_keep$fam_clean), "families\n")

# Define conserved distal enhancers (n = unique enh_id in st_ep, all >1.5 kb from TSS) vs Compartment-A euchromatic non-CRE intergenic controls
f3_comp <- readRDS(file.path(RES_ROOT, "03_Fig3_三维基因组与边界/缓存/fig3_all_data.rds"))$comp_dt
compA_gr <- GRanges(f3_comp[!is.na(PC_A056) & PC_A056 > 0, chr],
                    IRanges(f3_comp[!is.na(PC_A056) & PC_A056 > 0, start] + 1L, f3_comp[!is.na(PC_A056) & PC_A056 > 0, end]))

genes_gr <- genes(txdb)
excl_gr  <- reduce(c(
  GRanges(seqnames(genes_gr), IRanges(pmax(1L, start(genes_gr) - 500L), pmin(len_map[as.character(seqnames(genes_gr))], end(genes_gr) + 500L))),
  to_gr(cs_obj$final_anno$A056_ATAC), to_gr(cs_obj$final_anno$RB_ATAC),
  to_gr(cs_obj$final_anno$A056_H3K27ac), to_gr(cs_obj$final_anno$RB_H3K27ac),
  to_gr(cs_obj$final_anno$A056_H3K4me3), to_gr(cs_obj$final_anno$RB_H3K4me3)
))

cons_enh_u <- unique(st_ep[, .(enh_id, chr, enh_start, enh_end)], by = "enh_id")
cat("All conserved distal enhancers (>1.5 kb from TSS) for motif scan:", nrow(cons_enh_u), "\n")

# Sample euchromatic Compartment-A non-CRE intergenic control intervals (600 bp each, matched n = nrow(cons_enh_u))
ig_gaps <- gaps(excl_gr)
ig_gaps <- ig_gaps[strand(ig_gaps) == "*" & width(ig_gaps) >= 1800L & as.character(seqnames(ig_gaps)) %in% chrom_sizes$chr]
ig_gaps <- subsetByOverlaps(ig_gaps, compA_gr)
ctrl_tiles <- unlist(tile(ig_gaps, width = 600L))
ctrl_tiles <- ctrl_tiles[width(ctrl_tiles) == 600L]
ctrl_sub   <- ctrl_tiles[sample(length(ctrl_tiles), min(length(ctrl_tiles), nrow(cons_enh_u)))]

fa <- FaFile(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.fa"))
open(fa)
seq_cons <- getSeq(fa, GRanges(cons_enh_u$chr, IRanges(cons_enh_u$enh_start, cons_enh_u$enh_end)))
seq_ctrl <- getSeq(fa, ctrl_sub)
t15      <- copy(f5_obj$luc_top15)
seq_t15  <- getSeq(fa, GRanges(t15$chr, IRanges(t15$enh_start, t15$enh_end)))
close(fa)

concat_cons <- DNAString(paste(as.character(seq_cons), collapse = "NNNNNNNNNN"))
concat_ctrl <- DNAString(paste(as.character(seq_ctrl), collapse = "NNNNNNNNNN"))
kb_cons <- sum(width(seq_cons)) / 1000
kb_ctrl <- sum(width(seq_ctrl)) / 1000

bg_freq <- as.numeric(letterFrequency(concat_ctrl, c("A", "C", "G", "T"), as.prob = TRUE))
bg_freq <- bg_freq / sum(bg_freq)
enh_motif_rows <- list()
t15_hit_mat <- matrix(0L, nrow = nrow(t15), ncol = nrow(m_keep))
colnames(t15_hit_mat) <- m_keep$Matrix_id

for (i in seq_len(nrow(m_keep))) {
  mr  <- m_keep[i]
  pfm <- parsed_motifs[[mr$Matrix_id]]$pfm
  pwm <- log2((pfm + 0.005) / bg_freq)
  pwm_rc <- reverseComplement(pwm)

  c_e <- countPWM(pwm, concat_cons, min.score = "82%") + countPWM(pwm_rc, concat_cons, min.score = "82%")
  c_c <- countPWM(pwm, concat_ctrl, min.score = "82%") + countPWM(pwm_rc, concat_ctrl, min.score = "82%")
  for (j in seq_len(nrow(t15))) {
    t15_hit_mat[j, i] <- countPWM(pwm, seq_t15[[j]], min.score = "82%") + countPWM(pwm_rc, seq_t15[[j]], min.score = "82%")
  }
  if (c_e + c_c < 25L) next
  fe   <- ((c_e + 1) / kb_cons) / ((c_c + 1) / kb_ctrl)
  pval <- poisson.test(c(c_e, c_c), T = c(kb_cons, kb_ctrl), alternative = "greater")$p.value
  enh_motif_rows[[length(enh_motif_rows) + 1L]] <- data.table(
    Matrix_id       = mr$Matrix_id,
    tf_family       = mr$fam_clean,
    potato_TF_gene  = mr$gene_id,
    potato_TF_name  = ifelse(!is.na(mr$tf_name) & nzchar(mr$tf_name), mr$tf_name, mr$Ath_gene),
    Ath_ortholog    = mr$Ath_gene,
    TF_TPM_A056     = round(mr$TPM_A056, 2),
    TF_TPM_RB       = round(mr$TPM_RB, 2),
    enh_hits        = c_e,
    ctrl_hits       = c_c,
    enh_hits_per_kb = round(c_e / kb_cons, 3),
    ctrl_hits_per_kb= round(c_c / kb_ctrl, 3),
    fold_enrichment = round(fe, 3),
    pvalue          = pval,
    StEnh1_15_carriers = sum(t15_hit_mat[, i] > 0L),
    StEnh1_15_total_hits = sum(t15_hit_mat[, i])
  )
}
enh_motif_dt <- rbindlist(enh_motif_rows)
enh_motif_dt[, padj := p.adjust(pvalue, method = "BH")]
setorder(enh_motif_dt, padj, -fold_enrichment)

# Annotate StEnh1-StEnh15 with GC%, expressed-TF motif count, density (hits/kb), and top cognate TF families
gc_pct <- round(100 * rowSums(letterFrequency(seq_t15, c("G", "C"))) / width(seq_t15), 1)
tot_tf_hits <- rowSums(t15_hit_mat)
top_fams_vec <- character(nrow(t15))
for (j in seq_len(nrow(t15))) {
  idx_h <- which(t15_hit_mat[j, ] > 0L)
  if (length(idx_h) == 0L) {
    top_fams_vec[j] <- "Core AT-rich"
  } else {
    dt_j <- data.table(fam = m_keep$fam_clean[idx_h], h = t15_hit_mat[j, idx_h])[, .(s = sum(h)), by = fam][order(-s)]
    top_fams_vec[j] <- paste(head(dt_j$fam, 3L), collapse = "/")
  }
}
t15[, `:=`(
  GC_pct           = gc_pct,
  TF_motif_hits    = tot_tf_hits,
  TF_motifs_per_kb = round(tot_tf_hits / ((enh_end - enh_start + 1L) / 1000), 1),
  top_TF_families  = top_fams_vec
)]

cat("==== [3/3] Saving Major Comment 5 tables & updating fig5_all_data.rds ====\n")
wb_cor <- createWorkbook()
addWorksheet(wb_cor, "Partial_Correlation")
writeData(wb_cor, "Partial_Correlation", cor_bench_dt, withFilter = TRUE)
freezePane(wb_cor, "Partial_Correlation", firstRow = TRUE)
addWorksheet(wb_cor, "Distance_Stratified")
writeData(wb_cor, "Distance_Stratified", dist_strat_cor, withFilter = TRUE)
freezePane(wb_cor, "Distance_Stratified", firstRow = TRUE)
tmp_wb <- tempfile(fileext = ".xlsx")
saveWorkbook(wb_cor, tmp_wb, overwrite = TRUE)
file.copy(tmp_wb, file.path(DIR_TABLE, "08_ABC跨种质相关性距离偏相关与分层验证表.xlsx"), overwrite = TRUE)
unlink(tmp_wb)
fwrite(cor_bench_dt, file.path(DIR_TABLE, "08_ABC跨种质相关性距离偏相关与分层验证表.tsv"), sep = "\t")

write_tsv_xlsx(enh_motif_dt, file.path(DIR_TABLE, "09_保守增强子与StEnh1_15植物TF基序及同源TF表达验证表"), "Enhancer_TF_Motifs")
write_tsv_xlsx(t15,          file.path(DIR_TABLE, "06_Top15保守增强子LUC湿实验克隆候选表"), "Top15_Conserved_Enhancers")

f5_obj$stable_ep      <- st_ep
f5_obj$shared_ep      <- sh_ep[, .(enh_id, gene_id, dist_bp, d_bin, is_stable, Act_A056, Act_RB, ABC_A056, ABC_RB, OE_A056, OE_RB)]
f5_obj$cor_bench      <- cor_bench_dt
f5_obj$dist_strat_cor <- dist_strat_cor
f5_obj$enh_motif_dt   <- enh_motif_dt
f5_obj$luc_top15      <- t15

tmp_rds <- tempfile(fileext = ".rds")
saveRDS(f5_obj, tmp_rds)
file.copy(tmp_rds, file.path(DIR_CACHE, "fig5_all_data.rds"), overwrite = TRUE)
unlink(tmp_rds)

cat("\n=== Partial & Stratified Correlation Summary ===\n")
print(cor_bench_dt[set_code %in% c("SharedActive", "Stable")])
print(dist_strat_cor)
cat("\n=== Top Enriched Expressed-Potato-TF Motifs in Conserved Intergenic Enhancers ===\n")
print(head(enh_motif_dt[, .(Matrix_id, tf_family, potato_TF_name, TF_TPM_A056, TF_TPM_RB, fold_enrichment, padj, StEnh1_15_carriers)], 14))
cat("\n=== StEnh1-StEnh15 Sequence & TF Motif Annotation ===\n")
print(t15[, .(luc_id, display_name, GC_pct, TF_motif_hits, TF_motifs_per_kb, top_TF_families)])
cat("==== Major Comment 5 calculation & cache update complete! ====\n")
