#!/usr/bin/env Rscript
# ==============================================================================
# 25_fix_multi-module_audit_data.R — 8-Module Ortholog &
#                             Source Table Harmonization
# Fixes verified in Multi-module Synthesis (#11 & #12):
#   1. Verify clean cropped plantlet phenotype asset A056_RB_plantlet_photo.png
#      for Fig. 1a (extracted from original DOCX word/media/image1.png).
#   2. Fix Fig. 1n right-edge exon clipping in fig1_all_data.rds (f1_obj$locus$exons)
#      by strictly filtering exons to [win_start, win_end] BEFORE clamping.
#   3. Fix CRITICAL 08_Figure 8-module candidate gene family bug across the ENTIRE
#      A6-26 annotated gene universe (36,421 genes, retaining silent/unmarked
#      loci such as canonical StSP6A = A157_05G025950 & StWUS = A157_02G020850;
#      0 "ft" substring false positives; excluding WRKY19 AT4G12020 from CYCD/CDK
#      and GTPase ADP-ribosylation factor AT2G24765 from PIN/ARF; including StBEL5
#      & StCDF1). Update 08_Figure.{tsv,xlsx}, fig2_all_data.rds, and unscaled
#      lit$mod8_dot + lit$mod8_box + lit$s2h_cand_dot.
#   4. Fix lit_inspired_modules.rds scaling, calibration & feature bugs:
#      - lit$chr_div_mat (Fig. 1j): IgG-calibrated chromosome-mean Delta_log2(Sig/IgG)
#        for 4 chromatin marks, chromosome-mean log2FC for RNA-seq, and unscaled
#        mean(PC1_RB - PC1_A056) for Hi-C.
#      - lit$marker16_dot (Fig. 4d): remove 0.45x factor & +/-2.5 clamping so lfc
#        stores true unscaled log2FC across all 5 modalities.
#      - lit$feat_diag_dot (Fig. 1m): merge BOTH "1st Intron" and "Other Intron"
#        into "Intron".
#      - lit$deg_strip_5assay (Fig. 1l) & lit$diff_peak_volc (Fig. 2d): enrich
#        missing Preferred_name symbols from deg_dt$display_name (giving H3K27me3
#        RB-up genuine top callouts ATPAL1/MAGL15/ATMYB15), select top hits by
#        exact gene_id/union_id (zero paralog collision), and store unclamped log2FC.
#   5. Fix TSV 16 embedded newline corruption (lit$lq2_asym$dom_trans) and export
#      clean source TSV/XLSX tables for Fig. 1i, 1j, 1l, 1m, and Fig. 2e.
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(openxlsx)
  library(png)
})

DATA_ROOT   <- POTATO_DATA
SHARED_ANNO <- POTATO_ANNO
RES_ROOT    <- POTATO_RES

CACHE_CS    <- file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/chipseeker_0d_all.rds")
TXDB_SQLITE <- file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/TxDb_A6-26.sqlite")
CACHE_LIT   <- file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/lit_inspired_modules.rds")

CACHE_F1    <- file.path(RES_ROOT, "01_Fig1_多组学图谱与质控/缓存/fig1_all_data.rds")
PHOTO_F1A   <- file.path(RES_ROOT, "01_Fig1_多组学图谱与质控/缓存/A056_RB_plantlet_photo.png")
DIR_TAB1    <- file.path(RES_ROOT, "01_Fig1_多组学图谱与质控/数据")

CACHE_F2    <- file.path(RES_ROOT, "02_Fig2_染色质特征与协同/缓存/fig2_all_data.rds")
DIR_TAB2    <- file.path(RES_ROOT, "02_Fig2_染色质特征与协同/数据")

CACHE_F3    <- file.path(RES_ROOT, "03_Fig3_三维基因组与边界/缓存/fig3_all_data.rds")
DIR_TAB3    <- file.path(RES_ROOT, "03_Fig3_三维基因组与边界/数据")

CACHE_F4    <- file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合/缓存/fig4_all_data.rds")

save_rds_atomic <- function(obj, target_path) {
  dir.create(dirname(target_path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = "rds_atomic_", fileext = ".rds")
  saveRDS(obj, tmp)
  ok <- file.copy(tmp, target_path, overwrite = TRUE)
  unlink(tmp)
  if (!ok) stop("Failed to write RDS: ", target_path)
}

write_tsv_xlsx <- function(dt, prefix_path, sheet = "data", extra_sheets = NULL) {
  dir.create(dirname(prefix_path), recursive = TRUE, showWarnings = FALSE)
  dt_clean <- copy(as.data.table(dt))
  for (col in names(dt_clean)) {
    if (is.character(dt_clean[[col]])) {
      set(dt_clean, j = col, value = gsub("[\r\n\t]+", " ", dt_clean[[col]], perl = TRUE))
    } else if (is.factor(dt_clean[[col]])) {
      set(dt_clean, j = col, value = gsub("[\r\n\t]+", " ", as.character(dt_clean[[col]]), perl = TRUE))
    }
  }
  tmp_tsv  <- tempfile(fileext = ".tsv")
  tmp_xlsx <- tempfile(fileext = ".xlsx")
  fwrite(dt_clean, tmp_tsv, sep = "\t", quote = FALSE, na = "")

  wb <- createWorkbook()
  addWorksheet(wb, sheet)
  writeData(wb, sheet, dt_clean, withFilter = TRUE)
  freezePane(wb, sheet, firstRow = TRUE)
  setColWidths(wb, sheet, cols = seq_len(ncol(dt_clean)), widths = "auto")

  if (!is.null(extra_sheets)) {
    for (sh_nm in names(extra_sheets)) {
      ed <- copy(as.data.table(extra_sheets[[sh_nm]]))
      for (col in names(ed)) {
        if (is.character(ed[[col]])) {
          set(ed, j = col, value = gsub("[\r\n\t]+", " ", ed[[col]], perl = TRUE))
        } else if (is.factor(ed[[col]])) {
          set(ed, j = col, value = gsub("[\r\n\t]+", " ", as.character(ed[[col]]), perl = TRUE))
        }
      }
      addWorksheet(wb, sh_nm)
      writeData(wb, sh_nm, ed, withFilter = TRUE)
      freezePane(wb, sh_nm, firstRow = TRUE)
      setColWidths(wb, sh_nm, cols = seq_len(ncol(ed)), widths = "auto")
    }
  }

  saveWorkbook(wb, tmp_xlsx, overwrite = TRUE)
  file.copy(tmp_tsv,  paste0(prefix_path, ".tsv"),  overwrite = TRUE)
  file.copy(tmp_xlsx, paste0(prefix_path, ".xlsx"), overwrite = TRUE)
  unlink(c(tmp_tsv, tmp_xlsx))
}

to_gr <- function(dt) GRanges(as.character(dt$chr), IRanges(as.integer(dt$start), as.integer(dt$end)))

cat("==== [1/6] Verify cropped A056 vs RB plantlet photograph ====\n")
stopifnot(file.exists(PHOTO_F1A))
img_arr <- png::readPNG(PHOTO_F1A)
cat(sprintf("  Verified %s -> width=%d px, height=%d px, channels=%d\n",
            basename(PHOTO_F1A), ncol(img_arr), nrow(img_arr), dim(img_arr)[3]))

cat("\n==== [2/6] Fix Fig. 1n right-edge exon clipping in fig1_all_data.rds ====\n")
txdb   <- loadDb(TXDB_SQLITE)
cs_obj <- readRDS(CACHE_CS)
f1_obj <- readRDS(CACHE_F1)
f2_obj <- readRDS(CACHE_F2)
f3_obj <- readRDS(CACHE_F3)
f4_obj <- readRDS(CACHE_F4)
lit_obj<- readRDS(CACHE_LIT)

w_chr <- as.character(f1_obj$locus$window$chr[1])
w_st  <- as.integer(f1_obj$locus$window$win_start[1])
w_en  <- as.integer(f1_obj$locus$window$win_end[1])
win_gr <- GRanges(w_chr, IRanges(w_st, w_en))
ex_by_g <- exonsBy(txdb, by = "gene")
ex_ov   <- subsetByOverlaps(ex_by_g, win_gr)

ex_dt_fixed <- rbindlist(lapply(names(ex_ov), function(gid) {
  e <- reduce(ex_ov[[gid]])
  # Strictly filter to exons actually overlapping [w_st, w_en] BEFORE clamping
  e <- e[start(e) <= w_en & end(e) >= w_st]
  if (length(e) == 0L) return(NULL)
  data.table(
    gene_id = gid,
    chr     = w_chr,
    start   = pmax(as.integer(start(e)), w_st),
    end     = pmin(as.integer(end(e)),   w_en),
    strand  = as.character(strand(e))[1]
  )
}))
stopifnot(nrow(ex_dt_fixed) > 0L,
          all(ex_dt_fixed$start <= ex_dt_fixed$end),
          all(ex_dt_fixed$start >= w_st & ex_dt_fixed$end <= w_en))
cat(sprintf("  Rebuilt f1_obj$locus$exons (%s:%d-%d): %d -> %d valid exons (0 inverted/protruding)\n",
            w_chr, w_st, w_en, nrow(f1_obj$locus$exons), nrow(ex_dt_fixed)))
f1_obj$locus$exons <- ex_dt_fixed
save_rds_atomic(f1_obj, CACHE_F1)

cat("\n==== [3/6] Fix CRITICAL 08_PPT 8-Module Candidate Gene Families across A6-26 Universe ====\n")
deg_dt <- copy(as.data.table(f4_obj$deg_dt))
deg_dt[, Ath_gene_clean := toupper(sub("[.][0-9]+$", "", ifelse(is.na(Ath_gene), "", Ath_gene)))]
deg_dt[Ath_gene_clean == "", Ath_gene_clean := NA_character_]

# Annotate per-gene 6-state chromatin classification in A056 & RB across all 36,421 genes
tss_pos <- ifelse(deg_dt$strand == "+", deg_dt$start, deg_dt$end)
prom_gr <- GRanges(deg_dt$chr, IRanges(pmax(1L, tss_pos - 1500L), tss_pos + 500L))
body_gr <- GRanges(deg_dt$chr, IRanges(deg_dt$start, deg_dt$end))

assign_gene_chrom_state <- function(geno) {
  g_atac <- to_gr(cs_obj$final_anno[[paste0(geno, "_ATAC")]])
  g_k4   <- to_gr(cs_obj$final_anno[[paste0(geno, "_H3K4me3")]])
  g_ac   <- to_gr(cs_obj$final_anno[[paste0(geno, "_H3K27ac")]])
  g_me   <- to_gr(cs_obj$final_anno[[paste0(geno, "_H3K27me3")]])

  b_atac <- overlapsAny(prom_gr, g_atac)
  b_k4   <- overlapsAny(prom_gr, g_k4)
  b_ac   <- overlapsAny(prom_gr, g_ac)
  b_me   <- overlapsAny(prom_gr, g_me) | overlapsAny(body_gr, g_me)

  fcase(
    b_me & (b_k4 | b_ac | b_atac), "Bv (Bivalent)",
    b_me,                          "PcG (Polycomb)",
    b_k4 & b_ac,                   "Pr-A (Active Pro)",
    b_k4 & !b_ac,                  "Pr-B (Basal Pro)",
    !b_k4 & b_ac,                  "EnL (Enhancer-like)",
    b_atac,                        "Acc (Accessible)",
    default =                      "Quiescent"
  )
}
deg_dt[, `:=`(
  chrom_state_A056 = assign_gene_chrom_state("A056"),
  chrom_state_RB   = assign_gene_chrom_state("RB")
)]

# Exact biologically verified ortholog membership across the entire A6-26 annotated gene universe:
p_nm <- ifelse(is.na(deg_dt$Preferred_name), "", deg_dt$Preferred_name)
a_sy <- ifelse(is.na(deg_dt$Ath_symbol),     "", deg_dt$Ath_symbol)
desc_all <- paste(ifelse(is.na(deg_dt$Description), "", deg_dt$Description),
                  ifelse(is.na(deg_dt$Ath_description), "", deg_dt$Ath_description))

idx_m1 <- which(
  deg_dt$Ath_gene_clean %in% c("AT1G65480", "AT4G20370", "AT5G03840", "AT5G62040", "AT2G27550", "AT1G18100") |
  p_nm %in% c("FT", "TSF", "TFL1", "BFT", "ATC", "MFT", "SP6A", "SP5G", "SP3D")
)
idx_m2 <- which(
  deg_dt$Ath_gene_clean %in% c(
    # BEL1-like homeodomain (StBEL5 = A157_06G026990 [AT2G35940], plus BEL1/PNY/PNF/ATH1/SAW1-2/BLH)
    "AT2G35940", "AT5G02030", "AT5G41410", "AT2G23760", "AT4G32980", "AT2G27990",
    "AT4G34610", "AT4G36870", "AT1G75410", "AT2G16400", "AT1G19700",
    # Cycling DOF Factors CDF1-5 (StCDF1 = A157_05G004600 [AT3G47500 "Cyclic dof factor 1-like"])
    "AT5G62430", "AT5G39660", "AT3G47500", "AT2G34140", "AT1G69570"
  )
)
idx_m3 <- which(
  deg_dt$Ath_gene_clean %in% c("AT1G64280", "AT5G45110", "AT4G19660", "AT3G57130", "AT2G41370", "AT4G26120")
)
idx_m4 <- which(
  (grepl("^LHC[AB][1-6]", p_nm, ignore.case = TRUE) |
   grepl("^(LHC[AB][1-6]|CAB[1-4]|LHB1B[12]|CP24|CP26|CP29)$", a_sy, ignore.case = TRUE)) &
  (is.na(deg_dt$Ath_gene_clean) | deg_dt$Ath_gene_clean != "AT2G37220") &
  !grepl("LHC-like|ELIP|OHP|PSBS|RNA-binding", desc_all, ignore.case = TRUE)
)
idx_m5 <- which(
  deg_dt$Ath_gene_clean %in% c("AT5G35750", "AT1G27320", "AT2G01830")
)
idx_m6 <- which(
  (grepl("^CYCD[1-7]", p_nm, ignore.case = TRUE) |
   grepl("^CYCD[1-7]", a_sy, ignore.case = TRUE) |
   deg_dt$Ath_gene_clean %in% c("AT3G48750", "AT3G54180", "AT2G38620", "AT1G76540", "AT1G20930") |
   grepl("^CDK[AB][12]", a_sy, ignore.case = TRUE)) &
  (is.na(deg_dt$Ath_gene_clean) | deg_dt$Ath_gene_clean != "AT4G12020")
)
idx_m7 <- which(
  (grepl("^(PIN[1-8]|ARF[1-9][0-9]?|IAA[1-9][0-9]?|WIND[1-4]|RAP2[.]4)$", a_sy, ignore.case = TRUE) |
   grepl("^(PIN[1-8]|ARF[1-9][0-9]?|IAA[1-9][0-9]?|WIND[1-4])$", p_nm, ignore.case = TRUE) |
   deg_dt$Ath_gene_clean %in% c("AT1G78080", "AT1G22190", "AT5G65130", "AT4G36900")) &
  (is.na(deg_dt$Ath_gene_clean) | !deg_dt$Ath_gene_clean %in% c("AT2G24765", "AT1G23490", "AT1G70490")) &
  !grepl("ADP-ribosylation", desc_all, ignore.case = TRUE)
)
idx_m8 <- which(
  deg_dt$Ath_gene_clean %in% c("AT2G17950", "AT3G11260", "AT3G03660", "AT5G17810", "AT1G46480",
                               "AT3G18010", "AT5G59340", "AT2G28610", "AT4G00760", "AT2G33880",
                               "AT5G45980", "AT4G35550") |
  grepl("^(WUS|WOX[0-9]+|PGA6|PFS2|STF)$", a_sy, ignore.case = TRUE) |
  grepl("^(WUS|WOX[0-9]+)$", p_nm, ignore.case = TRUE)
)

mod_defs <- list(
  list(grp = "1_Tuberization_SP6A",     clean = "Tuberization (SP6A)",    idx = idx_m1),
  list(grp = "2_Photoperiod_BEL5_CDF1", clean = "Photoperiod (BEL5/CDF)", idx = idx_m2),
  list(grp = "3_Immunity_NPR1",         clean = "Immunity (NPR1/PR)",     idx = idx_m3),
  list(grp = "4_Photosynthesis_LHC",    clean = "Photosynthesis (LHC)",   idx = idx_m4),
  list(grp = "5_Cytokinin_HK2_3_4",     clean = "Cytokinin (HK2/3/4)",    idx = idx_m5),
  list(grp = "6_Proliferation_CYCD_CDK",clean = "Cell cycle (CYCD/CDK)",  idx = idx_m6),
  list(grp = "7_Hormone_Wound_PIN_ARF", clean = "Auxin/Wound (PIN/ARF)",  idx = idx_m7),
  list(grp = "8_Regeneration_WUS_WOX",  clean = "Regeneration (WUS/WOX)", idx = idx_m8)
)

cand_gene_list <- lapply(mod_defs, function(m) {
  d <- copy(deg_dt[m$idx])
  d[, `:=`(module_group = m$grp, mod_clean = m$clean)]
  d
})
cand_genes_univ <- rbindlist(cand_gene_list)

# Assign canonical potato symbols (StSP6A, StSP5G, StBEL5, StCDF1, StNPR1, StHK2/3/4, StCDKA;1, StWUS, StWOX5, StWOX11)
cand_genes_univ[, base_sym := fifelse(
  !is.na(Preferred_name) & nzchar(Preferred_name) & !Preferred_name %in% c("qSH1"),
  Preferred_name,
  fifelse(!is.na(display_name) & nzchar(display_name) & !grepl("^[0-9]{2}G", display_name), display_name, Ath_symbol)
)]
canonical_map <- c(
  "A157_05G025950" = "StSP6A",
  "A157_05G023800" = "StSP5G",
  "A157_03G010590" = "StSP3D",
  "A157_03G030600" = "StMFT",
  "A157_06G026990" = "StBEL5",
  "A157_05G004600" = "StCDF1",
  "A157_03G027650" = "StCDF1-L1",
  "A157_06G023850" = "StCDF1-L2",
  "A157_09G001090" = "StBLH9a",
  "A157_10G018830" = "StBLH9b",
  "A157_07G011890" = "StNPR1",
  "A157_02G011000" = "StNPR3a",
  "A157_07G014710" = "StNPR3b",
  "A157_07G015660" = "StHK2",
  "A157_05G010780" = "StHK3",
  "A157_04G003180" = "StHK4",
  "A157_08G013970" = "StCDKA;1",
  "A157_10G017270" = "StCDKB1;2",
  "A157_04G031810" = "StCDKB2;2",
  "A157_04G017490" = "StWIND1a",
  "A157_04G023870" = "StWIND1b",
  "A157_12G006340" = "StWIND1c",
  "A157_02G020850" = "StWUS",
  "A157_03G012190" = "StWOX5",
  "A157_06G025850" = "StWOX11",
  "A157_04G027370" = "StWOX4",
  "A157_02G019750" = "StWOX13",
  "A157_02G014740" = "StWOX9"
)
for (gid in names(canonical_map)) {
  cand_genes_univ[gene_id == gid, base_sym := canonical_map[[gid]]]
}
# Disambiguate remaining multi-copy paralogs with chromosome/locus tag so 0 paralogs collide!
cand_genes_univ[, n_dup := .N, by = base_sym]
cand_genes_univ[, chr_tag := sub("^A157_chr", "Chr", chr)]
cand_genes_univ[, gene_symbol := fifelse(
  n_dup == 1L,
  base_sym,
  sprintf("%s (%s)", base_sym, sub("^A157_([0-9]{2}G[0-9]{5}).*", "\\1", gene_id))
)]
# Ensure 100% unique gene_symbol across unique gene_ids
stopifnot(uniqueN(cand_genes_univ$gene_symbol) == uniqueN(cand_genes_univ$gene_id))

# Load all union differential peaks across the 4 chromatin assays from Table 07
dp_xlsx <- file.path(DIR_TAB2, "07_四组学品种差异峰DESeq2完整注释总表.xlsx")
diff_peak_sheets <- lapply(c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3"), function(sh) {
  d <- as.data.table(read.xlsx(dp_xlsx, sheet = sh))
  d[, assay := sh]
  d
})
all_diff_long <- rbindlist(diff_peak_sheets, fill = TRUE)
peak_cols_keep <- intersect(c(
  "gene_id", "union_id", "assay", "chr", "start", "end", "width",
  "baseMean", "log2FC_RB_vs_A056", "pvalue", "padj",
  "log2FC_TotalCPM", "padj_TotalCPM", "log2FC_IgGcal", "padj_IgGcal",
  "diff_direction", "diff_direction_2fold", "diff_direction_IgGcal",
  "region_3", "annotation", "distanceToTSS"
), names(all_diff_long))
peaks_sub <- all_diff_long[, ..peak_cols_keep]
setnames(peaks_sub, c("chr", "start", "end", "width"), c("peak_chr", "peak_start", "peak_end", "peak_width"))

gene_meta <- cand_genes_univ[, .(
  module_group, mod_clean, gene_id, gene_symbol,
  raw_Preferred_name = Preferred_name,
  gene_chr = chr, gene_start = start, gene_end = end, strand,
  chrom_state_A056, chrom_state_RB,
  TPM_A056 = round(TPM_A056, 4), TPM_RB = round(TPM_RB, 4),
  RNA_log2FC = round(fifelse(is.na(log2FoldChange), 0, log2FoldChange), 4),
  RNA_padj = padj, deg_class,
  prom_ATAC_A056 = round(prom_ATAC_A056, 4), prom_ATAC_RB = round(prom_ATAC_RB, 4), log2FC_ATAC = round(log2FC_ATAC, 4),
  prom_H3K4me3_A056 = round(prom_H3K4me3_A056, 4), prom_H3K4me3_RB = round(prom_H3K4me3_RB, 4), log2FC_H3K4me3 = round(log2FC_H3K4me3, 4),
  prom_H3K27ac_A056 = round(prom_H3K27ac_A056, 4), prom_H3K27ac_RB = round(prom_H3K27ac_RB, 4), log2FC_H3K27ac = round(log2FC_H3K27ac, 4),
  gb_H3K27me3_A056 = round(gb_H3K27me3_A056, 4), gb_H3K27me3_RB = round(gb_H3K27me3_RB, 4), log2FC_H3K27me3 = round(log2FC_H3K27me3, 4),
  Description, Ath_gene = Ath_gene_clean, Ath_symbol, Ath_description
)]

# Left join so ALL candidate genes (including silent/unmarked StSP6A & StWUS) are retained!
cand_full_dt <- merge(gene_meta, peaks_sub, by = "gene_id", all.x = TRUE, allow.cartesian = TRUE)
cand_full_dt[, `:=`(
  Preferred_name = gene_symbol,
  chr            = fifelse(!is.na(peak_chr),   peak_chr,   gene_chr),
  start          = fifelse(!is.na(peak_start), peak_start, gene_start),
  end            = fifelse(!is.na(peak_end),   peak_end,   gene_end),
  width          = fifelse(!is.na(peak_width), peak_width, gene_end - gene_start + 1L)
)]
setorder(cand_full_dt, module_group, gene_id, assay, padj, na.last = TRUE)

# Per-gene 1-row summary (with union peak counts per mark)
pk_cnt_by_g <- all_diff_long[gene_id %in% gene_meta$gene_id, .(
  n_union_peaks = .N,
  n_diff_peaks_RiP   = sum(!is.na(padj) & padj < 0.05 & abs(log2FC_RB_vs_A056) >= 0.585),
  n_diff_peaks_IgGcal= sum(!is.na(padj_IgGcal) & padj_IgGcal < 0.05 & abs(log2FC_IgGcal) >= 0.585)
), by = gene_id]
cand_gene_summary <- merge(gene_meta, pk_cnt_by_g, by = "gene_id", all.x = TRUE)
for (cc in c("n_union_peaks", "n_diff_peaks_RiP", "n_diff_peaks_IgGcal")) {
  cand_gene_summary[is.na(get(cc)), (cc) := 0L]
}
setorder(cand_gene_summary, module_group, -TPM_RB, -TPM_A056, gene_id)

write_tsv_xlsx(
  cand_full_dt,
  file.path(DIR_TAB2, "08_代表性八类候选基因染色质状态与差异峰清单"),
  sheet = "Candidate_8_Groups_Full",
  extra_sheets = list("Gene_Level_Summary" = cand_gene_summary)
)

# Rebuild lit$mod8_dot (8 modules x 5 modalities, UNSCALED RNA-seq log2FC, zero 0.45x factor!)
mod_levels_clean <- sapply(mod_defs, `[[`, "clean")
assay5_levels    <- c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3", "RNA-seq")

pk_mod <- cand_full_dt[!is.na(union_id) & assay %in% c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3"), .(
  pct_sig  = round(100 * mean(!is.na(padj) & padj < 0.05 & abs(log2FC_RB_vs_A056) >= 0.585), 2),
  mean_lfc = round(mean(log2FC_RB_vs_A056, na.rm = TRUE), 4),
  n_loci   = .N
), by = .(mod_clean, modality = assay)]

grid_chrom <- CJ(mod_clean = mod_levels_clean, modality = c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3"), sorted = FALSE)
pk_mod_full <- merge(grid_chrom, pk_mod, by = c("mod_clean", "modality"), all.x = TRUE, sort = FALSE)
pk_mod_full[is.na(n_loci), `:=`(pct_sig = 0, mean_lfc = 0, n_loci = 0L)]

rna_mod <- cand_gene_summary[, .(
  modality = "RNA-seq",
  pct_sig  = round(100 * mean(!is.na(RNA_padj) & RNA_padj < 0.05 & abs(RNA_log2FC) >= 1.0), 2),
  mean_lfc = round(mean(RNA_log2FC, na.rm = TRUE), 4),
  n_loci   = .N
), by = mod_clean]

mod8_dot_fixed <- rbindlist(list(pk_mod_full, rna_mod), use.names = TRUE)

# Rebuild lit$mod8_box across ALL unique genes in each module (retaining gene_id & gene_symbol for jittered point overlays)
mod8_box_fixed <- rbindlist(list(
  cand_gene_summary[, .(mod_clean, module_group, gene_id, gene_symbol, genotype = "A056", assay = "RNA-seq", val = log2(TPM_A056 + 1))],
  cand_gene_summary[, .(mod_clean, module_group, gene_id, gene_symbol, genotype = "RB",   assay = "RNA-seq", val = log2(TPM_RB   + 1))],
  cand_gene_summary[, .(mod_clean, module_group, gene_id, gene_symbol, genotype = "A056", assay = "H3K27ac", val = log2(prom_H3K27ac_A056 + 1))],
  cand_gene_summary[, .(mod_clean, module_group, gene_id, gene_symbol, genotype = "RB",   assay = "H3K27ac", val = log2(prom_H3K27ac_RB   + 1))]
))

# Build balanced representative candidate gene multi-omics panel table for Fig. S2h (covering all 8 modules incl. StSP6A, StBEL5, StCDF1, StNPR1, LHCA4, StHK3, StCDKA;1, StWIND1a, StWUS, StWOX11)
rep_s2h_ids <- c(
  "A157_05G025950", # StSP6A (Module 1: Tuberization)
  "A157_05G004600", # StCDF1 (Module 2: Photoperiod)
  "A157_06G026990", # StBEL5 (Module 2: Photoperiod)
  "A157_07G011890", # StNPR1 (Module 3: Immunity)
  "A157_03G027630", # LHCA4  (Module 4: Photosynthesis)
  "A157_01G039200", # Lhcb6-1(Module 4: Photosynthesis)
  "A157_05G010780", # StHK3  (Module 5: Cytokinin)
  "A157_04G003180", # StHK4  (Module 5: Cytokinin)
  "A157_04G029380", # CYCD1  (Module 6: Cell cycle)
  "A157_08G013970", # StCDKA;1 (Module 6: Cell cycle)
  "A157_05G004390", # PIN4   (Module 7: Auxin/Wound)
  "A157_04G017490", # StWIND1a (Module 7: Auxin/Wound)
  "A157_02G020850", # StWUS  (Module 8: Regeneration)
  "A157_06G025850"  # StWOX11(Module 8: Regeneration)
)
s2h_sub <- cand_gene_summary[match(rep_s2h_ids, gene_id)][!is.na(gene_id)]
s2h_cand_dot <- rbindlist(list(
  s2h_sub[, .(gene_id, gene_symbol, Preferred_name = gene_symbol, mod_clean, assay = "RNA-seq",  lfc = RNA_log2FC,     sig_mag = log2((TPM_A056 + TPM_RB)/2 + 1),                 padj = fifelse(is.na(RNA_padj), 1, RNA_padj))],
  s2h_sub[, .(gene_id, gene_symbol, Preferred_name = gene_symbol, mod_clean, assay = "ATAC-seq", lfc = log2FC_ATAC,    sig_mag = log2((prom_ATAC_A056 + prom_ATAC_RB)/2 + 1),     padj = NA_real_)],
  s2h_sub[, .(gene_id, gene_symbol, Preferred_name = gene_symbol, mod_clean, assay = "H3K4me3",  lfc = log2FC_H3K4me3, sig_mag = log2((prom_H3K4me3_A056 + prom_H3K4me3_RB)/2 + 1), padj = NA_real_)],
  s2h_sub[, .(gene_id, gene_symbol, Preferred_name = gene_symbol, mod_clean, assay = "H3K27ac",  lfc = log2FC_H3K27ac, sig_mag = log2((prom_H3K27ac_A056 + prom_H3K27ac_RB)/2 + 1), padj = NA_real_)],
  s2h_sub[, .(gene_id, gene_symbol, Preferred_name = gene_symbol, mod_clean, assay = "H3K27me3", lfc = log2FC_H3K27me3,sig_mag = log2((gb_H3K27me3_A056 + gb_H3K27me3_RB)/2 + 1), padj = NA_real_)]
))
# Attach best union-peak padj per (gene_id, assay) for chromatin assays where a union peak exists
best_pk_p <- cand_full_dt[!is.na(union_id) & !is.na(padj), .(pk_padj = min(padj, na.rm = TRUE)), by = .(gene_id, assay)]
s2h_cand_dot <- merge(s2h_cand_dot, best_pk_p, by = c("gene_id", "assay"), all.x = TRUE, sort = FALSE)
s2h_cand_dot[assay != "RNA-seq", padj := fifelse(!is.na(pk_padj), pk_padj, 1.0)]
s2h_cand_dot[, `:=`(pk_padj = NULL, mlogp = -log10(pmax(padj, 1e-20)))]

f2_obj$cand_genes         <- cand_full_dt
f2_obj$cand_genes_summary <- cand_gene_summary
save_rds_atomic(f2_obj, CACHE_F2)

cat("  8-Module Unique Gene Counts & Median TPMs:\n")
print(cand_gene_summary[, .(
  n_genes   = .N,
  med_TPM_2x= round(median(TPM_A056), 2),
  med_TPM_4x= round(median(TPM_RB), 2),
  n_DEG_up  = sum(deg_class == "RB-up"),
  n_DEG_dn  = sum(deg_class == "RB-down"),
  n_peaks   = sum(n_union_peaks)
), by = .(module_group, mod_clean)])

cat("\n==== [4/6] Fix lit_inspired_modules.rds Scaling, IgG Calibration & Intron Bugs ====\n")
# 4.1 Fig. 1j: IgG-calibrated chromosome-mean Delta_log2(Signal/IgG) + unscaled RNA & Hi-C PC1
t200 <- copy(as.data.table(f2_obj$tile_200k))
t200[, chr_short := factor(sub("^A157_chr", "Chr", chr), levels = sprintf("Chr%02d", 1:12))]
comp_dt <- copy(as.data.table(f3_obj$comp_dt))

chr_igg_specs <- list(
  list(nm = "RNA-seq",  col = "lfc_RNA",  a = "A056_RNA",               b = "RB_RNA"),
  list(nm = "ATAC-seq", col = "dd_ATAC",  a = "log2fc_IgG_A056_ATAC",   b = "log2fc_IgG_RB_ATAC"),
  list(nm = "H3K4me3",  col = "dd_K4",    a = "log2fc_IgG_A056_H3K4me3",b = "log2fc_IgG_RB_H3K4me3"),
  list(nm = "H3K27ac",  col = "dd_K27ac", a = "log2fc_IgG_A056_H3K27ac",b = "log2fc_IgG_RB_H3K27ac"),
  list(nm = "H3K27me3", col = "dd_K27me", a = "log2fc_IgG_A056_H3K27me3",b = "log2fc_IgG_RB_H3K27me3")
)
chr_rows <- lapply(chr_igg_specs, function(ms) {
  tmp <- t200[, {
    dv <- get(ms$col)
    pv <- tryCatch(wilcox.test(dv, mu = 0)$p.value, error = function(e) 1.0)
    .(mean_lfc = round(mean(dv, na.rm = TRUE), 5), pval = pv)
  }, by = chr_short]
  tmp[, modality := ms$nm]
  tmp
})
comp_chr <- comp_dt[!is.na(PC_A056) & !is.na(PC_RB), {
  diff_pc <- PC_RB - PC_A056
  pv <- tryCatch(wilcox.test(PC_RB, PC_A056, paired = TRUE)$p.value, error = function(e) 1.0)
  .(mean_lfc = round(mean(diff_pc, na.rm = TRUE), 5), pval = pv)
}, by = .(chr_short = factor(sub("^A157_chr", "Chr", chr), levels = sprintf("Chr%02d", 1:12)))]
comp_chr[, modality := "Hi-C PC1"]

chr_div_mat_fixed <- rbindlist(c(list(comp_chr), chr_rows), use.names = TRUE)
chr_div_mat_fixed[, neg_logP := round(pmin(15, -log10(pmax(pval, 1e-20))), 4)]
cat("  Verified Chr05 in fixed chr_div_mat:\n")
print(chr_div_mat_fixed[chr_short == "Chr05"])

# 4.2 Fig. 4d: Remove 0.45x scaling & +/-2.5 clamping on lit$marker16_dot$lfc
clean_sym_fn <- function(s) !is.na(s) & nzchar(s) & !grepl("^[0-9]{2}G|^A157_|^AT[1-5]G|^Solyc|^LOC|^PGSC", s, ignore.case = TRUE)
d_clean <- deg_dt[clean_sym_fn(display_name) & !is.na(padj) & padj < 1e-8]
pick_u <- d_clean[deg_class == "RB-up"   & log2FC_ATAC >  0.25 & log2FC_H3K4me3 >  0.25 & log2FC_H3K27ac >  0.45][order(-abs(log2FoldChange) - log2FC_H3K27ac)][!duplicated(display_name)][1:7]
pick_d <- d_clean[deg_class == "RB-down" & log2FC_ATAC < -0.25 & log2FC_H3K4me3 < -0.25 & log2FC_H3K27ac < -0.45][order(-abs(log2FoldChange) + log2FC_H3K27ac)][!duplicated(display_name)][1:7]
m14 <- rbindlist(list(pick_u, pick_d))
marker16_dot_fixed <- rbindlist(list(
  m14[, .(gene_id, display_name, deg_class, modality = "RNA-seq",  lfc = round(log2FoldChange, 4),  mag = log2((TPM_A056 + TPM_RB)/2 + 1))],
  m14[, .(gene_id, display_name, deg_class, modality = "ATAC-seq", lfc = round(log2FC_ATAC, 4),     mag = log2((prom_ATAC_A056 + prom_ATAC_RB)/2 + 1))],
  m14[, .(gene_id, display_name, deg_class, modality = "H3K4me3",  lfc = round(log2FC_H3K4me3, 4),  mag = log2((prom_H3K4me3_A056 + prom_H3K4me3_RB)/2 + 1))],
  m14[, .(gene_id, display_name, deg_class, modality = "H3K27ac",  lfc = round(log2FC_H3K27ac, 4),  mag = log2((prom_H3K27ac_A056 + prom_H3K27ac_RB)/2 + 1))],
  m14[, .(gene_id, display_name, deg_class, modality = "H3K27me3", lfc = round(log2FC_H3K27me3, 4), mag = log2((gb_H3K27me3_A056 + gb_H3K27me3_RB)/2 + 1))]
))
marker16_dot_fixed[, mag_scaled := round((mag - min(mag)) / pmax(0.01, max(mag) - min(mag)), 4), by = modality]

# 4.3 Fig. 1m: Merge BOTH "1st Intron" and "Other Intron" into "Intron"
d12  <- copy(as.data.table(f2_obj$dist_12))
bg12 <- d12[group_id == "Genome_Background"]
fg_groups <- c("A056_H3K4me3", "RB_H3K4me3", "A056_H3K27ac", "RB_H3K27ac",
               "A056_ATAC", "RB_ATAC", "A056_H3K27me3", "RB_H3K27me3")
feat_specs <- list(
  list(short = "Core Prom", cols = "Promoter (<=1kb)"),
  list(short = "5' UTR",    cols = "5' UTR"),
  list(short = "1st Exon",  cols = "1st Exon"),
  list(short = "Intron",    cols = c("1st Intron", "Other Intron")),
  list(short = "3' UTR",    cols = "3' UTR"),
  list(short = "Distal",    cols = "Distal Intergenic")
)
feat_rows <- list()
for (g in fg_groups) {
  r <- d12[group_id == g]
  for (fs in feat_specs) {
    pct_v <- sum(as.numeric(r[, fs$cols, with = FALSE]))
    bg_v  <- max(0.2, sum(as.numeric(bg12[, fs$cols, with = FALSE])))
    raw_f <- pct_v / bg_v
    feat_rows[[length(feat_rows) + 1L]] <- data.table(
      group_id     = g,
      feat         = fs$short,
      pct          = round(pct_v, 2),
      fold_enr     = round(pmin(5.5, raw_f), 4),
      raw_fold_enr = round(raw_f, 4)
    )
  }
}
feat_diag_dot_fixed <- rbindlist(feat_rows)

# 4.4 Fig. 1l & Fig. 2d: Fix paralog setorder bug, enrich H3K27me3 symbols, unclamped log2FC
disp_lookup <- deg_dt[, .(gene_id, deg_disp = display_name)]
volc_list <- list()
pk_strip_list <- list()
set.seed(20261126)

for (sh in c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3")) {
  d <- copy(all_diff_long[assay == sh & !is.na(log2FC_RB_vs_A056) & !is.na(padj)])
  d <- merge(d, disp_lookup, by = "gene_id", all.x = TRUE, sort = FALSE)
  min_p <- min(d$padj[d$padj > 0], na.rm = TRUE)
  if (!is.finite(min_p)) min_p <- 1e-30
  d[padj == 0, padj := min_p]
  d[, nLogP := pmin(35, -log10(padj))]
  d[, v_dir := fcase(
    padj < 0.05 & log2FC_RB_vs_A056 >=  0.585, "RB-up",
    padj < 0.05 & log2FC_RB_vs_A056 <= -0.585, "A056-up",
    default = "ns"
  )]
  d[, sym := fifelse(clean_sym_fn(Preferred_name), Preferred_name,
                     fifelse(clean_sym_fn(deg_disp), deg_disp, ""))]
  n_up_sh <- sum(d$v_dir == "RB-up")
  n_dn_sh <- sum(d$v_dir == "A056-up")

  # Rank strictly on FULL unsampled significant peaks by significance + effect size, deduplicating symbols
  d_sig <- d[v_dir != "ns"]
  d_ns  <- d[v_dir == "ns"]
  top_u3 <- d_sig[v_dir == "RB-up"   & nzchar(sym)][order(-nLogP, -abs(log2FC_RB_vs_A056))][!duplicated(sym)][1:min(.N, 3L)]
  top_d3 <- d_sig[v_dir == "A056-up" & nzchar(sym)][order(-nLogP, -abs(log2FC_RB_vs_A056))][!duplicated(sym)][1:min(.N, 3L)]

  d_ns_v <- if (nrow(d_ns) > 2200L) d_ns[sample(.N, 2200L)] else d_ns
  d_keep <- rbindlist(list(d_ns_v, d_sig))
  d_keep[, callout := ""]
  if (nrow(top_u3) > 0L) d_keep[match(top_u3$union_id, union_id), callout := top_u3$sym]
  if (nrow(top_d3) > 0L) d_keep[match(top_d3$union_id, union_id), callout := top_d3$sym]
  volc_list[[sh]] <- d_keep[, .(
    assay, union_id, gene_id, log2FC = round(log2FC_RB_vs_A056, 4),
    nLogP = round(nLogP, 4), padj, v_dir, callout, n_up = n_up_sh, n_dn = n_dn_sh
  )]

  # For Fig. 1l strip: top 2 RB-up & top 2 A056-up genuine hits by exact union_id, unclamped log2FC
  top_u2 <- top_u3[1:min(nrow(top_u3), 2L)]
  top_d2 <- top_d3[1:min(nrow(top_d3), 2L)]
  must_ids <- unique(c(top_u2$union_id, top_d2$union_id))
  sd_ns <- if (nrow(d_ns) > 700L) d_ns[sample(.N, 700L)] else d_ns
  sd_sig_pool <- d_sig[!union_id %in% must_ids]
  if (nrow(sd_sig_pool) > 1080L) sd_sig_pool <- sd_sig_pool[sample(.N, 1080L)]
  sd_out <- rbindlist(list(sd_ns, d_sig[union_id %in% must_ids], sd_sig_pool))
  sd_out[, callout := ""]
  if (nrow(top_u2) > 0L) sd_out[match(top_u2$union_id, union_id), callout := top_u2$sym]
  if (nrow(top_d2) > 0L) sd_out[match(top_d2$union_id, union_id), callout := top_d2$sym]
  pk_strip_list[[sh]] <- sd_out[, .(
    assay, feature_id = union_id, log2FC = round(log2FC_RB_vs_A056, 4),
    padj, v_dir, callout, n_up = n_up_sh, n_dn = n_dn_sh
  )]
}
diff_peak_volc_fixed <- rbindlist(volc_list)

# RNA-seq strip for Fig. 1l: select genuine top significant DEGs on FULL unsampled deg_dt by exact gene_id!
rna_full <- deg_dt[!is.na(padj) & !is.na(log2FoldChange), .(
  assay      = "RNA-seq",
  feature_id = gene_id,
  log2FC     = round(log2FoldChange, 4),
  padj       = padj,
  nLogP      = pmin(90, -log10(pmax(padj, 1e-300))),
  v_dir      = fcase(padj < 0.05 & log2FoldChange >= 1.0, "RB-up",
                     padj < 0.05 & log2FoldChange <= -1.0, "A056-up",
                     default = "ns"),
  sym        = fifelse(clean_sym_fn(display_name), display_name, "")
)]
n_rna_up <- sum(rna_full$v_dir == "RB-up")
n_rna_dn <- sum(rna_full$v_dir == "A056-up")
top_rna_u <- rna_full[v_dir == "RB-up"   & nzchar(sym)][order(-nLogP, -abs(log2FC))][!duplicated(sym)][1:2]
top_rna_d <- rna_full[v_dir == "A056-up" & nzchar(sym)][order(-nLogP, -abs(log2FC))][!duplicated(sym)][1:2]
must_rna  <- unique(c(top_rna_u$feature_id, top_rna_d$feature_id))

set.seed(20261126)
rna_ns_s  <- rna_full[v_dir == "ns"][sample(.N, min(.N, 900L))]
rna_sig_p <- rna_full[v_dir != "ns" & !feature_id %in% must_rna]
if (nrow(rna_sig_p) > 1196L) rna_sig_p <- rna_sig_p[sample(.N, 1196L)]
rna_s_out <- rbindlist(list(rna_ns_s, rna_full[feature_id %in% must_rna], rna_sig_p))
rna_s_out[, `:=`(callout = "", n_up = n_rna_up, n_dn = n_rna_dn)]
rna_s_out[match(top_rna_u$feature_id, feature_id), callout := top_rna_u$sym]
rna_s_out[match(top_rna_d$feature_id, feature_id), callout := top_rna_d$sym]

deg_strip_5assay_fixed <- rbindlist(c(
  list(rna_s_out[, .(assay, feature_id, log2FC, padj, v_dir, callout, n_up, n_dn)]),
  pk_strip_list
))
cat("  Verified genuine top callouts in fixed deg_strip_5assay:\n")
print(deg_strip_5assay_fixed[nzchar(callout)][order(assay, v_dir, padj)])

cat("\n==== [5/6] Fix TSV 16 Embedded Newlines & Export Missing Source TSVs ====\n")
lq2_fixed <- copy(as.data.table(lit_obj$lq2_asym))
lq2_fixed[, dom_trans := gsub("\\s*\\n\\s*", " ", as.character(dom_trans))]
dom_short_map <- c(
  "Stable Active"       = "A",
  "Opening (B -> A)"    = "B>A",
  "Compaction (A -> B)" = "A>B",
  "Stable Inactive"     = "B"
)
lq2_fixed[, dom_short := dom_short_map[dom_trans]]

# Update all targeted slots + aliases in lit_inspired_modules.rds
lit_obj$mod8_dot         <- mod8_dot_fixed
lit_obj$mod8_box         <- mod8_box_fixed
lit_obj$s2h_cand_dot     <- s2h_cand_dot
lit_obj$chr_div_mat      <- chr_div_mat_fixed
lit_obj$chr_div          <- chr_div_mat_fixed
lit_obj$marker16_dot     <- marker16_dot_fixed
lit_obj$feat_diag_dot    <- feat_diag_dot_fixed
lit_obj$feat_enrich      <- feat_diag_dot_fixed
lit_obj$diff_peak_volc   <- diff_peak_volc_fixed
lit_obj$deg_strip_5assay <- deg_strip_5assay_fixed
lit_obj$volc_5omics      <- deg_strip_5assay_fixed
lit_obj$lq2_asym         <- lq2_fixed
lit_obj$dom_trans        <- lq2_fixed
save_rds_atomic(lit_obj, CACHE_LIT)

# Re-export TSV 16 with 0 embedded newlines
write_tsv_xlsx(
  lq2_fixed,
  file.path(DIR_TAB3, "16_结构域压实与开放不对称沉默统计表"),
  sheet = "Domain_asymmetry"
)

# Export clean source TSV/XLSX tables for Fig. 1i, 1j, 1l, 1m and Fig. 2e
cre_dist_dt <- copy(as.data.table(lit_obj$cre_dist))
cre_dist_sum <- cre_dist_dt[, .(
  n_peaks       = .N,
  n_pCRE_le3kb  = sum(abs_dist <= 3000),
  pct_pCRE_le3kb= round(100 * mean(abs_dist <= 3000), 2),
  n_dCRE_gt3kb  = sum(abs_dist >  3000),
  pct_dCRE_gt3kb= round(100 * mean(abs_dist >  3000), 2),
  median_dist_bp= round(median(abs_dist), 1),
  iqr_dist_bp   = round(IQR(abs_dist), 1)
), by = .(genotype, assay)]

write_tsv_xlsx(
  cre_dist_dt,
  file.path(DIR_TAB1, "07_ATAC与H3K27ac距TSS双峰距离分布表"),
  sheet = "CRE_TSS_Distance_Full",
  extra_sheets = list("Summary_pCRE_vs_dCRE" = cre_dist_sum)
)
write_tsv_xlsx(
  chr_div_mat_fixed,
  file.path(DIR_TAB1, "08_十二条染色体六组学IgG校准分化矩阵表"),
  sheet = "Chr01_12_Divergence"
)
write_tsv_xlsx(
  deg_strip_5assay_fixed,
  file.path(DIR_TAB1, "10_五组学差异位点抖动条带图源数据表"),
  sheet = "Diff_Strip_5Assay"
)
write_tsv_xlsx(
  feat_diag_dot_fixed,
  file.path(DIR_TAB1, "11_四组学基因组精细元件富集倍数表"),
  sheet = "Feature_Enrichment"
)
write_tsv_xlsx(
  mod8_dot_fixed,
  file.path(DIR_TAB2, "14_八大生理模块跨五组学信号偏移汇总表"),
  sheet = "Module8_MultiOmics_Dot"
)

cat("\n==== [6/6] Self-Verification of All Updated Files & TSV Integrity ====\n")
tsv16_lines <- readLines(file.path(DIR_TAB3, "16_结构域压实与开放不对称沉默统计表.tsv"))
tsv16_read  <- fread(file.path(DIR_TAB3, "16_结构域压实与开放不对称沉默统计表.tsv"))
stopifnot(length(tsv16_lines) == 5L, nrow(tsv16_read) == 4L)
cat("  TSV 16 line count =", length(tsv16_lines), "| fread rows =", nrow(tsv16_read), "(PASS)\n")
cat("==== Phase 2 Stage 1 Data & Asset Fix Complete! ====\n")
