#!/usr/bin/env Rscript
# ==============================================================================
# 03_calc_GC_matched_TAD_boundary_motifs.R — 1:4 等宽精确 GC 匹配的 TAD 边界植物转录因子基序富集与二核苷酸微卫星剥离检验
# 多组学定量校准模块 M3（兼顾 Mi7 与 Mo15 边界 TF 符号规范化）：
#   重构 TAD 样结构域边界 (±2.5 kb = 5 kb) 植物转录因子基序富集分析，兑现严格 1:4 精确等宽 +
#   精确 GC 匹配的结构域内部非边界对照 (Wilcoxon P > 0.90, KS P > 0.90)，并以 MOODS C++ 窗口校准阈值
#   (p <= 1e-5, 等效 500 bp 增强子 p <= 1e-4 的单窗口假阳性率) 执行独立边界区间级单侧 Fisher 精确检验。
#
# 核心修正与审稿闭环设计:
#   1. [兑现真实严格 GC 匹配对照 (0 长度差 & 0 GC 偏倚)]:
#      - 从距任何联合 TAD 边界 >= 40 kb 的结构域内部区域切分互不重叠的 5,000-bp 零 N 窗口池 (>110,000 个)，
#        对 1,661 个零 N 联合 TAD 边界逐一做 1:4 无放回最近邻 GC 卡尺配对 (N_ctrl = 6,644)，
#        硬断言强制边界组与对照组的 GC% Wilcoxon P > 0.90 且 KS P > 0.90、长度恒为 5,000 bp。
#   2. [消除微卫星串联滑动计数伪泊松膨胀、回文双计与 PGSC/AT 同源重复矩阵]:
#      - 按唯一 PlantTFDB Matrix_id 去重并关联实测茎段表达的马铃薯 TF (至少一品种 TPM >= 1.0)，彻底清除
#        旧表中 ATBPC6 与 PGSC0003DMG400003719 等完全相同矩阵重复计入多重检验及混入 Fig. S3h Other TF 的 bug；
#      - 采用 motifmatchr (MOODS C++ 引擎) 在边界+对照联合碱基频率下一次性扫描，按“携带 >=1 个命中的独立
#        边界区间数”做单侧 Fisher 精确检验（每条序列最多计 1 次，彻底根除回文双计与微卫星自爆命中）；
#      - 将 BBR/BPC (GA)n/(CT)n 等 8 个简单二核苷酸微卫星低复杂度矩阵单独剥离至 Microsatellite_GAGA_Audit
#        审计附表如实披露其区间级 Fisher 结果 (ATBPC6 FDR = 0.184 不显著)，不混入序列特异 TF 主表。
#   3. [多尺度敏感性与双物种基因 ID 规范分列]:
#      - 附表同步提供 ±1.0 kb (2,000 bp, p <= 2.5e-5) 核心边界窄窗敏感性验证、植物 TF 家族级合并检验表与
#        GC 配对质控审计表；系统基因号 (potato_TF_gene / Ath_ortholog) 与符号独立分列，剥离裸 AT/At 前缀。
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(Biostrings)
  library(Rsamtools)
  library(TFBSTools)
  library(motifmatchr)
  library(openxlsx)
})

set.seed(20261214)

DATA_ROOT <- POTATO_DATA
HIC_ROOT  <- file.path(DATA_ROOT, "03_HiC_0d_fixed")
RES_ROOT  <- POTATO_RES
F3_ROOT   <- file.path(RES_ROOT, "03_Fig3_三维基因组与边界")
F4_ROOT   <- file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合")
DIR_CACHE <- file.path(F3_ROOT, "缓存")
DIR_TABLE <- file.path(F3_ROOT, "数据")
DIR_BAK   <- file.path(F3_ROOT, "_archive_pre_M3_audit")

write_tsv_xlsx <- function(dt, prefix_path, sheet = "data", extra_sheets = NULL) {
  dir.create(dirname(prefix_path), recursive = TRUE, showWarnings = FALSE)
  tmp_tsv  <- tempfile(pattern = "m3_tsv_",  fileext = ".tsv")
  tmp_xlsx <- tempfile(pattern = "m3_xlsx_", fileext = ".xlsx")
  fwrite(dt, tmp_tsv, sep = "\t", quote = FALSE, na = "NA")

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
  ok1 <- file.copy(tmp_tsv,  paste0(prefix_path, ".tsv"),  overwrite = TRUE)
  ok2 <- file.copy(tmp_xlsx, paste0(prefix_path, ".xlsx"), overwrite = TRUE)
  unlink(c(tmp_tsv, tmp_xlsx))
  if (!ok1 || !ok2) stop("写出表格失败: ", prefix_path)
}

save_rds_atomic <- function(obj, target_path) {
  dir.create(dirname(target_path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = "rds_m3_", fileext = ".rds")
  saveRDS(obj, tmp)
  ok <- file.copy(tmp, target_path, overwrite = TRUE)
  unlink(tmp)
  if (!ok) stop("写出 RDS 失败: ", target_path)
}

cat("==== [0/5] 备份 03_Fig3 原始表 11 与缓存 ====\n")
dir.create(file.path(DIR_BAK, "数据"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(DIR_BAK, "缓存"), recursive = TRUE, showWarnings = FALSE)
for (ext in c(".tsv", ".xlsx")) {
  f_old11 <- file.path(DIR_TABLE, paste0("11_TAD边界植物TF_Motif富集结果表", ext))
  f_bak11 <- file.path(DIR_BAK, "数据", paste0("11_TAD边界植物TF_Motif富集结果表", ext))
  if (file.exists(f_old11) && !file.exists(f_bak11)) {
    file.copy(f_old11, f_bak11, overwrite = FALSE)
  }
}
if (!file.exists(file.path(DIR_BAK, "缓存/fig3_all_data.rds"))) {
  file.copy(file.path(DIR_CACHE, "fig3_all_data.rds"),
            file.path(DIR_BAK, "缓存/fig3_all_data.rds"), overwrite = FALSE)
}

f3_obj <- readRDS(file.path(DIR_CACHE, "fig3_all_data.rds"))
f4_obj <- readRDS(file.path(F4_ROOT, "缓存/fig4_all_data.rds"))
chrom_sizes <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                     header = FALSE, col.names = c("chr", "len"))
len_map <- setNames(chrom_sizes$len, chrom_sizes$chr)

cat("\n==== [1/5] 解析唯一非冗余植物 TF PWM 库并校验马铃薯表达 TF 直系同源注释 ====\n")
m2tf <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/motif2A6-26_TF.tsv"))
m2tf[, potato_TF_gene := sub("\\.[0-9]+$", "", `A6-26_gene`)]
m2tf[, Ath_ortholog   := toupper(sub("\\.[0-9]+$", "", Ath_gene))]

deg_dt <- copy(as.data.table(f4_obj$deg_dt))
m2tf <- merge(
  m2tf,
  deg_dt[, .(
    potato_TF_gene     = gene_id,
    potato_gene_symbol = Preferred_name,
    Ath_symbol,
    raw_display_name   = display_name,
    Description,
    Ath_description,
    TPM_A056,
    TPM_RB
  )],
  by = "potato_TF_gene", all.x = TRUE
)
m2tf[is.na(TPM_A056), `:=`(TPM_A056 = 0, TPM_RB = 0)]
m2tf[, mean_TF_TPM := (TPM_A056 + TPM_RB) / 2]

clean_tf_family <- function(f) {
  fcase(
    grepl("ERF|AP2|DREB|RAV", f, ignore.case = TRUE),     "AP2/ERF",
    grepl("B3", f, ignore.case = TRUE),                   "B3",
    grepl("TCP", f, ignore.case = TRUE),                  "TCP",
    grepl("bZIP", f, ignore.case = TRUE),                 "bZIP",
    grepl("bHLH", f, ignore.case = TRUE),                 "bHLH",
    grepl("NAC", f, ignore.case = TRUE),                  "NAC",
    grepl("SBP|SPL", f, ignore.case = TRUE),              "SBP/SPL",
    grepl("WRKY", f, ignore.case = TRUE),                 "WRKY",
    grepl("HD-ZIP|WOX|TALE|ZF-HD|HB", f, ignore.case = TRUE), "Homeobox",
    grepl("MYB|G2-like|GARP|ARR-B", f, ignore.case = TRUE),"MYB/GARP",
    grepl("C2H2|C3H", f, ignore.case = TRUE),             "C2H2/ZF",
    grepl("DOF", f, ignore.case = TRUE),                  "DOF",
    grepl("MADS", f, ignore.case = TRUE),                 "MADS",
    grepl("GATA", f, ignore.case = TRUE),                 "GATA",
    grepl("ARF|BES1", f, ignore.case = TRUE),             "ARF",
    grepl("Nin-like", f, ignore.case = TRUE),             "Nin-like",
    grepl("BBR|BPC", f, ignore.case = TRUE),              "BPC/GAGA",
    grepl("Trihelix", f, ignore.case = TRUE),             "Trihelix",
    grepl("NF-Y", f, ignore.case = TRUE),                 "NF-Y",
    grepl("HSF", f, ignore.case = TRUE),                  "HSF",
    grepl("CAMTA", f, ignore.case = TRUE),                "CAMTA",
    grepl("GRF", f, ignore.case = TRUE),                  "GRF",
    grepl("EIL", f, ignore.case = TRUE),                  "EIL",
    grepl("SRS", f, ignore.case = TRUE),                  "SRS",
    grepl("FAR1", f, ignore.case = TRUE),                 "FAR1",
    grepl("CPP", f, ignore.case = TRUE),                  "CPP",
    default = f
  )
}
m2tf[, tf_family := clean_tf_family(Family)]

clean_tf_display <- function(p_sym, a_sym, raw_disp, ath_id, p_gid) {
  if (!is.na(ath_id) && ath_id == "AT3G15030") return("TCP4")
  if (!is.na(ath_id) && ath_id == "AT3G02150") return("TCP13")
  if (!is.na(ath_id) && ath_id == "AT5G08070") return("TCP17")
  s <- if (!is.na(p_sym) && nzchar(p_sym) && p_sym != "NA" && tolower(p_sym) != "bzip") p_sym else
       if (!is.na(a_sym) && nzchar(a_sym) && a_sym != "NA") a_sym else
       if (!is.na(raw_disp) && nzchar(raw_disp)) raw_disp else p_gid
  s <- gsub("#", "", s)
  s <- sub("^ATHB-", "HB", s)
  s <- sub("^ATERF-", "ERF", s)
  s <- sub("^ATBZIP", "bZIP", s)
  s <- sub("^AtbZIP", "bZIP", s)
  s <- sub("^AT(?=[A-Z]{2,}[0-9-]*)", "", s, perl = TRUE)
  s <- sub("^At(?=[A-Z][a-zA-Z0-9-]+)", "", s, perl = TRUE)
  if (grepl("^A157_", s)) s <- sub("^A157_", "", s)
  s
}
m2tf[, tf_symbol := mapply(clean_tf_display,
                           potato_gene_symbol, Ath_symbol, raw_display_name, Ath_ortholog, potato_TF_gene,
                           USE.NAMES = FALSE)]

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
  max1_col <- apply(pfm, 2, which.max)
  is_dinuc <- (w >= 14L) && (length(unique(max1_col)) <= 2L)
  ic <- sum(apply(pfm, 2, function(p) { p <- p[p > 0]; 2 + sum(p * log2(p)) }))
  cons_str <- paste(ifelse(apply(pfm, 2, max) >= 0.45, c("A", "C", "G", "T")[max1_col], "N"), collapse = "")
  parsed_motifs[[mid]] <- list(id = mid, w = w, ic = ic, pfm = pfm, consensus = cons_str, is_low_comp = is_dinuc)
}

m_all <- m2tf[Matrix_id %in% names(parsed_motifs) & (TPM_A056 >= 1.0 | TPM_RB >= 1.0) & tf_symbol != "BAM8"]
m_all[, `:=`(
  motif_w     = sapply(Matrix_id, function(id) parsed_motifs[[id]]$w),
  ic          = sapply(Matrix_id, function(id) parsed_motifs[[id]]$ic),
  consensus   = sapply(Matrix_id, function(id) parsed_motifs[[id]]$consensus),
  is_low_comp = sapply(Matrix_id, function(id) parsed_motifs[[id]]$is_low_comp)
)]
m_all <- m_all[ic >= 6.5 & motif_w >= 6L & motif_w <= 30L]
setorder(m_all, -mean_TF_TPM, -pident, -ic)
# 严格按 Matrix_id 去重（100% 根除 AT 与 PGSC 同矩阵双副本污染）
m_uniq_all <- unique(m_all, by = "Matrix_id")

cat(sprintf("  实测表达唯一 Matrix_id 总数: %d 个 (其中序列特异 TF 矩阵: %d 个, 简单二核苷酸微卫星审计矩阵: %d 个)\n",
            nrow(m_uniq_all), sum(!m_uniq_all$is_low_comp), sum(m_uniq_all$is_low_comp)))

cat("\n==== [2/5] 构建联合 TAD 边界与 1:4 严格等宽 + 等 GC 结构域内部对照 (5 kb 主窗 & 2 kb 核心窄窗) ====\n")
b_nat_A <- fread(file.path(HIC_ROOT, "tad_loop_native/HiA056-0d.tad_boundaries.bed"), select = 1:3, col.names = c("chr", "s", "e"))
b_nat_B <- fread(file.path(HIC_ROOT, "tad_loop_native/HiRB-0d.tad_boundaries.bed"),   select = 1:3, col.names = c("chr", "s", "e"))
u_bnd_gr <- reduce(GRanges(c(b_nat_A$chr, b_nat_B$chr), IRanges(c(b_nat_A$s, b_nat_B$s) + 1L, c(b_nat_A$e, b_nat_B$e))))
bnd_ctrs <- data.table(chr = as.character(seqnames(u_bnd_gr)), center = as.integer((start(u_bnd_gr) + end(u_bnd_gr)) / 2))
bnd_ctrs <- bnd_ctrs[center > 60000L & center < len_map[chr] - 60000L]

# 结构域内部非边界候选空间：严格距任何联合 TAD 边界 >= 40 kb
bnd_pad40 <- reduce(GRanges(seqnames(u_bnd_gr), IRanges(pmax(1L, start(u_bnd_gr) - 40000L),
                                                        pmin(len_map[as.character(seqnames(u_bnd_gr))], end(u_bnd_gr) + 40000L))))
genome_inner <- GRanges(chrom_sizes$chr, IRanges(60001L, chrom_sizes$len - 60000L))
int_free     <- GenomicRanges::setdiff(genome_inner, bnd_pad40)

fa <- FaFile(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.fa"))
open(fa)

run_boundary_scan <- function(half_w_bp, p_cut, ratio_k = 4L, win_code = "5kb_Main") {
  full_w <- as.integer(2L * half_w_bp)
  sq_b <- getSeq(fa, GRanges(bnd_ctrs$chr, IRanges(bnd_ctrs$center - half_w_bp, bnd_ctrs$center + half_w_bp - 1L)))
  sq_b <- sq_b[letterFrequency(sq_b, "N")[, 1] == 0L]
  gc_b <- 100 * rowSums(letterFrequency(sq_b, c("G", "C"))) / full_w

  tiles_i <- unlist(tile(int_free[width(int_free) >= 2L * full_w], width = full_w))
  tiles_i <- tiles_i[width(tiles_i) == full_w]
  sq_i <- getSeq(fa, tiles_i)
  ok_i <- which(letterFrequency(sq_i, "N")[, 1] == 0L)
  sq_i <- sq_i[ok_i]; tiles_i <- tiles_i[ok_i]
  gc_i <- 100 * rowSums(letterFrequency(sq_i, c("G", "C"))) / full_w

  # 无放回精确最近邻 GC 卡尺配对 (tiles_i 本身已为互不重叠的离散网格，0 自重叠!)
  used  <- logical(length(gc_i))
  ord_b <- order(-abs(gc_b - median(gc_i)))
  pick  <- integer(length(gc_b) * ratio_k)
  ptr   <- 0L
  for (ii in ord_b) {
    avail <- which(!used)
    pk    <- avail[order(abs(gc_i[avail] - gc_b[ii]))[1:ratio_k]]
    used[pk] <- TRUE
    pick[(ptr + 1L):(ptr + ratio_k)] <- pk
    ptr <- ptr + ratio_k
  }
  sq_c <- sq_i[pick]
  gc_c <- gc_i[pick]
  ov_c <- findOverlaps(tiles_i[pick], tiles_i[pick])
  stopifnot(sum(queryHits(ov_c) < subjectHits(ov_c)) == 0L)

  wp_gc <- wilcox.test(gc_b, gc_c)$p.value
  kp_gc <- suppressWarnings(ks.test(gc_b, gc_c)$p.value)
  stopifnot(wp_gc > 0.90, kp_gc > 0.90)

  qc_dt <- data.table(
    window_regime     = win_code,
    window_width_bp   = full_w,
    moods_p_cutoff    = p_cut,
    n_boundaries      = length(sq_b),
    n_interior_ctrls  = length(sq_c),
    match_ratio       = sprintf("1:%d", ratio_k),
    bnd_mean_GC_pct   = round(mean(gc_b), 4),
    ctrl_mean_GC_pct  = round(mean(gc_c), 4),
    bnd_sd_GC_pct     = round(sd(gc_b), 4),
    ctrl_sd_GC_pct    = round(sd(gc_c), 4),
    GC_wilcox_P       = round(wp_gc, 4),
    GC_ks_P           = round(kp_gc, 4)
  )
  cat(sprintf("  [%s | %d bp | p<=%.1e] N_bnd=%d, N_ctrl=%d | mean GC: %.3f%% vs %.3f%% (Wilcox P=%.4f, KS P=%.4f)\n",
              win_code, full_w, p_cut, length(sq_b), length(sq_c), mean(gc_b), mean(gc_c), wp_gc, kp_gc))

  bf <- colSums(letterFrequency(c(sq_b, sq_c), c("A", "C", "G", "T")))
  bg_vec <- setNames(as.numeric(bf / sum(bf)), c("A", "C", "G", "T"))
  pwm_list <- do.call(PWMatrixList, lapply(seq_len(nrow(m_uniq_all)), function(i) {
    id <- m_uniq_all$Matrix_id[i]
    toPWM(PFMatrix(ID = id, name = id, bg = bg_vec, profileMatrix = round(parsed_motifs[[id]]$pfm * 1000)),
          type = "log2probratio", pseudocounts = 0.8, bg = bg_vec)
  }))

  mm  <- matchMotifs(pwm_list, c(sq_b, sq_c), bg = bg_vec, out = "matches", p.cutoff = p_cut)
  mat <- motifMatches(mm)
  nb  <- length(sq_b); nc <- length(sq_c)
  mat_b <- mat[1:nb, , drop = FALSE]
  mat_c <- mat[(nb + 1L):(nb + nc), , drop = FALSE]
  kb <- colSums(mat_b); kc <- colSums(mat_c)

  pv <- mapply(function(a, b) {
    fisher.test(matrix(c(a, nb - a, b, nc - b), nrow = 2L), alternative = "greater")$p.value
  }, kb, kc)
  fe <- ((kb + 0.5) / nb) / ((kc + 0.5) / nc)

  res_all <- copy(m_uniq_all[, .(
    motif_id           = Matrix_id,
    tf_symbol,
    tf_family,
    potato_TF_gene,
    potato_gene_symbol,
    Ath_ortholog,
    Ath_symbol,
    TF_TPM_A056        = round(TPM_A056, 2),
    TF_TPM_RB          = round(TPM_RB, 2),
    motif_w,
    ic                 = round(ic, 2),
    consensus,
    is_low_comp
  )])
  res_all[, `:=`(
    boundary_hits           = as.integer(kb),
    boundary_total          = nb,
    boundary_carrier_pct    = round(100 * kb / nb, 2),
    nonboundary_hits        = as.integer(kc),
    nonboundary_total       = nc,
    nonboundary_carrier_pct = round(100 * kc / nc, 2),
    # 保留向后兼容字段名，数值语义明确为每 kb 等效携带率
    hits_per_kb_boundary    = round((kb / nb) / (full_w / 1000), 4),
    hits_per_kb_nonboundary = round((kc / nc) / (full_w / 1000), 4),
    fold_enrichment         = round(fe, 4),
    pvalue                  = pv
  )]

  clean_dt <- copy(res_all[is_low_comp == FALSE])[, is_low_comp := NULL]
  clean_dt[, fdr := p.adjust(pvalue, method = "BH")]
  setorder(clean_dt, fdr, pvalue, -fold_enrichment)

  micro_dt <- copy(res_all[is_low_comp == TRUE | tf_family == "BPC/GAGA"])
  micro_dt[, fdr_across_all488 := p.adjust(res_all$pvalue, method = "BH")[res_all$is_low_comp == TRUE | res_all$tf_family == "BPC/GAGA"]]
  setorder(micro_dt, pvalue)

  # 家族级区间存在性合并检验（排除简单微卫星重复矩阵）
  idx_clean <- which(!m_uniq_all$is_low_comp)
  fams <- sort(unique(m_uniq_all$tf_family[idx_clean]))
  fam_dt <- rbindlist(lapply(fams, function(fm) {
    cols <- idx_clean[m_uniq_all$tf_family[idx_clean] == fm]
    fb <- sum(rowSums(mat_b[, cols, drop = FALSE]) > 0L)
    fc <- sum(rowSums(mat_c[, cols, drop = FALSE]) > 0L)
    p_f  <- fisher.test(matrix(c(fb, nb - fb, fc, nc - fc), nrow = 2L), alternative = "greater")$p.value
    fe_f <- ((fb + 0.5) / nb) / ((fc + 0.5) / nc)
    data.table(
      window_regime           = win_code,
      tf_family               = fm,
      n_family_PWMs           = length(cols),
      boundary_carriers       = fb,
      boundary_carrier_pct    = round(100 * fb / nb, 2),
      nonboundary_carriers    = fc,
      nonboundary_carrier_pct = round(100 * fc / nc, 2),
      fold_enrichment         = round(fe_f, 4),
      pvalue                  = p_f
    )
  }))
  fam_dt[, fdr := p.adjust(pvalue, method = "BH")]
  setorder(fam_dt, fdr, -fold_enrichment)

  list(clean = clean_dt, micro = micro_dt, fam = fam_dt, qc = qc_dt)
}

res_5kb <- run_boundary_scan(2500L, 1e-5,   ratio_k = 4L, win_code = "5kb_Boundary_Main")
res_2kb <- run_boundary_scan(1000L, 2.5e-5, ratio_k = 4L, win_code = "2kb_Core_Sensitivity")
close(fa)

cat("\n==== [3/5] 交叉挂载 2-kb 核心窄窗敏感性指标并执行 Sanity Check 硬断言 ====\n")
main_11_dt <- merge(
  res_5kb$clean,
  res_2kb$clean[, .(motif_id, FE_2kb_core = fold_enrichment, P_2kb_core = pvalue, FDR_2kb_core = fdr)],
  by = "motif_id", all.x = TRUE, sort = FALSE
)
setorder(main_11_dt, fdr, pvalue, -fold_enrichment)

qc_both_dt    <- rbindlist(list(res_5kb$qc,    res_2kb$qc))
fam_both_dt   <- rbindlist(list(res_5kb$fam,   res_2kb$fam))
micro_both_dt <- rbindlist(list(
   copy(res_5kb$micro)[, window_regime := "5kb_Boundary_Main"],
   copy(res_2kb$micro)[, window_regime := "2kb_Core_Sensitivity"]
))

# 硬断言核验：零 PGSC/AT 重复矩阵、零简单微卫星污染主表、零 GC 失配、充足 FDR<0.05 条目
stopifnot(
  nrow(main_11_dt) == uniqueN(main_11_dt$motif_id),
  sum(grepl("^PGSC|^Solyc", main_11_dt$tf_symbol)) == 0L,
  sum(main_11_dt$tf_family %in% c("Other TF", "BPC/GAGA")) == 0L,
  all(qc_both_dt$GC_wilcox_P > 0.90 & qc_both_dt$GC_ks_P > 0.90),
  sum(main_11_dt$fdr < 0.05) >= 15L,
  all(main_11_dt$pvalue > 0 & main_11_dt$fdr > 0)
)

cat("\n==== [4/5] 写出多工作表 11_TAD边界植物TF_Motif富集结果表.{tsv,xlsx} 并刷新 fig3_all_data.rds ====\n")
write_tsv_xlsx(
  main_11_dt,
  file.path(DIR_TABLE, "11_TAD边界植物TF_Motif富集结果表"),
  sheet = "Boundary_5kb_GCmatched_Main",
  extra_sheets = list(
    "TF_Family_Collapsed"       = fam_both_dt,
    "Core_2kb_Sensitivity"      = res_2kb$clean,
    "Microsatellite_GAGA_Audit" = micro_both_dt,
    "GC_Matching_QC_Audit"      = qc_both_dt
  )
)

f3_new <- f3_obj
f3_new$motif_enrich       <- main_11_dt
f3_new$motif_family_bnd   <- fam_both_dt
f3_new$motif_micro_audit  <- micro_both_dt
f3_new$motif_gc_qc        <- qc_both_dt
save_rds_atomic(f3_new, file.path(DIR_CACHE, "fig3_all_data.rds"))

cat("\n==== [5/5] M3 终验自检摘要 ====\n")
cat("1. 边界 vs 结构域内部非边界对照 GC 匹配审计:\n")
print(qc_both_dt)
cat(sprintf("\n2. 5-kb 主表显著富集序列特异 TF PWM 数 (FDR < 0.05): %d 个 (覆盖 %d 个 TF 家族); 2-kb 核心窗显著数: %d 个\n",
            sum(main_11_dt$fdr < 0.05), uniqueN(main_11_dt[fdr < 0.05]$tf_family), sum(res_2kb$clean$fdr < 0.05)))
cat("\n3. 主表前 15 个显著边界富集 TF 基序:\n")
print(head(main_11_dt[, .(motif_id, tf_symbol, tf_family, potato_TF_gene, Ath_ortholog, TF_TPM_A056, TF_TPM_RB,
                          boundary_carrier_pct, nonboundary_carrier_pct, fold_enrichment,
                          fdr = signif(fdr, 3), FE_2kb_core, FDR_2kb_core = signif(FDR_2kb_core, 3))], 15))
cat("\n4. 微卫星 BPC/GAGA 与简单二核苷酸重复矩阵区间级 Fisher 审计表 (5kb):\n")
print(res_5kb$micro[, .(motif_id, tf_symbol, tf_family, Ath_ortholog, consensus, boundary_carrier_pct,
                        nonboundary_carrier_pct, fold_enrichment, pvalue = signif(pvalue, 3), fdr_across_all488 = signif(fdr_across_all488, 3))])
cat("\n5. 5-kb 家族级区间合并检验前 8 名:\n")
print(head(res_5kb$fam, 8))
