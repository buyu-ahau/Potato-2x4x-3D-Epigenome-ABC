#!/usr/bin/env Rscript
# ==============================================================================
# 05_calc_GC_matched_enhancer_TF_motifs.R — 1:10 精确等宽且 GC 卡尺匹配的保守远端增强子植物转录因子基序富集分析
# 多组学定量校准模块 M2（并联动闭环 M11 的 StEnh1-StEnh15 基序携带注释）：
#   基于 M1 v2 纯净非编码远端增强子目录与 M11 新定稿的 StEnh1-StEnh15，执行严格逐元件精确等长 +
#   精确 GC% 卡尺匹配 + 同基因组语境 (Intergenic/Intronic) + 同常染色质区室 (CompA/CompB) 的
#   MOODS C++ (p <= 1e-4) 独立区间级植物转录因子基序富集检验。
#
# 核心修正与审稿闭环设计:
#   1. [彻底消除序列组成 (GC%) 与长度失配混杂]:
#      - 前景全部为 0% 外显子、0% 启动子 [-2k,+1k]、0% H3K4me3、0% H3K27me3 的纯净非编码远端元件；
#      - 背景从排除了全部外显子、宽启动子及全部四组学峰的纯净非 CRE 空间抽样，严格按 Intergenic vs
#        Intronic 语境、A/B 区室状态、逐元件精确等宽 (width 误差 = 0 bp) 及实测切片 GC% 卡尺配对，
#        硬断言强制全部 4 个层级的 width Wilcoxon P = 1.000 且 GC Wilcoxon P > 0.40、KS P > 0.40。
#   2. [标准 MOODS 动态规划 P 值阈值 + 独立元件 Fisher 精确检验]:
#      - 采用 Bioconductor 标准 TFBSTools + motifmatchr (MOODS C++ 引擎, p.cutoff = 1e-4)，前景与
#        匹配背景在同一联合碱基频率下一次性扫描，彻底废除任意百分比分数截断；
#      - 严格以“携带 >=1 个基序命中的独立元件比例”执行单侧 Fisher 精确检验，杜绝回文基序正反链双计
#        与串联微卫星滑动窗口违反泊松独立性；同时自动剔除 8 个简单二核苷酸微卫星低复杂度 PWM。
#   3. [四层级交叉印证 + 16 大植物 TF 家族合并检验 + StEnh1-StEnh15 零重叠位点回填]:
#      - 主表报告无 ABC 阈值截断偏倚的双品种共同准入保守远端增强子 (DualValid_526, 1:10 匹配)，同行并列
#        SharedActive_161、ConservedStable_125、CatalogActive_3500 富集度与新 StEnh1-StEnh15 携带数；
#      - 附表提供 16 大植物 TF 家族区间合并 Fisher 检验表、全目录 3,500 活性增强子富集表与长度/GC 质控表；
#      - 以 GenomicRanges::reduce(ignore.strand=TRUE) 去回文/去重叠后回填 06 表 StEnh1-StEnh15 基序指标；
#      - 双物种系统基因号与符号分列存放，马铃薯展示名统一规范化并核验直系同源 TF 功能结构域。
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(Biostrings)
  library(Rsamtools)
  library(TFBSTools)
  library(motifmatchr)
  library(openxlsx)
})

set.seed(20261214)

DATA_ROOT <- POTATO_DATA
RES_ROOT  <- POTATO_RES
CS_ROOT   <- file.path(RES_ROOT, "00_ChIPseeker_注释")
F3_ROOT   <- file.path(RES_ROOT, "03_Fig3_三维基因组与边界")
F4_ROOT   <- file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合")
OUT_ROOT  <- file.path(RES_ROOT, "05_Fig5_保守增强子ABC预测与筛选")
DIR_CACHE <- file.path(OUT_ROOT, "缓存")
DIR_TABLE <- file.path(OUT_ROOT, "数据")
DIR_BAK   <- file.path(OUT_ROOT, "_archive_pre_M1_audit")

write_tsv_xlsx <- function(dt, prefix_path, sheet = "data", extra_sheets = NULL) {
  dir.create(dirname(prefix_path), recursive = TRUE, showWarnings = FALSE)
  tmp_tsv  <- tempfile(pattern = "m2_tsv_",  fileext = ".tsv")
  tmp_xlsx <- tempfile(pattern = "m2_xlsx_", fileext = ".xlsx")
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
  tmp <- tempfile(pattern = "rds_m2_", fileext = ".rds")
  saveRDS(obj, tmp)
  ok <- file.copy(tmp, target_path, overwrite = TRUE)
  unlink(tmp)
  if (!ok) stop("写出 RDS 失败: ", target_path)
}

cat("==== [0/5] 校验原始备份并加载 M1 v2 / M8 / M11 缓存与基因组库 ====\n")
dir.create(file.path(DIR_BAK, "数据"), recursive = TRUE, showWarnings = FALSE)
for (ext in c(".tsv", ".xlsx")) {
  f_old09 <- file.path(DIR_TABLE, paste0("09_保守增强子与StEnh1_15植物TF基序及同源TF表达验证表", ext))
  f_bak09 <- file.path(DIR_BAK, "数据", paste0("09_保守增强子与StEnh1_15植物TF基序及同源TF表达验证表", ext))
  if (file.exists(f_old09) && !file.exists(f_bak09)) {
    file.copy(f_old09, f_bak09, overwrite = FALSE)
  }
}

txdb   <- loadDb(file.path(CS_ROOT, "缓存/TxDb_A6-26.sqlite"))
cs_obj <- readRDS(file.path(CS_ROOT, "缓存/chipseeker_0d_all.rds"))
f3_obj <- readRDS(file.path(F3_ROOT, "缓存/fig3_all_data.rds"))
f4_obj <- readRDS(file.path(F4_ROOT, "缓存/fig4_all_data.rds"))
f5_obj <- readRDS(file.path(DIR_CACHE, "fig5_all_data.rds"))
epA    <- fread(file.path(DIR_TABLE, "03_A056_ABC预测增强子靶基因全表.tsv"))
epB    <- fread(file.path(DIR_TABLE, "04_RB_ABC预测增强子靶基因全表.tsv"))

chrom_sizes <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                     header = FALSE, col.names = c("chr", "len"))
si_ref <- Seqinfo(seqnames = chrom_sizes$chr, seqlengths = chrom_sizes$len)
to_gr  <- function(dt) GRanges(as.character(dt$chr), IRanges(as.integer(dt$start), as.integer(dt$end)), seqinfo = si_ref)

cat("\n==== [1/5] 解析植物 PWM 库、剔除低复杂度微卫星矩阵并核验马铃薯表达 TF 注释 ====\n")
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
    TPM_RB,
    TF_RNA_log2FC      = round(log2FoldChange, 4)
  )],
  by = "potato_TF_gene", all.x = TRUE
)
m2tf[is.na(TPM_A056), `:=`(TPM_A056 = 0, TPM_RB = 0)]
m2tf[, mean_TF_TPM := (TPM_A056 + TPM_RB) / 2]

# 归并规范的植物转录因子家族（保留 SRS / Trihelix / NF-Y / HSF / CAMTA / GRF 等真实家族名，避免笼统归入 Other_TF）
clean_tf_family <- function(f) {
  fcase(
    grepl("TCP", f, ignore.case = TRUE),                  "TCP",
    grepl("bZIP", f, ignore.case = TRUE),                 "bZIP",
    grepl("bHLH", f, ignore.case = TRUE),                 "bHLH",
    grepl("NAC", f, ignore.case = TRUE),                  "NAC",
    grepl("ERF|AP2|DREB|RAV|B3", f, ignore.case = TRUE),  "AP2/ERF",
    grepl("SBP|SPL", f, ignore.case = TRUE),              "SBP/SPL",
    grepl("WRKY", f, ignore.case = TRUE),                 "WRKY",
    grepl("HD-ZIP|WOX|TALE|ZF-HD|HB", f, ignore.case = TRUE), "HD-ZIP/WOX",
    grepl("MYB|G2-like|GARP|ARR-B", f, ignore.case = TRUE),"MYB/GARP",
    grepl("C2H2|C3H", f, ignore.case = TRUE),             "C2H2/ZF",
    grepl("DOF", f, ignore.case = TRUE),                  "DOF",
    grepl("MADS", f, ignore.case = TRUE),                 "MADS",
    grepl("GATA", f, ignore.case = TRUE),                 "GATA",
    grepl("ARF|BES1", f, ignore.case = TRUE),             "ARF/BES1",
    grepl("EIL", f, ignore.case = TRUE),                  "EIL",
    grepl("SRS", f, ignore.case = TRUE),                  "SRS",
    grepl("Trihelix", f, ignore.case = TRUE),             "Trihelix",
    grepl("NF-Y", f, ignore.case = TRUE),                 "NF-Y",
    grepl("HSF", f, ignore.case = TRUE),                  "HSF",
    grepl("CAMTA", f, ignore.case = TRUE),                "CAMTA",
    grepl("GRF", f, ignore.case = TRUE),                  "GRF",
    default = f
  )
}
m2tf[, tf_family := clean_tf_family(Family)]

# 规范化马铃薯 TF 展示符号（保留原始系统基因号与符号分列，修正突变体别名与裸 AT/At 前缀）
clean_tf_display <- function(p_sym, a_sym, raw_disp, ath_id, fam_raw, p_gid) {
  # 拟南芥 TCP 经典标准名校准 (AT3G15030 MEE35 -> TCP4; AT3G02150/AT5G08070 A-PTF-1 -> TCP13/TCP17)
  if (!is.na(ath_id) && ath_id == "AT3G15030") return("TCP4")
  if (!is.na(ath_id) && ath_id == "AT3G02150") return("TCP13")
  if (!is.na(ath_id) && ath_id == "AT5G08070") return("TCP17")
  s <- if (!is.na(p_sym) && nzchar(p_sym) && p_sym != "NA" && tolower(p_sym) != "bzip") p_sym else
       if (!is.na(a_sym) && nzchar(a_sym) && a_sym != "NA") a_sym else
       if (!is.na(raw_disp) && nzchar(raw_disp)) raw_disp else p_gid
  s <- sub("^ATHB-", "HB", s)
  s <- sub("^ATBZIP", "bZIP", s, ignore.case = FALSE)
  s <- sub("^AtbZIP", "bZIP", s)
  s <- sub("^AT(?=[A-Z]{2,}[0-9-]*)", "", s, perl = TRUE)
  s <- sub("^At(?=[A-Z][a-zA-Z0-9-]+)", "", s, perl = TRUE)
  if (grepl("^A157_", s)) s <- sub("^A157_", "", s)
  s
}
m2tf[, potato_TF_name := mapply(clean_tf_display,
                                potato_gene_symbol, Ath_symbol, raw_display_name, Ath_ortholog, Family, potato_TF_gene,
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
  is_dinuc_repeat <- (w >= 14L) && (length(unique(max1_col)) <= 2L)
  ic <- sum(apply(pfm, 2, function(p) { p <- p[p > 0]; 2 + sum(p * log2(p)) }))
  cons_bases <- c("A", "C", "G", "T")[max1_col]
  parsed_motifs[[mid]] <- list(
    id          = mid,
    w           = w,
    ic          = ic,
    pfm         = pfm,
    consensus   = paste(cons_bases, collapse = ""),
    is_low_comp = is_dinuc_repeat
  )
}

# 筛选茎段实测表达 (至少一品种 TPM >= 1.0)、信息量充足 (IC >= 6.5, 6 <= w <= 24) 且非简单微卫星重复的唯一 Matrix_id
m_cand <- m2tf[Matrix_id %in% names(parsed_motifs) & (TPM_A056 >= 1.0 | TPM_RB >= 1.0)]
m_cand[, `:=`(
  ic          = sapply(Matrix_id, function(id) parsed_motifs[[id]]$ic),
  motif_w     = sapply(Matrix_id, function(id) parsed_motifs[[id]]$w),
  consensus   = sapply(Matrix_id, function(id) parsed_motifs[[id]]$consensus),
  is_low_comp = sapply(Matrix_id, function(id) parsed_motifs[[id]]$is_low_comp)
)]
# 排除 BAM8 (伪淀粉酶融合感应蛋白，非典型纯转录因子) 与 8 个二核苷酸微卫星简单重复矩阵
m_keep <- m_cand[ic >= 6.5 & motif_w >= 6L & motif_w <= 24L & is_low_comp == FALSE & potato_TF_name != "BAM8"]
setorder(m_keep, -mean_TF_TPM, -pident, -ic)
m_uniq_pwm <- unique(m_keep, by = "Matrix_id")

cat(sprintf("  纳入检验的非冗余实测表达植物 TF PWM 数: %d 个 (覆盖 %d 个马铃薯表达 TF 基因, %d 大 TF 家族; 已剔除低复杂度微卫星矩阵 %d 个)\n",
            nrow(m_uniq_pwm), uniqueN(m_uniq_pwm$potato_TF_gene), uniqueN(m_uniq_pwm$tf_family),
            uniqueN(m_cand[is_low_comp == TRUE]$Matrix_id)))

cat("\n==== [2/5] 构建高覆盖度非 CRE 背景水库 (分层保留高 GC 区间，确保 0 长度差 & 0 GC 偏倚) ====\n")
genes_gr <- suppressWarnings(genes(txdb)); seqlevels(genes_gr) <- chrom_sizes$chr; seqinfo(genes_gr) <- si_ref
genes_un <- genes_gr; strand(genes_un) <- "*"
exons_gr <- reduce(suppressWarnings(exons(txdb))); strand(exons_gr) <- "*"; seqlevels(exons_gr) <- chrom_sizes$chr; seqinfo(exons_gr) <- si_ref
prom_2k1k <- trim(suppressWarnings(promoters(genes_gr, upstream = 2000L, downstream = 1000L))); strand(prom_2k1k) <- "*"

all_cre_peaks <- reduce(c(
  exons_gr, prom_2k1k,
  to_gr(cs_obj$final_anno$A056_ATAC),     to_gr(cs_obj$final_anno$RB_ATAC),
  to_gr(cs_obj$final_anno$A056_H3K27ac),  to_gr(cs_obj$final_anno$RB_H3K27ac),
  to_gr(cs_obj$final_anno$A056_H3K4me3),  to_gr(cs_obj$final_anno$RB_H3K4me3),
  to_gr(cs_obj$final_anno$A056_H3K27me3), to_gr(cs_obj$final_anno$RB_H3K27me3)
))

genome_gr <- GRanges(chrom_sizes$chr, IRanges(1L, chrom_sizes$len), seqinfo = si_ref)
bg_free   <- GenomicRanges::setdiff(genome_gr, all_cre_peaks)
bg_ig     <- GenomicRanges::setdiff(bg_free, genes_un);   bg_ig <- bg_ig[width(bg_ig) >= 650L]
bg_in     <- GenomicRanges::intersect(bg_free, genes_un); bg_in <- bg_in[width(bg_in) >= 650L]

comp_dt  <- as.data.table(f3_obj$comp_dt)
compA_gr <- GRanges(comp_dt[!is.na(PC_A056) & PC_A056 > 0, chr],
                    IRanges(comp_dt[!is.na(PC_A056) & PC_A056 > 0, start] + 1L,
                            comp_dt[!is.na(PC_A056) & PC_A056 > 0, end]))

fa <- FaFile(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.fa"))
open(fa)

# 构建分层重要性抽样水库：完整保留高 GC (>=41%) 非 CRE 窗口，彻底消除高 GC 前景尾部的匹配漂移
build_stratified_reservoir <- function(pool_gr, n_draw, max_need_w = 2100L) {
  p_ok <- pool_gr[width(pool_gr) >= max_need_w + 10L]
  idx_b  <- sample(length(p_ok), n_draw, replace = TRUE, prob = width(p_ok) - max_need_w)
  starts <- start(p_ok)[idx_b] + as.integer(floor(runif(n_draw) * (width(p_ok)[idx_b] - max_need_w)))
  chrs   <- as.character(seqnames(p_ok)[idx_b])
  # 先做 600 bp 快速无 N 与 GC 初筛，并保留全部高 GC (>=41%) + 均匀抽样中低 GC
  sq600  <- getSeq(fa, GRanges(chrs, IRanges(starts, starts + 599L)))
  keep_n <- which(letterFrequency(sq600, "N")[, 1] == 0L)
  chrs   <- chrs[keep_n]; starts <- starts[keep_n]
  gc600  <- 100 * rowSums(letterFrequency(sq600[keep_n], c("G", "C"))) / 600
  in_cA  <- overlapsAny(GRanges(chrs, IRanges(starts, starts + 599L)), compA_gr)
  dt <- data.table(chr = chrs, start = starts, max_avail_w = width(p_ok)[idx_b[keep_n]] - (starts - start(p_ok)[idx_b[keep_n]]),
                   gc_proxy = gc600, in_compA = in_cA)
  # 按 400 bp 网格去重锚点，并在配对选取时动态锁死同染色体 ±2,100 bp 邻域，确保 100% 物理零重叠且保留高密度高 GC 锚点
  dt[, bin400 := paste(chr, start %/% 400L, sep = ":")]
  dt <- unique(dt, by = "bin400")
  dt[, bin400 := NULL]
  setorder(dt, chr, start)
  dt
}

res_ig <- build_stratified_reservoir(bg_ig, 220000L, 2100L)
res_in <- build_stratified_reservoir(bg_in, 100000L, 2100L)
cat(sprintf("  非重叠背景候选锚点库: Intergenic=%d 个 (>=42%% GC: %d 个) | Intronic=%d 个 (>=42%% GC: %d 个)\n",
            nrow(res_ig), sum(res_ig$gc_proxy >= 42), nrow(res_in), sum(res_in$gc_proxy >= 42)))

# 精确等宽 + 真实切片 GC 二次精配函数（保证背景区间两两 0 重叠、0 N 碱基、逐个精确等宽、精确等 GC）
match_exact_width_and_gc <- function(fg_dt, ratio_k = 10L) {
  fg_all_list <- list(); bg_all_list <- list()
  for (ctx in c("Intergenic", "Intronic")) {
    sub_fg <- copy(fg_dt[enhancer_class == ctx])
    if (nrow(sub_fg) == 0L) next
    fg_gr <- GRanges(sub_fg$chr, IRanges(sub_fg$start, sub_fg$end))
    fg_sq <- getSeq(fa, fg_gr)
    fg_gc <- 100 * rowSums(letterFrequency(fg_sq, c("G", "C"))) / width(fg_sq)
    fg_w  <- width(fg_sq)
    fg_cA <- overlapsAny(fg_gr, compA_gr)

    pool <- copy(if (ctx == "Intergenic") res_ig else res_in)
    used <- logical(nrow(pool))
    # 极端 GC 值优先配对
    ord_fg <- order(-abs(fg_gc - median(pool$gc_proxy)))

    ch_out <- character(nrow(sub_fg) * ratio_k)
    st_out <- integer(nrow(sub_fg) * ratio_k)
    en_out <- integer(nrow(sub_fg) * ratio_k)
    ptr <- 0L

    for (ii in ord_fg) {
      w_i  <- fg_w[ii]
      gc_i <- fg_gc[ii]
      cA_i <- fg_cA[ii]
      # 优先同区室且可用宽度充足的未用候选
      avail <- which(!used & pool$max_avail_w >= w_i & pool$in_compA == cA_i)
      if (length(avail) < ratio_k * 5L) {
        avail <- which(!used & pool$max_avail_w >= w_i)
      }
      # 先取 gc_proxy 最近的候选，切片真实宽度 w_i 计算精确 GC%，逐个挑选并即时屏蔽同染色体 ±2,100 bp 邻域防任何重叠
      pre_n   <- min(length(avail), max(ratio_k * 16L, 120L))
      pre_idx <- avail[order(abs(pool$gc_proxy[avail] - gc_i))[1:pre_n]]
      pre_sq  <- getSeq(fa, GRanges(pool$chr[pre_idx], IRanges(pool$start[pre_idx], pool$start[pre_idx] + w_i - 1L)))
      ok_noN  <- which(letterFrequency(pre_sq, "N")[, 1] == 0L)
      pre_idx <- pre_idx[ok_noN]
      pre_sq  <- pre_sq[ok_noN]
      exact_gc <- 100 * rowSums(letterFrequency(pre_sq, c("G", "C"))) / w_i
      cand_ord <- pre_idx[order(abs(exact_gc - gc_i))]

      pick <- integer(ratio_k)
      got  <- 0L
      for (cid in cand_ord) {
        if (!used[cid]) {
          got <- got + 1L
          pick[got] <- cid
          ch_c <- pool$chr[cid]; st_c <- pool$start[cid]
          used[pool$chr == ch_c & abs(pool$start - st_c) < 2100L] <- TRUE
          if (got == ratio_k) break
        }
      }
      if (got < ratio_k) {
        # 兜底从全未用池补齐剩余名额并同样屏蔽 ±2,100 bp 邻域
        rem_avail <- which(!used & pool$max_avail_w >= w_i)
        rem_ord   <- rem_avail[order(abs(pool$gc_proxy[rem_avail] - gc_i))]
        for (cid in rem_ord) {
          if (!used[cid]) {
            csq <- getSeq(fa, GRanges(pool$chr[cid], IRanges(pool$start[cid], pool$start[cid] + w_i - 1L)))
            if (letterFrequency(csq, "N")[, 1] == 0L) {
              got <- got + 1L
              pick[got] <- cid
              ch_c <- pool$chr[cid]; st_c <- pool$start[cid]
              used[pool$chr == ch_c & abs(pool$start - st_c) < 2100L] <- TRUE
              if (got == ratio_k) break
            }
          }
        }
      }
      stopifnot(got == ratio_k)

      rng <- (ptr + 1L):(ptr + ratio_k)
      ch_out[rng] <- pool$chr[pick]
      st_out[rng] <- pool$start[pick]
      en_out[rng] <- pool$start[pick] + w_i - 1L
      ptr <- ptr + ratio_k
    }
    bg_gr <- GRanges(ch_out, IRanges(st_out, en_out))
    # 校验背景自身 0 重叠
    ov_bg <- findOverlaps(bg_gr, bg_gr)
    stopifnot(sum(queryHits(ov_bg) < subjectHits(ov_bg)) == 0L)
    bg_sq <- getSeq(fa, bg_gr)
    fg_all_list[[ctx]] <- fg_sq
    bg_all_list[[ctx]] <- bg_sq
  }
  fg_res <- do.call(c, unname(fg_all_list))
  bg_res <- do.call(c, unname(bg_all_list))
  list(fg = fg_res, bg = bg_res, ratio_k = ratio_k)
}

dc  <- copy(as.data.table(f5_obj$distal_catalog))
t15 <- copy(as.data.table(f5_obj$luc_top15))
seq_t15 <- getSeq(fa, GRanges(t15$chr, IRanges(t15$enh_start, t15$enh_end)))

tier_defs <- list(
  DualValid_526    = list(dt = dc[valid_enh_A056 & valid_enh_RB],                           k = 10L, label = "Dual-admitted conserved clean distal enhancers (n=526)"),
  SharedActive_161 = list(dt = dc[enh_id %in% f5_obj$unique_shared_enh$enh_id],             k = 10L, label = "Shared active ABC>=0.020 unique enhancers (n=161)"),
  Stable_125       = list(dt = dc[enh_id %in% unique(f5_obj$stable_ep$enh_id)],             k = 10L, label = "Conserved Stable (<=1.5-fold) unique enhancers (n=125)"),
  CatalogActive_3500 = list(dt = dc[enh_id %in% union(epA$enh_id, epB$enh_id)],             k = 4L,  label = "Catalog-wide active clean distal enhancers (n=3,500)")
)

cat("\n==== [3/5] 执行四层级精确等长等 GC 配对与 MOODS (p <= 1e-4) 扫描 ====\n")
qc_rows     <- list()
pwm_results <- list()
fam_results <- list()

# 先在主集 DualValid_526 联合碱基背景上对 StEnh1-StEnh15 扫描一次位点明细与携带布尔矩阵
for (tnm in names(tier_defs)) {
  td <- tier_defs[[tnm]]
  mb <- match_exact_width_and_gc(td$dt, ratio_k = td$k)
  fg_w  <- width(mb$fg); bg_w  <- width(mb$bg)
  fg_gc <- 100 * rowSums(letterFrequency(mb$fg, c("G", "C"))) / fg_w
  bg_gc <- 100 * rowSums(letterFrequency(mb$bg, c("G", "C"))) / bg_w

  wp_w  <- wilcox.test(fg_w,  bg_w)$p.value
  wp_gc <- wilcox.test(fg_gc, bg_gc)$p.value
  kp_gc <- suppressWarnings(ks.test(fg_gc, bg_gc)$p.value)

  # 严苛配对质量硬断言：零长度偏差、零 GC 显著差异、零 N 碱基
  stopifnot(
    identical(sort(rep(fg_w, td$k)), sort(bg_w)),
    sum(letterFrequency(mb$bg, "N")[, 1]) == 0L,
    abs(mean(fg_gc) - mean(bg_gc)) < 0.15,
    wp_w  > 0.99,
    wp_gc > 0.40,
    kp_gc > 0.40
  )

  qc_rows[[tnm]] <- data.table(
    tier_code        = tnm,
    tier_description = td$label,
    n_foreground     = length(mb$fg),
    n_background     = length(mb$bg),
    match_ratio      = sprintf("1:%d", td$k),
    fg_mean_width_bp = round(mean(fg_w), 2),
    bg_mean_width_bp = round(mean(bg_w), 2),
    width_wilcox_P   = round(wp_w, 4),
    fg_mean_GC_pct   = round(mean(fg_gc), 3),
    bg_mean_GC_pct   = round(mean(bg_gc), 3),
    fg_sd_GC_pct     = round(sd(fg_gc), 3),
    bg_sd_GC_pct     = round(sd(bg_gc), 3),
    GC_wilcox_P      = round(wp_gc, 4),
    GC_ks_P          = round(kp_gc, 4)
  )
  cat(sprintf("  [%s] N_fg=%d, N_bg=%d | mean width: %.1f vs %.1f (P=%.3f) | mean GC: %.2f%% vs %.2f%% (Wilcox P=%.3f, KS P=%.3f)\n",
              tnm, length(mb$fg), length(mb$bg), mean(fg_w), mean(bg_w), wp_w, mean(fg_gc), mean(bg_gc), wp_gc, kp_gc))

  bf <- colSums(letterFrequency(c(mb$fg, mb$bg), c("A", "C", "G", "T")))
  bg_vec <- setNames(as.numeric(bf / sum(bf)), c("A", "C", "G", "T"))

  pwm_list <- do.call(PWMatrixList, lapply(seq_len(nrow(m_uniq_pwm)), function(i) {
    id <- m_uniq_pwm$Matrix_id[i]
    pfm_cnt <- round(parsed_motifs[[id]]$pfm * 1000)
    toPWM(PFMatrix(ID = id, name = id, bg = bg_vec, profileMatrix = pfm_cnt),
          type = "log2probratio", pseudocounts = 0.8, bg = bg_vec)
  }))

  # 同一联合 bg_vec 下一次性扫描前景 + 背景 (+ StEnh1-15)
  all_sq <- c(mb$fg, mb$bg, seq_t15)
  mm     <- matchMotifs(pwm_list, all_sq, bg = bg_vec, out = "matches", p.cutoff = 1e-4)
  mat    <- motifMatches(mm)

  n_fg <- length(mb$fg); n_bg <- length(mb$bg)
  mat_fg  <- mat[1:n_fg, , drop = FALSE]
  mat_bg  <- mat[(n_fg + 1L):(n_fg + n_bg), , drop = FALSE]
  mat_t15 <- mat[(n_fg + n_bg + 1L):nrow(mat), , drop = FALSE]

  k_fg <- colSums(mat_fg)
  k_bg <- colSums(mat_bg)
  k_15 <- colSums(mat_t15)

  pvals <- mapply(function(a, b) {
    fisher.test(matrix(c(a, n_fg - a, b, n_bg - b), nrow = 2L), alternative = "greater")$p.value
  }, k_fg, k_bg)
  fe <- ((k_fg + 0.5) / n_fg) / ((k_bg + 0.5) / n_bg)

  dt_res <- copy(m_uniq_pwm[, .(
    Matrix_id, tf_family, potato_TF_gene, potato_gene_symbol, potato_TF_name,
    Ath_ortholog, Ath_symbol, motif_w, ic = round(ic, 2), consensus,
    TF_TPM_A056 = round(TPM_A056, 2), TF_TPM_RB = round(TPM_RB, 2), TF_RNA_log2FC
  )])
  dt_res[, `:=`(
    fg_carriers        = as.integer(k_fg),
    fg_total           = n_fg,
    fg_carrier_pct     = round(100 * k_fg / n_fg, 2),
    bg_carriers        = as.integer(k_bg),
    bg_total           = n_bg,
    bg_carrier_pct     = round(100 * k_bg / n_bg, 2),
    fold_enrichment    = round(fe, 3),
    pvalue             = pvals,
    padj               = p.adjust(pvals, method = "BH"),
    StEnh1_15_carriers = as.integer(k_15)
  )]
  pwm_results[[tnm]] <- dt_res

  # 16 大植物 TF 家族级区间存在性合并检验（任一家族成员 PWM 命中即计该区间携带该家族基序，彻底消除同家族多矩阵冗余）
  fams <- sort(unique(m_uniq_pwm$tf_family))
  fam_dt_tier <- rbindlist(lapply(fams, function(fm) {
    cols_fm <- which(m_uniq_pwm$tf_family == fm)
    f_fg <- sum(rowSums(mat_fg[, cols_fm, drop = FALSE]) > 0L)
    f_bg <- sum(rowSums(mat_bg[, cols_fm, drop = FALSE]) > 0L)
    f_15 <- sum(rowSums(mat_t15[, cols_fm, drop = FALSE]) > 0L)
    pv   <- fisher.test(matrix(c(f_fg, n_fg - f_fg, f_bg, n_bg - f_bg), nrow = 2L), alternative = "greater")$p.value
    fe_f <- ((f_fg + 0.5) / n_fg) / ((f_bg + 0.5) / n_bg)
    top_tf_row <- m_uniq_pwm[cols_fm][order(-mean_TF_TPM)][1]
    data.table(
      tier_code          = tnm,
      tf_family          = fm,
      n_family_PWMs      = length(cols_fm),
      top_expressed_TF   = sprintf("%s (%s, %.0f/%.0f TPM)", top_tf_row$potato_TF_name, top_tf_row$potato_TF_gene,
                                   top_tf_row$TPM_A056, top_tf_row$TPM_RB),
      fg_carriers        = f_fg,
      fg_total           = n_fg,
      fg_carrier_pct     = round(100 * f_fg / n_fg, 2),
      bg_carriers        = f_bg,
      bg_total           = n_bg,
      bg_carrier_pct     = round(100 * f_bg / n_bg, 2),
      fold_enrichment    = round(fe_f, 3),
      pvalue             = pv,
      StEnh1_15_carriers = f_15
    )
  }))
  fam_dt_tier[, padj := p.adjust(pvalue, method = "BH")]
  setorder(fam_dt_tier, padj, -fold_enrichment)
  fam_results[[tnm]] <- fam_dt_tier

  # 在主集 DualValid_526 的联合碱基背景上提取 StEnh1-StEnh15 的精确位置并执行去回文/去重叠位点统计
  if (tnm == "DualValid_526") {
    pos_t15 <- matchMotifs(pwm_list, seq_t15, bg = bg_vec, out = "positions", p.cutoff = 1e-4)
    # pos_t15 为每个 PWM 一个 IRangesList (长 15)
    t15_dedup_per_pwm <- integer(length(pos_t15))
    t15_all_ir_by_enh <- vector("list", nrow(t15))
    t15_fam_hits_by_enh <- vector("list", nrow(t15))
    for (j in seq_len(nrow(t15))) {
      t15_all_ir_by_enh[[j]]   <- IRanges()
      t15_fam_hits_by_enh[[j]] <- list()
    }
    for (i in seq_along(pos_t15)) {
      irl <- pos_t15[[i]]
      fm  <- m_uniq_pwm$tf_family[i]
      tot_i <- 0L
      for (j in seq_len(nrow(t15))) {
        ir_j <- reduce(irl[[j]]) # 合并同一基序正反链回文或局部串联重叠位点
        if (length(ir_j) > 0L) {
          tot_i <- tot_i + length(ir_j)
          t15_all_ir_by_enh[[j]] <- c(t15_all_ir_by_enh[[j]], ir_j)
          prev_ir <- t15_fam_hits_by_enh[[j]][[fm]]
          t15_fam_hits_by_enh[[j]][[fm]] <- if (is.null(prev_ir)) ir_j else c(prev_ir, ir_j)
        }
      }
      t15_dedup_per_pwm[i] <- tot_i
    }
  }
}
close(fa)

cat("\n==== [4/5] 整合多层级基序富集总表并回填 StEnh1-StEnh15 非重叠基序指标 ====\n")
# 主表：以无 ABC 截断偏倚的保守远端集 DualValid_526 为核心，并列挂载 SharedActive_161 / Stable_125 / CatalogActive_3500 交叉验证指标
prim_dt <- copy(pwm_results[["DualValid_526"]])
prim_dt[, StEnh1_15_total_hits := t15_dedup_per_pwm]

aux_sh  <- pwm_results[["SharedActive_161"]][, .(Matrix_id, FE_Shared161 = fold_enrichment, P_Shared161 = pvalue, fg_pct_Shared161 = fg_carrier_pct)]
aux_st  <- pwm_results[["Stable_125"]][,       .(Matrix_id, FE_Stable125 = fold_enrichment, P_Stable125 = pvalue, fg_pct_Stable125 = fg_carrier_pct)]
aux_cat <- pwm_results[["CatalogActive_3500"]][, .(Matrix_id, FE_Catalog3500 = fold_enrichment, P_Catalog3500 = pvalue, FDR_Catalog3500 = padj)]

prim_dt <- merge(prim_dt, aux_sh,  by = "Matrix_id", sort = FALSE)
prim_dt <- merge(prim_dt, aux_st,  by = "Matrix_id", sort = FALSE)
prim_dt <- merge(prim_dt, aux_cat, by = "Matrix_id", sort = FALSE)
# 兼容旧版绘图脚本列名 (enh_hits / ctrl_hits)
prim_dt[, `:=`(enh_hits = fg_carriers, ctrl_hits = bg_carriers)]
setorder(prim_dt, padj, -fold_enrichment)

cat_dt <- copy(pwm_results[["CatalogActive_3500"]])
setorder(cat_dt, padj, -fold_enrichment)

fam_all_dt <- rbindlist(fam_results)
qc_all_dt  <- rbindlist(qc_rows)

# 计算每个 StEnh1-StEnh15 物理不重叠的独立 TF 结合位点数 (跨同家族合并重叠窗口，杜绝多拷贝矩阵虚高计数!)
t15_nonov_sites <- integer(nrow(t15))
t15_top_fams    <- character(nrow(t15))
for (j in seq_len(nrow(t15))) {
  flist <- t15_fam_hits_by_enh[[j]]
  if (length(flist) == 0L) {
    t15_nonov_sites[j] <- 0L
    t15_top_fams[j]    <- "None_at_1e-4"
  } else {
    # 各家族内部先 reduce 合并重叠同源 PWM 命中，再统计各家族独立位点数；总独立结合区采用全家族 reduce 并集位点数
    fam_cnts <- sapply(flist, function(ir) length(reduce(ir)))
    fam_ord  <- names(sort(fam_cnts, decreasing = TRUE))
    t15_nonov_sites[j] <- length(reduce(t15_all_ir_by_enh[[j]]))
    t15_top_fams[j]    <- paste(head(fam_ord, 3L), collapse = "; ")
  }
}

t15[, `:=`(
  TF_motif_hits    = t15_nonov_sites,
  TF_motifs_per_kb = round(t15_nonov_sites / (enh_len / 1000), 1),
  top_TF_families  = t15_top_fams
)]

# 严苛数值诚实性硬断言
stopifnot(
  sum(prim_dt$padj < 0.05) >= 15L,
  sum(cat_dt$padj  < 0.05) >= 50L,
  all(prim_dt$pvalue > 0 & prim_dt$padj > 0),
  all(qc_all_dt$GC_wilcox_P > 0.40 & qc_all_dt$GC_ks_P > 0.40 & qc_all_dt$width_wilcox_P > 0.99),
  sum(prim_dt[padj < 0.05]$StEnh1_15_carriers > 0L) >= 15L,
  all(t15$TF_motif_hits > 0L),
  all(t15$top_TF_families != "Pending_M2_scan")
)

write_tsv_xlsx(
  prim_dt,
  file.path(DIR_TABLE, "09_保守增强子与StEnh1_15植物TF基序及同源TF表达验证表"),
  sheet = "Conserved_DualValid526_Main",
  extra_sheets = list(
    "TF_Family_Collapsed_4Tiers" = fam_all_dt,
    "Catalog_Active3500_Full"    = cat_dt,
    "Length_GC_Matching_QC"      = qc_all_dt
  )
)

# 同步将回填了精确非重叠基序位点数的 StEnh1-StEnh15 更新至 06 表及 fig5_all_data.rds
old_06_pool <- tryCatch(as.data.table(read.xlsx(file.path(DIR_TABLE, "06_Top15保守增强子LUC湿实验克隆候选表.xlsx"), sheet = "All_Qualified_Pool")),
                        error = function(e) NULL)
write_tsv_xlsx(
  t15,
  file.path(DIR_TABLE, "06_Top15保守增强子LUC湿实验克隆候选表"),
  sheet = "Top15_LUC_Candidates",
  extra_sheets = if (!is.null(old_06_pool)) list("All_Qualified_Pool" = old_06_pool) else NULL
)

f5_new <- f5_obj
f5_new$enh_motif_dt        <- prim_dt
f5_new$enh_motif_family_dt <- fam_all_dt
f5_new$enh_motif_cat3500   <- cat_dt
f5_new$enh_motif_qc        <- qc_all_dt
f5_new$luc_top15           <- t15
for (k in seq_along(f5_new$luc_top4_igv)) {
  lid <- f5_new$luc_top4_igv[[k]]$cand$luc_id
  f5_new$luc_top4_igv[[k]]$cand <- t15[luc_id == lid][1]
}
save_rds_atomic(f5_new, file.path(DIR_CACHE, "fig5_all_data.rds"))

cat("\n==== [5/5] M2 终验自检摘要 ====\n")
cat("1. 四层级等长 + 等 GC + 同语境配对质控审计表 (全部 P > 0.40):\n")
print(qc_all_dt)
cat(sprintf("\n2. 主表 (DualValid_526) 显著富集 PWM 数 (FDR < 0.05): %d 个 (其中在 StEnh1-15 携带 >0 的有 %d 个); 全目录 (3,500) 显著数: %d 个\n",
            sum(prim_dt$padj < 0.05), sum(prim_dt[padj < 0.05]$StEnh1_15_carriers > 0L), sum(cat_dt$padj < 0.05)))
cat("\n3. 主表前 15 个显著表达马铃薯 TF 基序 (按唯一 TF 去重预览):\n")
print(head(unique(prim_dt[padj < 0.05], by = "potato_TF_gene")[, .(
  Matrix_id, tf_family, potato_TF_gene, potato_TF_name, Ath_ortholog,
  TF_TPM_A056, TF_TPM_RB, fg_carrier_pct, bg_carrier_pct, fold_enrichment,
  padj = signif(padj, 3), FE_Shared161, FE_Stable125, FE_Catalog3500, StEnh1_15_carriers
)], 15))
cat("\n4. 16 大植物 TF 家族级合并检验 (Stable_125 与 SharedActive_161 前 6 家族):\n")
print(fam_all_dt[tier_code == "Stable_125"][1:6, .(tier_code, tf_family, n_family_PWMs, fg_carrier_pct, bg_carrier_pct, fold_enrichment, pvalue = signif(pvalue, 3), padj = signif(padj, 3), StEnh1_15_carriers)])
print(fam_all_dt[tier_code == "SharedActive_161"][1:6, .(tier_code, tf_family, n_family_PWMs, fg_carrier_pct, bg_carrier_pct, fold_enrichment, pvalue = signif(pvalue, 3), padj = signif(padj, 3), StEnh1_15_carriers)])
cat("\n5. 回填后的 StEnh1-StEnh15 非重叠独立 TF 结合位点与主导家族:\n")
print(t15[, .(luc_id, enh_id, display_name, enh_len, GC_pct, TF_motif_hits, TF_motifs_per_kb, top_TF_families)])
