#!/usr/bin/env Rscript
# ==============================================================================
# 04_plot_fig4_and_S4.R — Fig. 4 与 Fig. S4 出版级主附图双轨矢量绘制
# 基于对称顺式偶联与转录组整合定稿数据
# 与 M6 (对称顺式耦合, H3K27me3 诚实 ns) / M9 (22 个真实生物学重复单列 Z-score 矩阵) / M4 (STAR mm10 验证)
# 重绘 Fig. 4 (12 面板 a-l, 183 x 247 mm + 自然比例单图库) 与 Fig. S4 (9 面板 a-i, 183 x 247 mm + 单图库)：
#   - 彻底清洗全部裸拟南芥 AT/At 前缀基因名 (ATE2FB -> E2FB 等)，全程纯 ASCII 标签防 PDF 乱码；
#   - Fig. 4e : 原稿 image1 D 风格 deepTools 上方重编程曲线 + 下方白-浅蓝-海军蓝纵向全基因体热图；
#   - Fig. 4f : 原稿 image4 E / image10 B 风格 GO & KEGG 富集气泡图 (RichFactor x Count x -log10FDR + 网格细框)；
#   - Fig. 4g-h: 原稿 image4 C 四象限配色散点 + M6 诚实展示 H3K27me3 为 ns 的双森林图；
#   - Fig. 4j : 原稿 image4 D 石板海军蓝-白-暖琥珀橙配色展示 148 真五模态偶联 DEGs 的全部 22 个真实生物学重复 Z-score 列；
#   - Fig. 4l : 原稿 image5 C (FLS2) 风格 45° 旋转 Hi-C 三角 + 灰梯形 + 薰衣草紫高亮带 10 轨多组学 IGV (E2FB | FLS2 | PYL4)；
#   - Fig. S4 : 新增 M4 服务器重跑 STAR mm10 vs mm2 密度散点 (r=0.969) + 完好外显子 DNA IgG 下 NLR/防御四重正交验证 + Top 440 四活性模态 22 重复热图。
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

grDevices::pdfFonts(Arial = grDevices::pdfFonts()$Helvetica)
source(file.path(POTATO_CODE, "shared", "lean_6row_kit.R"))
source(file.path(POTATO_CODE, "shared", "morandi_palette_kit.R"))
suppressPackageStartupMessages({
  library(RColorBrewer)
  library(scales)
})

RES_ROOT   <- POTATO_RES
SCRATCH_QA <- file.path(POTATO_QA, "qa_step4")

OUT_F4     <- file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合")
DIR_CACHE4 <- file.path(OUT_F4, "缓存")
DIR_PLOT4  <- file.path(OUT_F4, "图")
ARCH_PLOT4 <- file.path(OUT_F4, "_archive_pre_ppt_replot")

if (dir.exists(DIR_PLOT4) && !dir.exists(ARCH_PLOT4)) {
  dir.create(ARCH_PLOT4, recursive = TRUE, showWarnings = FALSE)
  file.copy(list.files(DIR_PLOT4, full.names = TRUE), ARCH_PLOT4, recursive = TRUE, overwrite = FALSE)
}
backup_pre_morandi(DIR_PLOT4, OUT_F4)

DIR_SA_F4_G <- file.path(RES_ROOT, "单图_自然比例_手动拼版/Fig4")
DIR_SA_F4_L <- file.path(DIR_PLOT4, "单图_自然比例_手动拼版")
DIR_SA_S4_G <- file.path(RES_ROOT, "单图_自然比例_手动拼版/FigS4")
DIR_SA_S4_L <- file.path(DIR_PLOT4, "单图_自然比例_手动拼版_FigS4")

for (d in c(DIR_SA_F4_G, DIR_SA_F4_L, DIR_SA_S4_G, DIR_SA_S4_L)) {
  unlink(d, recursive = TRUE)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

mk_dual_saver <- function(g_dir, l_dir) {
  function(p, name, w, h) {
    save3_atomic(p, file.path(g_dir, name), w = w, h = h, dpi = 600)
    for (ext in c(".pdf", ".png", ".svg")) {
      file.copy(file.path(g_dir, paste0(name, ext)), file.path(l_dir, paste0(name, ext)), overwrite = TRUE)
    }
  }
}
save_f4 <- mk_dual_saver(DIR_SA_F4_G, DIR_SA_F4_L)
save_s4 <- mk_dual_saver(DIR_SA_S4_G, DIR_SA_S4_L)

dat    <- readRDS(file.path(DIR_CACHE4, "fig4_all_data.rds"))
lit    <- readRDS(file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/lit_inspired_modules.rds"))
f1_cor <- readRDS(file.path(RES_ROOT, "01_Fig1_多组学图谱与质控/缓存/fig1_all_data.rds"))$rna_cor_mat_expr

# 莫兰迪统一配色字典 (Fig. 4 & Fig. S4 全面板莫兰迪化)
COL_A056      <- COL_A056_MOR
COL_RB        <- COL_RB_MOR
COL_CONS      <- COL_CONS_MOR
COL_STABLE    <- "#9FA4AA"
COL_BORDER    <- COL_BORDER_MOR
COL_RING      <- COL_RING_MOR
PAL_GENO      <- c("A056" = COL_A056, "RB" = COL_RB)

# 莫兰迪 22 重复 Z-score 热图色盘: 雾霾海灰蓝 -> 浅雾蓝 -> 暖燕麦白 -> 柔蜜桃驼 -> 豆沙暖琥珀
PAL_ZHM_HR    <- PAL_ZHM_MOR
# 莫兰迪富集气泡图色盘: 灰钢蓝 -> 烟熏紫 -> 灰豆沙 -> 陶土砖红
PAL_ENR_HR    <- PAL_ENR_MOR
BLUE_HM_HR    <- BLUE_HM_MOR
PAL_TRK_ASSAY <- PAL_TRK_ASSAY_MOR
PW_ZERO       <- plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0, "mm")))

clean_gene_lbl <- function(s) {
  x <- ifelse(is.na(s), "", as.character(s))
  x <- sub("^(?:AT|At)-?([A-Z]{2,}[0-9A-Za-z-]*)$", "\\1", x, perl = TRUE)
  x <- sub("^(?:AT|At)(RD22|TAR3|PAL1|PI4Kgamma3|MYB20|MYB15|BCAT-5|VIP1|E2FB|WRKY19|HD2A|GLYR2|USPL1)$", "\\1", x, perl = TRUE)
  x
}

smooth_k <- function(v, k = 2L) {
  n <- length(v); if (n < 2L * k + 1L) return(v)
  as.numeric(stats::filter(c(rep(v[1], k), v, rep(v[n], k)), rep(1 / (2 * k + 1), 2 * k + 1))[(k + 1):(k + n)])
}

bin_avg_rows <- function(mat, target_n) {
  nr <- nrow(mat); nc <- ncol(mat)
  if (nr == 0L) return(matrix(0, nrow = target_n, ncol = nc))
  if (nr <= target_n) {
    pos <- seq(1, nr, length.out = target_n)
    i0 <- floor(pos); i1 <- pmin(nr, i0 + 1L); w <- pos - i0
    return((1 - w) * mat[i0, , drop = FALSE] + w * mat[i1, , drop = FALSE])
  }
  grp <- cut(seq_len(nr), breaks = target_n, labels = FALSE)
  rowsum(mat, grp, reorder = TRUE) / as.vector(tabulate(grp, nbins = target_n))
}

# ==============================================================================
# Row 1 (a | b | c | d): 跨品种 TPM 散点 | 清洗 AT 前缀火山图 | 丰度小提琴 | 14 代表协同基因气泡图
# ==============================================================================
sc_dt <- copy(dat$deg_dt[TPM_A056 >= 0.5 | TPM_RB >= 0.5])
sc_dt[, `:=`(x_tpm = pmin(12.4, log2(TPM_A056 + 1)),
             y_tpm = pmin(12.4, log2(TPM_RB   + 1)))]
r_rna_g <- cor(log2(sc_dt$TPM_A056 + 1), log2(sc_dt$TPM_RB + 1), use = "complete.obs")
set.seed(20261128)
sc_ns <- sc_dt[!deg_class %in% c("RB-up", "RB-down")][sample(.N, min(.N, 2600L))]
sc_dn <- sc_dt[deg_class == "RB-down"][sample(.N, min(.N, 1800L))]
sc_up <- sc_dt[deg_class == "RB-up"][sample(.N, min(.N, 1800L))]

mk_p4a <- function(bpt = 5.4, standalone = FALSE) {
  ggplot() +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#71717A", linewidth = 0.26) +
    geom_point(data = sc_ns, aes(x = x_tpm, y = y_tpm), colour = COL_NS_DOT_MOR, size = 0.38, alpha = 0.45, shape = 16, stroke = 0) +
    geom_point(data = sc_dn, aes(x = x_tpm, y = y_tpm), colour = COL_A056,  size = 0.44, alpha = 0.55, shape = 16, stroke = 0) +
    geom_point(data = sc_up, aes(x = x_tpm, y = y_tpm), colour = COL_RB,    size = 0.44, alpha = 0.55, shape = 16, stroke = 0) +
    annotate("label", x = 0.40, y = 12.45, hjust = 0, vjust = 1,
             label = sprintf("r = %.2f\nDEGs: 6,027", r_rna_g),
             size = 5.2 / .pt, fontface = "bold", lineheight = 0.90, family = "Arial",
             colour = COL_RING, fill = alpha("white", 0.88), linewidth = 0, label.padding = unit(0.20, "mm")) +
    scale_x_continuous(breaks = c(0, 4, 8, 12)) +
    scale_y_continuous(breaks = c(0, 4, 8, 12)) +
    coord_fixed(xlim = c(0, 12.8), ylim = c(0, 12.8), expand = FALSE) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.34)) +
    labs(title = "Transcriptome (0 d)", x = "2x log2(TPM + 1)", y = "4x log2(TPM + 1)")
}

v_dt <- copy(dat$deg_dt[!is.na(padj) & !is.na(log2FoldChange)])
v_dt[, display_clean := clean_gene_lbl(display_name)]
min_nz_p <- min(v_dt$padj[v_dt$padj > 0], na.rm = TRUE)
v_dt[padj == 0, padj := min_nz_p][, nLogP := pmin(-log10(padj), 85)]
v_dt[, v_grp := fcase(padj < 0.05 & log2FoldChange >= 1, "UP", padj < 0.05 & log2FoldChange <= -1, "DOWN", default = "NOT")]
n_up <- sum(v_dt$v_grp == "UP"); n_dn <- sum(v_dt$v_grp == "DOWN")
max_x <- 13.8; max_y <- 105
v_dt[, lfc_clip := pmax(-max_x * 0.95, pmin(max_x * 0.95, log2FoldChange))]

clean_sym <- function(s) !grepl("^[0-9]{2}G|^AT[1-5]G|^Solyc|^LOC", s, ignore.case = TRUE)
cand_up <- v_dt[v_grp == "UP"   & clean_sym(display_clean) & nLogP >= 35 & lfc_clip >=  2.2][order(-nLogP)][!duplicated(display_clean)][1:4]
cand_dn <- v_dt[v_grp == "DOWN" & clean_sym(display_clean) & nLogP >= 35 & lfc_clip <= -2.2][order(-nLogP)][!duplicated(display_clean)][1:4]
must_up <- v_dt[gene_id == "A157_07G006710"]; must_dn <- v_dt[gene_id == "A157_10G018090"]
set.seed(20261126)
v_ns_sub <- v_dt[v_grp == "NOT"][sample(.N, min(.N, 3500L))]

cand_dn_pos <- copy(cand_dn)[order(-nLogP)]
cand_dn_pos[, `:=`(lx = -13.25, ly = c(85.5, 75.0, 64.5, 54.0), hj = 0,
                   sx = c(-9.20, -8.40, -9.50, -9.40), sy = c(85.5, 75.0, 64.5, 54.0))]
cand_up_pos <- copy(cand_up)[order(-nLogP)]
cand_up_pos[, `:=`(lx =  13.25, ly = c(85.5, 75.0, 64.5, 54.0), hj = 1,
                   sx = c( 8.30,  8.30,  8.70,  9.10), sy = c(85.5, 75.0, 64.5, 54.0))]
pyl4_path <- data.table(x = c(must_dn$lfc_clip, -5.80, -9.45), y = c(must_dn$nLogP, 1.95, 5.80))

mk_p4b <- function(bpt = 5.4, top_pad = 1.4, bot_pad = 1.3) {
  ggplot(v_dt, aes(x = lfc_clip, y = nLogP)) +
    geom_point(data = v_ns_sub,               colour = "#E4E4E7", alpha = 0.55, size = 0.45, shape = 16, stroke = 0) +
    geom_point(data = v_dt[v_grp == "DOWN"],  colour = COL_A056,  alpha = 0.54, size = 0.58, shape = 16, stroke = 0) +
    geom_point(data = v_dt[v_grp == "UP"],    colour = COL_RB,    alpha = 0.54, size = 0.58, shape = 16, stroke = 0) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "#71717A", linewidth = 0.25) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "#71717A", linewidth = 0.25) +
    geom_segment(data = cand_dn_pos, aes(x = lfc_clip, y = nLogP, xend = sx, yend = sy),
                 inherit.aes = FALSE, colour = "#27272A", linewidth = 0.24) +
    geom_segment(data = cand_up_pos, aes(x = lfc_clip, y = nLogP, xend = sx, yend = sy),
                 inherit.aes = FALSE, colour = "#27272A", linewidth = 0.24) +
    geom_path(data = pyl4_path, aes(x = x, y = y), inherit.aes = FALSE, colour = COL_A056, linewidth = 0.28) +
    geom_segment(data = must_up, aes(x = lfc_clip, y = nLogP, xend = 11.2, yend = 7.6),
                 inherit.aes = FALSE, colour = COL_RB, linewidth = 0.28) +
    geom_point(data = rbindlist(list(cand_up, cand_dn, must_up, must_dn)), aes(fill = v_grp), shape = 21, size = 1.60, colour = COL_RING, stroke = 0.32) +
    scale_fill_manual(values = c("UP" = COL_RB, "DOWN" = COL_A056), guide = "none") +
    geom_label(data = cand_dn_pos, aes(x = lx, y = ly, label = display_clean, hjust = hj),
               inherit.aes = FALSE, size = 5.2 / .pt, fontface = "italic", family = "Arial",
               colour = COL_RING, fill = alpha("white", 0.90), linewidth = 0, label.padding = unit(0.14, "mm")) +
    geom_label(data = cand_up_pos, aes(x = lx, y = ly, label = display_clean, hjust = hj),
               inherit.aes = FALSE, size = 5.2 / .pt, fontface = "italic", family = "Arial",
               colour = COL_RING, fill = alpha("white", 0.90), linewidth = 0, label.padding = unit(0.14, "mm")) +
    geom_label(data = must_dn, aes(x = -13.25, y = 6.2, label = display_clean), hjust = 0,
               inherit.aes = FALSE, size = 5.2 / .pt, fontface = "bold.italic", family = "Arial",
               colour = COL_A056, fill = alpha("white", 0.92), linewidth = 0, label.padding = unit(0.14, "mm")) +
    geom_label(data = must_up, aes(x = 13.25, y = 5.2, label = display_clean), hjust = 1,
               inherit.aes = FALSE, size = 5.2 / .pt, fontface = "bold.italic", family = "Arial",
               colour = COL_RB, fill = alpha("white", 0.92), linewidth = 0, label.padding = unit(0.14, "mm")) +
    annotate("text", x = -13.15, y = 98.2, hjust = 0, label = sprintf("2x-up: %s", comma(n_dn)), colour = COL_A056, size = 5.2 / .pt, fontface = "bold", family = "Arial") +
    annotate("text", x =  13.15, y = 98.2, hjust = 1, label = sprintf("4x-up: %s", comma(n_up)), colour = COL_RB,   size = 5.2 / .pt, fontface = "bold", family = "Arial") +
    scale_x_continuous(limits = c(-max_x, max_x), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-1.8, max_y), breaks = c(0, 25, 50, 75), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(plot.margin = margin(top_pad, 1.0, bot_pad, 1.0, "mm")) +
    labs(title = "Differential expression (0 d)", x = "log2(4x / 2x)", y = "-log10(padj, <=85)")
}

exp_vio <- melt(v_dt[deg_class %in% c("RB-up", "Stable", "RB-down"), .(gene_id, deg_class, A056 = log2(TPM_A056 + 1), RB = log2(TPM_RB + 1))],
                id.vars = c("gene_id", "deg_class"), variable.name = "genotype", value.name = "log2TPM")
exp_vio[, deg_class := factor(deg_class, levels = c("RB-up", "Stable", "RB-down"))]

mk_p4c <- function(bpt = 5.4, top_pad = 1.4, bot_pad = 1.3) {
  ggplot(exp_vio, aes(x = deg_class, y = log2TPM, fill = genotype)) +
    geom_violin(position = position_dodge(0.74), width = 0.68, alpha = 0.88, colour = COL_RING, linewidth = 0.22, trim = TRUE) +
    geom_boxplot(position = position_dodge(0.74), width = 0.15, outlier.shape = NA, fill = "white", colour = COL_RING, linewidth = 0.22, show.legend = FALSE) +
    scale_y_continuous(limits = c(0, 16.4), breaks = c(0, 4, 8, 12, 16), expand = c(0, 0)) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_x_discrete(labels = c("RB-up" = "4x-up", "Stable" = "Stable", "RB-down" = "2x-up")) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.50, 0.93), legend.direction = "horizontal",
          plot.margin = margin(top_pad, 1.0, bot_pad, 1.0, "mm")) +
    labs(title = "Abundance by class", x = "DEG class", y = "log2(TPM + 1)")
}

m14_dt <- copy(as.data.table(lit$marker16_dot))
m14_dt[, disp_clean := clean_gene_lbl(display_name)]
g14_ord <- rev(unique(m14_dt$disp_clean))
n_dn_mk <- sum(unique(m14_dt[, .(disp_clean, deg_class)])$deg_class == "RB-down")
m14_dt[, `:=`(disp_clean = factor(disp_clean, levels = g14_ord),
              modality   = factor(modality, levels = c("RNA-seq", "ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3")))]

mk_p4d <- function(bpt = 5.4, dot_rng = c(0.95, 2.30), top_pad = 1.4, bot_pad = 1.3) {
  ggplot(m14_dt, aes(x = modality, y = disp_clean)) +
    geom_hline(yintercept = n_dn_mk + 0.5, linetype = "dashed", colour = "#71717A", linewidth = 0.26) +
    geom_point(aes(size = pmax(0.18, mag_scaled), fill = lfc), shape = 21, colour = COL_RING, stroke = 0.25) +
    scale_fill_gradientn(colours = DIV_COLS_LEAN, limits = c(-4, 4), breaks = c(-4, 0, 4),
                         oob = scales::squish, name = "log2FC") +
    scale_size_continuous(range = dot_rng, breaks = c(0.3, 0.8), name = "Sig.") +
    scale_x_discrete(labels = c("RNA-seq" = "RNA", "ATAC-seq" = "ATAC", "H3K4me3" = "K4", "H3K27ac" = "27ac", "H3K27me3" = "27me"),
                     expand = expansion(add = c(0.58, 0.58))) +
    theme_lean(bpt) +
    theme(axis.text.y = element_text(size = 5.2, face = "italic"),
          axis.text.x = element_text(size = 5.2, face = "bold"),
          legend.position = "right", legend.key.height = unit(2.0, "mm"), legend.margin = margin(l = -0.2, unit = "mm"),
          plot.margin = margin(top_pad, 0.9, bot_pad, 0.8, "mm")) +
    labs(title = "Representative DEG 5-omics", x = "Modality", y = NULL)
}

p4a <- mk_p4a(5.4, FALSE)
p4b <- mk_p4b(5.4, 1.4, 1.3)
p4c <- mk_p4c(5.4, 1.4, 1.3)
p4d <- mk_p4d(5.4, c(0.95, 2.30), 1.4, 1.3)

# ==============================================================================
# Row 2 (e): 原稿 image1 D 风格 deepTools 蓝白全基因体重编程曲线 + 纵向热图
# ==============================================================================
make_deg_chrom_col <- function(as_nm, show_ylab = FALSE, bpt = 5.3) {
  cv <- copy(dat$c4_curves[assay == as_nm]); hm <- dat$c4_hm[[as_nm]]
  setorder(cv, deg_class, bin_idx)
  cv[, sm_raw := smooth_k(delta_log2, 2L), by = deg_class]
  st_ref <- cv[deg_class == "Stable", .(bin_idx, st_val = sm_raw)]
  cv <- merge(cv, st_ref, by = "bin_idx", sort = FALSE)
  setorder(cv, deg_class, bin_idx)
  cv[, `:=`(sm_delta = sm_raw - st_val, deg_class = factor(deg_class, levels = c("RB-up", "Stable", "RB-down")))]
  p_top <- ggplot(cv, aes(x = bin_idx, y = sm_delta, colour = deg_class)) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "#A1A1AA", linewidth = 0.24) +
    geom_vline(xintercept = c(30.5, 80.5), linetype = "dashed", colour = "#D4D4D8", linewidth = 0.24) +
    geom_line(linewidth = 0.62) +
    scale_colour_manual(values = c("RB-up" = COL_RB, "Stable" = COL_STABLE, "RB-down" = COL_A056), guide = "none") +
    scale_x_continuous(breaks = c(1, 30.5, 80.5, 110), expand = c(0.01, 0.01)) +
    scale_y_continuous(expand = expansion(mult = c(0.14, 0.16)), n.breaks = 3) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.32),
          axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.title.y = if (show_ylab) element_text(size = 5.2) else element_blank(),
          plot.margin = margin(0.6, 0.7, 0.3, 0.7, "mm")) +
    labs(title = as_nm, y = if (show_ylab) "Delta log2(4x/2x)" else NULL)

  win_cols <- if (as_nm == "H3K27me3") 32:78 else 24:42
  ord_up <- order(rowMeans(log2((hm$up_B[, win_cols, drop = FALSE] + 0.1) / (hm$up_A[, win_cols, drop = FALSE] + 0.1))), decreasing = (as_nm != "H3K27me3"))
  ord_st <- order(rowMeans(hm$st_A[, win_cols, drop = FALSE] + hm$st_B[, win_cols, drop = FALSE]), decreasing = TRUE)
  ord_dn <- order(rowMeans(log2((hm$dn_A[, win_cols, drop = FALSE] + 0.1) / (hm$dn_B[, win_cols, drop = FALSE] + 0.1))), decreasing = (as_nm != "H3K27me3"))
  N_B <- 75L; XGAP <- 24L; XR_ST <- 110L + XGAP + 1L; XR_EN <- XR_ST + 109L
  uA <- bin_avg_rows(hm$up_A[ord_up, , drop = FALSE], N_B); uB <- bin_avg_rows(hm$up_B[ord_up, , drop = FALSE], N_B)
  sA <- bin_avg_rows(hm$st_A[ord_st, , drop = FALSE], N_B); sB <- bin_avg_rows(hm$st_B[ord_st, , drop = FALSE], N_B)
  dA <- bin_avg_rows(hm$dn_A[ord_dn, , drop = FALSE], N_B); dB <- bin_avg_rows(hm$dn_B[ord_dn, , drop = FALSE], N_B)
  all_v <- c(uA[, win_cols], uB[, win_cols], sA[, win_cols], dA[, win_cols], dB[, win_cols])
  zmax <- ceiling(as.numeric(quantile(all_v, 0.89, na.rm = TRUE)) * 10) / 10
  zmin <- floor(as.numeric(quantile(c(uA[, 1:12], dB[, 1:12]), 0.10, na.rm = TRUE)) * 10) / 10
  if (zmax <= zmin + 0.4) zmax <- zmin + 0.8

  # 严格保留矩阵维度截断
  raw_m <- rbind(cbind(uA, matrix(NA_real_, N_B, XGAP), uB),
                 cbind(sA, matrix(NA_real_, N_B, XGAP), sB),
                 cbind(dA, matrix(NA_real_, N_B, XGAP), dB))
  raw_m[!is.na(raw_m) & raw_m < zmin] <- zmin
  raw_m[!is.na(raw_m) & raw_m > zmax] <- zmax
  tot_r <- nrow(raw_m)
  hm_dt <- data.table(row_y = rep(tot_r:1, times = XR_EN), col_x = rep(1:XR_EN, each = tot_r), val = as.vector(raw_m))

  p_bot <- ggplot(hm_dt, aes(x = col_x, y = row_y, fill = val)) +
    geom_raster() +
    annotate("rect", xmin = 0.5,         xmax = 110.5,       ymin = 0.5, ymax = tot_r + 0.5, fill = NA, colour = COL_RING, linewidth = 0.30) +
    annotate("rect", xmin = XR_ST - 0.5, xmax = XR_EN + 0.5, ymin = 0.5, ymax = tot_r + 0.5, fill = NA, colour = COL_RING, linewidth = 0.30) +
    annotate("segment", x = 0.5, xend = 110.5, y = c(N_B + 0.5, 2 * N_B + 0.5), yend = c(N_B + 0.5, 2 * N_B + 0.5), colour = COL_RING, linewidth = 0.32) +
    annotate("segment", x = XR_ST - 0.5, xend = XR_EN + 0.5, y = c(N_B + 0.5, 2 * N_B + 0.5), yend = c(N_B + 0.5, 2 * N_B + 0.5), colour = COL_RING, linewidth = 0.32) +
    scale_fill_gradientn(colours = BLUE_HM_HR, limits = c(zmin, zmax), breaks = c(zmin, zmax),
                         labels = sprintf("%.1f", c(zmin, zmax)), na.value = "white", name = NULL,
                         guide = guide_colorbar(barwidth = unit(1.3, "mm"), barheight = unit(17, "mm"),
                                                frame.colour = COL_RING, frame.linewidth = 0.26, ticks.colour = COL_RING)) +
    scale_x_continuous(breaks = c(10, 55.5, 101, XR_ST + 9, XR_ST + 54.5, XR_EN - 9),
                       labels = c("-3k", "Gene", "3k", "-3k", "Gene", "3k"),
                       sec.axis = sec_axis(~ ., breaks = c(55.5, XR_ST + 54.5), labels = c("2x", "4x")), expand = c(0, 0)) +
    scale_y_continuous(breaks = if (show_ylab) c(N_B * 0.5, N_B * 1.5, N_B * 2.5) else NULL,
                       labels = if (show_ylab) c("2x-up", "Stable", "4x-up") else NULL, expand = c(0, 0)) +
    theme_lean(bpt, frame = FALSE) +
    theme(axis.line = element_blank(),
          axis.text.x.bottom = element_text(size = 5.2),
          axis.text.x.top = element_text(size = 5.2, face = "bold"),
          axis.ticks.x.top = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = if (show_ylab) element_text(size = 5.2, face = "bold", angle = 90, hjust = 0.5) else element_blank(),
          legend.position = "right", legend.margin = margin(l = -0.3, unit = "mm"),
          plot.margin = margin(0.2, 0.7, 0.7, if (show_ylab) 1.0 else 0.6, "mm")) +
    labs(x = if (as_nm == "H3K4me3") "Scaled gene body (-3 kb .. +3 kb)" else " ", y = NULL)
  (p_top / p_bot) + plot_layout(heights = c(1.12, 2.55)) + PW_ZERO
}

p4e_leg <- ggplot(data.table(x = rep(1:2, 3), y = rep(1:3, each = 2),
                             grp = factor(rep(c("RB-up DEGs (4x)", "Stable genes", "RB-down DEGs (2x)"), each = 2),
                                          levels = c("RB-up DEGs (4x)", "Stable genes", "RB-down DEGs (2x)"))),
                  aes(x = x, y = y, colour = grp)) +
  geom_line(linewidth = 0.75) +
  scale_colour_manual(values = c("RB-up DEGs (4x)" = COL_RB, "Stable genes" = COL_STABLE, "RB-down DEGs (2x)" = COL_A056), name = NULL) +
  theme_void(base_family = "Arial") +
  theme(legend.position = "inside", legend.position.inside = c(0.5, 0.58), legend.direction = "horizontal",
        legend.key.width = unit(3.6, "mm"), legend.text = element_text(size = 5.3, face = "bold")) +
  coord_cartesian(xlim = c(10, 20), ylim = c(10, 20))

p4e <- (p4e_leg / wrap_plots(list(
  make_deg_chrom_col("ATAC-seq", TRUE, 5.3), make_deg_chrom_col("H3K4me3", FALSE, 5.3),
  make_deg_chrom_col("H3K27ac", FALSE, 5.3), make_deg_chrom_col("H3K27me3", FALSE, 5.3)
), nrow = 1)) + plot_layout(heights = c(0.08, 1)) + PW_ZERO

# ==============================================================================
# Row 3 (f | g | h): 原稿 image4 E 风格 GO/KEGG 气泡图 | image4 C 四象限散点 (M6) | OR & Rho 森林图 (H3K27me3 ns)
# ==============================================================================
enr <- copy(dat$enr_all[nchar(Description) <= 34])
enr_pick <- rbindlist(list(
  enr[direction == "RB-up"   & database == "GO",   head(.SD, 4L)],
  enr[direction == "RB-up"   & database == "KEGG", head(.SD, 2L)],
  enr[direction == "RB-down" & database == "GO",   head(.SD, 4L)],
  enr[direction == "RB-down" & database == "KEGG", head(.SD, 2L)]
))
enr_pick[, `:=`(neg_logFDR = -log10(pmax(p.adjust, 1e-35)),
                clean_desc = paste0(toupper(substr(Description, 1, 1)), substr(Description, 2, nchar(Description))),
                direction_lbl = factor(ifelse(direction == "RB-up", "4x-up", "2x-up"), levels = c("4x-up", "2x-up")))]
setorder(enr_pick, -direction_lbl, RichFactor)
enr_pick[, clean_desc := factor(clean_desc, levels = unique(clean_desc))]

mk_p4f <- function(bpt = 5.3, dot_rng = c(1.3, 2.7)) {
  ggplot(enr_pick, aes(x = RichFactor, y = clean_desc)) +
    geom_point(aes(size = Count, fill = neg_logFDR, shape = database), colour = COL_RING, stroke = 0.26, alpha = 0.94) +
    facet_grid(direction_lbl ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradientn(colours = PAL_ENR_HR, breaks = c(2, 10, 20), oob = scales::squish, name = "-logFDR") +
    scale_shape_manual(values = c("GO" = 21, "KEGG" = 22), guide = "none") +
    scale_size_continuous(range = dot_rng, breaks = c(30, 120), name = "Count") +
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.14)), n.breaks = 3) +
    theme_lean(bpt) +
    theme(panel.grid.major = element_line(colour = "#F1F5F9", linewidth = 0.22),
          panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.32),
          axis.text.y = element_text(size = 5.2),
          legend.position = "right", legend.spacing.y = unit(0.3, "mm"),
          legend.key.height = unit(1.7, "mm"), legend.margin = margin(l = -0.3, unit = "mm")) +
    labs(title = "GO & KEGG enrichment", x = "Rich factor", y = NULL)
}

# M6 对称顺式 (Promoter+Genic, 0% Distal) 四象限散点，复刻原稿 image4 C 四象限配色
qp <- copy(as.data.table(dat$quad_points)[abs(chrom_lfc) <= 3.2 & abs(rna_lfc) <= 9.8])
qs <- copy(as.data.table(dat$quad_summary))
q_assays <- c("H3K4me3", "H3K27ac", "ATAC-seq", "H3K27me3")
PAL_QUAD_HR <- c("Q1_ChromUp_RNAUp" = "#7A9E8E", "Q3_ChromDn_RNADn" = "#53728A",
                 "Q2_ChromDn_RNAUp" = "#A3B7C8", "Q4_ChromUp_RNADn" = "#D4AE82")

mk_quad_one <- function(i, bpt = 5.3, standalone = FALSE) {
  as_nm <- q_assays[i]
  sp <- qp[assay == as_nm]; ss <- qs[assay == as_nm]
  set.seed(100 + i)
  if (nrow(sp) > 4500L) sp <- sp[sample(.N, 4500L)]
  ggplot(sp, aes(x = chrom_lfc, y = rna_lfc, colour = quadrant)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "#71717A", linewidth = 0.24) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "#71717A", linewidth = 0.24) +
    geom_point(size = 0.42, alpha = 0.62, shape = 16, stroke = 0) +
    annotate("label", x =  3.35, y =  11.6, vjust = 1, hjust = 1, label = sprintf("n=%d", ss$Q1_Up_Up), size = 5.2 / .pt,
             colour = "#567A6B", fontface = "bold", family = "Arial", fill = alpha("white", 0.86), linewidth = 0, label.padding = unit(0.08, "mm")) +
    annotate("label", x = -3.35, y =  11.6, vjust = 1, hjust = 0, label = sprintf("n=%d", ss$Q2_Dn_Up), size = 5.2 / .pt,
             colour = "#4A5058", family = "Arial", fill = alpha("white", 0.86), linewidth = 0, label.padding = unit(0.08, "mm")) +
    annotate("label", x = -3.35, y = -11.6, vjust = 0, hjust = 0, label = sprintf("n=%d", ss$Q3_Dn_Dn), size = 5.2 / .pt,
             colour = "#4D6982", fontface = "bold", family = "Arial", fill = alpha("white", 0.86), linewidth = 0, label.padding = unit(0.08, "mm")) +
    annotate("label", x =  3.35, y = -11.6, vjust = 0, hjust = 1, label = sprintf("n=%d", ss$Q4_Up_Dn), size = 5.2 / .pt,
             colour = "#9E784E", family = "Arial", fill = alpha("white", 0.86), linewidth = 0, label.padding = unit(0.08, "mm")) +
    scale_colour_manual(values = PAL_QUAD_HR, guide = "none") +
    scale_x_continuous(breaks = c(-2, 0, 2)) +
    scale_y_continuous(breaks = c(-8, 0, 8)) +
    coord_cartesian(xlim = c(-3.55, 3.55), ylim = c(-12.4, 12.4), expand = FALSE) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.32),
          axis.title.y = if (standalone || i == 1L) element_text(size = 5.3) else element_blank(),
          axis.text.y  = if (standalone || i == 1L) element_text(size = 5.2) else element_blank(),
          axis.ticks.y = if (standalone || i == 1L) element_line(linewidth = 0.24) else element_blank()) +
    labs(title = as_nm, x = "Chrom log2FC", y = if (standalone || i == 1L) "DEG log2FC" else NULL)
}

qs_f <- copy(qs)[, `:=`(
  assay_s  = factor(fcase(assay == "H3K4me3", "K4me3", assay == "H3K27ac", "K27ac",
                          assay == "ATAC-seq", "ATAC", default = "K27me3"),
                    levels = rev(c("K4me3", "K27ac", "ATAC", "K27me3"))),
  sig_or   = ifelse(fisher_p   < 0.05, "sig", "ns"),
  star_or  = fcase(fisher_p   < 1e-10, "***", fisher_p   < 1e-3, "**", fisher_p   < 0.05, "*", default = "ns"),
  sig_rho  = ifelse(spearman_p < 0.05, "sig", "ns"),
  star_rho = fcase(spearman_p < 1e-10, "***", spearman_p < 1e-3, "**", spearman_p < 0.05, "*", default = "ns")
)]
# 确保 H3K27me3 在 M6 审计后诚实显示为 ns
stopifnot(qs_f[assay == "H3K27me3", star_or == "ns"])

mk_p4h_or <- function(bpt = 5.3) {
  ggplot(qs_f, aes(x = log2_OR, y = assay_s)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "#A1A1AA", linewidth = 0.26) +
    geom_errorbar(aes(xmin = log2_OR_low, xmax = log2_OR_high, colour = sig_or), orientation = "y", width = 0.22, linewidth = 0.42) +
    geom_point(aes(fill = sig_or), shape = 21, size = 1.80, colour = COL_RING, stroke = 0.30) +
    geom_text(aes(x = log2_OR_high + 0.25, label = star_or, colour = sig_or),
              hjust = 0, size = 5.2 / .pt, fontface = "bold", family = "Arial", show.legend = FALSE) +
    scale_colour_manual(values = c("sig" = COL_RB, "ns" = "#71717A"), guide = "none") +
    scale_fill_manual(values = c("sig" = COL_RB, "ns" = "white"), guide = "none") +
    scale_x_continuous(limits = c(-0.75, 4.45), breaks = c(0, 2, 4), labels = c("0", "2", "4")) +
    theme_lean(bpt) +
    theme(axis.text.y = element_text(face = "bold", size = 5.2)) +
    labs(title = "Cis-OR", x = "log2(OR)", y = NULL)
}

mk_p4h_rho <- function(bpt = 5.3, show_y = FALSE) {
  ggplot(qs_f, aes(x = spearman_rho, y = assay_s)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "#A1A1AA", linewidth = 0.26) +
    geom_errorbar(aes(xmin = rho_ci_low, xmax = rho_ci_high, colour = sig_rho), orientation = "y", width = 0.22, linewidth = 0.42) +
    geom_point(aes(fill = sig_rho), shape = 21, size = 1.80, colour = COL_RING, stroke = 0.30) +
    geom_text(aes(x = rho_ci_high + 0.025, label = star_rho, colour = sig_rho),
              hjust = 0, size = 5.2 / .pt, fontface = "bold", family = "Arial", show.legend = FALSE) +
    scale_colour_manual(values = c("sig" = COL_A056, "ns" = "#71717A"), guide = "none") +
    scale_fill_manual(values = c("sig" = COL_A056, "ns" = "white"), guide = "none") +
    scale_x_continuous(limits = c(-0.08, 0.56), breaks = c(0, 0.2, 0.4), labels = c("0", "0.2", "0.4")) +
    theme_lean(bpt) +
    theme(axis.text.y = if (show_y) element_text(face = "bold", size = 5.2) else element_blank(),
          axis.ticks.y = if (show_y) element_line(linewidth = 0.24) else element_blank()) +
    labs(title = "Spearman", x = "rho", y = NULL)
}

p4f <- mk_p4f(5.3, c(1.3, 2.6))
p4g <- wrap_plots(lapply(seq_along(q_assays), mk_quad_one, bpt = 5.3, standalone = FALSE), nrow = 1) + PW_ZERO
p4h <- (mk_p4h_or(5.3) | mk_p4h_rho(5.3, FALSE)) + plot_layout(widths = c(1.12, 1.00)) + PW_ZERO

# ==============================================================================
# Row 4 (i | j | k): 三层桑基流 | 原稿 image4 D 风格 22 个真实生物学重复单列 Z-score 热图 (M9!) | 桑基流箱线
# ==============================================================================
build_sankey_polygons <- function(sk_in) {
  sk <- copy(sk_in)
  sk[, `:=`(atac_st = factor(atac_st, levels = c("ATAC-down", "ATAC-stable", "ATAC-up")),
            hist_st = factor(hist_st, levels = c("ActiveMod-down", "ActiveMod-stable", "ActiveMod-up")),
            deg_class = factor(deg_class, levels = c("RB-down", "RB-up")),
            flow_type = factor(flow_type, levels = c("Type III: Uncoupled / buffered", "Type II: Concordant repressed", "Type I: Concordant activated")))]
  setorder(sk, atac_st, hist_st, deg_class)
  GAP <- 240
  calc_strata <- function(agg_dt, col_nm, x_ctr, tot_span) {
    agg <- copy(agg_dt); n_s <- nrow(agg); raw_h <- sum(agg$tot) + GAP * (n_s - 1L); y_cur <- (tot_span - raw_h) / 2
    agg[, `:=`(ymin = 0.0, ymax = 0.0, x = x_ctr)]
    for (i in seq_len(n_s)) { agg$ymin[i] <- y_cur; agg$ymax[i] <- y_cur + agg$tot[i]; y_cur <- agg$ymax[i] + GAP }
    setnames(agg, col_nm, "node"); agg
  }
  SPAN <- sum(sk$count) + 2 * GAP + 120
  st_a <- calc_strata(sk[, .(tot = sum(count)), by = atac_st],   "atac_st",   1.0, SPAN)
  st_h <- calc_strata(sk[, .(tot = sum(count)), by = hist_st],   "hist_st",   2.0, SPAN)
  st_r <- calc_strata(sk[, .(tot = sum(count)), by = deg_class], "deg_class", 3.0, SPAN)
  f1 <- sk[, .(cnt = sum(count)), by = .(n1 = atac_st, n2 = hist_st, flow_type)]
  setorder(f1, n1, n2, flow_type); f1 <- merge(f1, st_a[, .(n1 = node, y1_base = ymin)], by = "n1", sort = FALSE)
  f1[, y1_top := y1_base + cumsum(cnt), by = n1][, y1_bot := y1_top - cnt]
  setorder(f1, n2, n1, flow_type); f1 <- merge(f1, st_h[, .(n2 = node, y2_base = ymin)], by = "n2", sort = FALSE)
  f1[, y2_top := y2_base + cumsum(cnt), by = n2][, y2_bot := y2_top - cnt]
  f2 <- sk[, .(cnt = sum(count)), by = .(n1 = hist_st, n2 = deg_class, flow_type)]
  setorder(f2, n1, n2, flow_type); f2 <- merge(f2, st_h[, .(n1 = node, y1_base = ymin)], by = "n1", sort = FALSE)
  f2[, y1_top := y1_base + cumsum(cnt), by = n1][, y1_bot := y1_top - cnt]
  setorder(f2, n2, n1, flow_type); f2 <- merge(f2, st_r[, .(n2 = node, y2_base = ymin)], by = "n2", sort = FALSE)
  f2[, y2_top := y2_base + cumsum(cnt), by = n2][, y2_bot := y2_top - cnt]
  HW <- 0.18
  make_ribbon_dt <- function(f_dt, xL, xR, id_off = 0L) {
    tt <- seq(0, 1, length.out = 36L); ww <- 0.5 - 0.5 * cos(pi * tt); xs <- xL + (xR - xL) * tt
    rbindlist(lapply(seq_len(nrow(f_dt)), function(k) {
      r <- f_dt[k]; data.table(poly_id = id_off + k, flow_type = r$flow_type, x = c(xs, rev(xs)),
                               y = c(r$y1_top + (r$y2_top - r$y1_top) * ww, rev(r$y1_bot + (r$y2_bot - r$y1_bot) * ww)))
    }))
  }
  polys <- rbindlist(list(make_ribbon_dt(f1, 1.0 + HW, 2.0 - HW, 0L), make_ribbon_dt(f2, 2.0 + HW, 3.0 - HW, 1000L)))
  setorder(polys, flow_type, poly_id)
  strata_all <- rbindlist(list(st_a, st_h, st_r))[, `:=`(xmin = x - HW, xmax = x + HW, ymid = (ymin + ymax) / 2)]
  strata_all[, node_col := fcase(grepl("up$", as.character(node)), COL_RB, grepl("down$", as.character(node)), COL_A056, default = "#E5E2DC")]
  strata_all[, txt_col := ifelse(node_col == "#E5E2DC", COL_RING, "white")]
  strata_all[, short_lbl := fcase(grepl("up$", as.character(node)), sprintf("Up\n%s", comma(tot)),
                                  grepl("down$", as.character(node)), sprintf("Dn\n%s", comma(tot)),
                                  default = sprintf("Stb\n%s", comma(tot)))]
  list(polys = polys, strata = strata_all, span = SPAN)
}

sk_vis <- build_sankey_polygons(lit$sankey_dt)
n_t1 <- lit$sankey_dt[flow_type == "Type I: Concordant activated", sum(count)]
n_t2 <- lit$sankey_dt[flow_type == "Type II: Concordant repressed", sum(count)]

mk_p4i <- function(bpt = 5.4) {
  ggplot() +
    geom_polygon(data = sk_vis$polys, aes(x = x, y = y, group = poly_id, fill = flow_type, alpha = flow_type), colour = NA) +
    geom_rect(data = sk_vis$strata, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = sk_vis$strata$node_col, colour = COL_RING, linewidth = 0.25) +
    geom_text(data = sk_vis$strata, aes(x = x, y = ymid, label = short_lbl), colour = sk_vis$strata$txt_col, size = 5.2 / .pt, fontface = "bold", lineheight = 0.86, family = "Arial") +
    scale_fill_manual(
      values = c("Type I: Concordant activated" = COL_RB, "Type II: Concordant repressed" = COL_A056, "Type III: Uncoupled / buffered" = COL_NS_DOT_MOR),
      labels = c("Type I: Concordant activated" = sprintf("Act (%s)", comma(n_t1)),
                 "Type II: Concordant repressed" = sprintf("Rep (%s)", comma(n_t2)),
                 "Type III: Uncoupled / buffered" = "Buf"), name = NULL
    ) +
    scale_alpha_manual(values = c("Type I: Concordant activated" = 0.68, "Type II: Concordant repressed" = 0.68, "Type III: Uncoupled / buffered" = 0.40), guide = "none") +
    scale_x_continuous(breaks = c(1, 2, 3), labels = c("ATAC", "K4/K27ac", "RNA DEG"), limits = c(0.70, 3.30), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, sk_vis$span * 1.21), expand = c(0, 0), breaks = NULL) +
    theme_lean(bpt) +
    theme(axis.ticks.y = element_blank(), axis.text.x = element_text(size = 5.2, face = "bold"),
          legend.position = "inside", legend.position.inside = c(0.50, 0.94), legend.direction = "horizontal",
          legend.key.size = unit(1.5, "mm")) +
    labs(title = "Chromatin-to-RNA flow", x = "Regulatory layer", y = "DEGs (n = 6,027)")
}

# M9 核心升级: 绘制全部 22 个真实独立生物学重复列 (16 染色质 + 6 RNA) 的石板海军蓝-白-暖琥珀橙 Z-score 热图!
mk_rep22_zheatmap <- function(bundle_obj, ttl_str, bpt = 5.4) {
  idx_u <- which(bundle_obj$meta$cluster_grp == "Concordant RB-up")
  idx_d <- which(bundle_obj$meta$cluster_grp == "Concordant RB-down")
  # 对大集合做平滑行分箱防 PDF 膨胀，对 148 基因直接 1:1 真实单基因行展示!
  use_bin <- nrow(bundle_obj$meta) > 180L
  nu <- if (use_bin) 80L else length(idx_u)
  nd <- if (use_bin) 80L else length(idx_d)
  prep_m <- function(M) {
    if (use_bin) rbind(bin_avg_rows(M[idx_u, , drop = FALSE], nu), bin_avg_rows(M[idx_d, , drop = FALSE], nd))
    else rbind(M[idx_u, , drop = FALSE], M[idx_d, , drop = FALSE])
  }
  mods <- list(
    list(nm = "ATAC",   m = prep_m(bundle_obj$ATAC_rep4),    xs = c(1, 2, 3, 4)),
    list(nm = "K4me3",  m = prep_m(bundle_obj$H3K4me3_rep4), xs = c(5.6, 6.6, 7.6, 8.6)),
    list(nm = "K27ac",  m = prep_m(bundle_obj$H3K27ac_rep4), xs = c(10.2, 11.2, 12.2, 13.2)),
    list(nm = "K27me3", m = prep_m(bundle_obj$H3K27me3_rep4),xs = c(14.8, 15.8, 16.8, 17.8)),
    list(nm = "RNA",    m = prep_m(bundle_obj$RNA_rep6),     xs = c(19.4, 20.4, 21.4, 22.4, 23.4, 24.4))
  )
  nr_t <- nu + nd
  z_rows <- list()
  for (md in mods) {
    for (cj in seq_along(md$xs)) {
      vv <- md$m[, cj]
      vv[vv < -1.6] <- -1.6; vv[vv > 1.6] <- 1.6
      z_rows[[length(z_rows) + 1L]] <- data.table(x = md$xs[cj], y = nr_t:1, z = vv)
    }
  }
  z_dt   <- rbindlist(z_rows)
  hdr_dt <- data.table(x = sapply(mods, function(md) mean(md$xs)), y = nr_t + nr_t * 0.065,
                       lbl = sapply(mods, `[[`, "nm"))
  sub_brks <- c(1.5, 3.5, 6.1, 8.1, 10.7, 12.7, 15.3, 17.3, 20.4, 23.4)
  sub_lbls <- rep(c("2x", "4x"), 5)
  # 品种内部重复分割细白线
  v_geno <- c(2.5, 7.1, 11.7, 16.3, 21.9)

  ggplot(z_dt, aes(x = x, y = y, fill = z)) +
    geom_tile(width = 0.96, height = 1.0) +
    annotate("rect", xmin = 0.45, xmax = 24.95, ymin = nr_t + 0.5, ymax = nr_t * 1.13, fill = "#EFECE7") +
    geom_vline(xintercept = v_geno, colour = "white", linewidth = 0.28) +
    geom_hline(yintercept = nd + 0.5, linetype = "dashed", colour = COL_RING, linewidth = 0.34) +
    geom_hline(yintercept = nr_t + 0.5, colour = COL_RING, linewidth = 0.30) +
    geom_text(data = hdr_dt, aes(x = x, y = y, label = lbl), inherit.aes = FALSE, size = 5.2 / .pt, fontface = "bold", family = "Arial") +
    scale_fill_gradientn(colours = PAL_ZHM_HR, limits = c(-1.6, 1.6), breaks = c(-1.5, 0, 1.5), name = "Rep Z",
                         guide = guide_colorbar(barwidth = unit(1.3, "mm"), barheight = unit(16, "mm"),
                                                frame.colour = COL_RING, frame.linewidth = 0.26, ticks.colour = COL_RING)) +
    scale_x_continuous(breaks = sub_brks, labels = sub_lbls, limits = c(0.45, 24.95), expand = c(0, 0)) +
    scale_y_continuous(breaks = c(nd * 0.5, nd + nu * 0.5),
                       labels = c(sprintf("2x (%d)", length(idx_d)), sprintf("4x (%d)", length(idx_u))),
                       limits = c(0.5, nr_t * 1.13), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.32),
          axis.text.x = element_text(size = 5.2, face = "bold"),
          axis.text.y = element_text(size = 5.2, face = "bold", angle = 90, hjust = 0.5),
          axis.ticks.y = element_blank(), legend.margin = margin(l = -0.2, unit = "mm")) +
    labs(title = ttl_str, x = "22 biological replicates (2x | 4x)", y = NULL)
}

stb <- copy(lit$sankey_tier_box)
ft_map <- c("Type I: Concordant activated" = "Act", "Type III: Uncoupled / buffered" = "Buf", "Type II: Concordant repressed" = "Rep")
stb[, ft_s := factor(ft_map[flow_type], levels = c("Act", "Buf", "Rep"))]

make_tier_box_unit <- function(as_nm, yl, brks_y, show_leg = FALSE, show_ylab = FALSE, bpt = 5.3) {
  sd <- stb[assay == as_nm]
  ggplot(sd, aes(x = ft_s, y = val, fill = genotype)) +
    geom_boxplot(width = 0.60, position = position_dodge(0.70), outlier.shape = NA, colour = COL_RING, linewidth = 0.22, alpha = 0.88) +
    coord_cartesian(ylim = yl) +
    scale_y_continuous(breaks = brks_y) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"),
                      guide = if (show_leg) "legend" else "none", name = NULL) +
    theme_lean(bpt) +
    theme(legend.position = if (show_leg) "inside" else "none", legend.position.inside = c(0.50, 0.93), legend.direction = "horizontal",
          legend.key.size = unit(1.45, "mm"),
          axis.text.x = element_text(size = 5.2, face = "bold"),
          axis.title.y = if (show_ylab) element_text(size = 5.3) else element_blank()) +
    labs(title = as_nm, x = "Flow class", y = if (show_ylab) "log2(Sig + 1)" else NULL)
}

p4i <- mk_p4i(5.4)
p4j <- mk_rep22_zheatmap(lit$coupled_rep22_5mod, sprintf("5-modality coupled DEGs (n=%d, 22 reps)", nrow(lit$coupled_rep22_5mod$meta)), 5.4)
p4k <- (make_tier_box_unit("RNA-seq",  c(0, 12.6), c(0, 4, 8, 12),      TRUE,  TRUE,  5.3) |
        make_tier_box_unit("ATAC-seq", c(0, 0.96), c(0, 0.4, 0.8),      FALSE, FALSE, 5.3) |
        make_tier_box_unit("H3K27ac",  c(0, 1.32), c(0, 0.5, 1.0),      FALSE, FALSE, 5.3)) + PW_ZERO

# ==============================================================================
# Row 5 (l): 复刻原稿 image5 C (FLS2) 风格 45° Hi-C 三角 + 灰梯形 + 薰衣草紫高亮带 10 轨 IGV (E2FB | FLS2 | PYL4)
# ==============================================================================
plot_locus_panel <- function(bd, title_tag, show_hic_bar = FALSE, bpt = 5.3) {
  inf <- copy(bd$info)
  inf[, disp_clean := clean_gene_lbl(display_name)]
  h_st <- bd$win_hic[1] / 1e6; h_en <- bd$win_hic[2] / 1e6
  w_st <- bd$win_trk[1] / 1e6; w_en <- bd$win_trk[2] / 1e6
  hd <- copy(bd$hic_diff)[, dist := s2 - s1][dist <= 180000L & (bal_A > 0 | bal_B > 0)]
  if (nrow(hd) > 0) {
    m_all <- median(hd$diff_log2, na.rm = TRUE); s_all <- max(0.65, mad(hd$diff_log2, na.rm = TRUE))
    hd[, diff_norm := (diff_log2 - m_all) / s_all]
  } else hd[, diff_norm := numeric(0)]
  bw <- 10000 / 1e6; id_v <- seq_len(nrow(hd)); xm <- (hd$s1 + hd$s2) / 2e6; yd <- hd$dist / 1e6
  poly_dt <- data.table(id = rep(id_v, each = 4L), x = as.vector(rbind(xm - bw / 2, xm, xm + bw / 2, xm)),
                        y = as.vector(rbind(yd, yd + bw, yd, pmax(0, yd - bw))), val = rep(pmax(-2.0, pmin(2.0, hd$diff_norm)), each = 4L))
  p_hic <- ggplot(poly_dt, aes(x = x, y = y, group = id, fill = val)) +
    geom_polygon(colour = NA, alpha = 0.94) +
    annotate("segment", x = h_st, xend = h_en, y = 0, yend = 0, colour = COL_RING, linewidth = 0.34) +
    annotate("rect", xmin = w_st, xmax = w_en, ymin = 0, ymax = 0.018, fill = COL_RING) +
    scale_fill_gradientn(
      colours = DIV_COLS_LEAN,
      limits = c(-2.0, 2.0), breaks = c(-2, 2), labels = c("-2", "2"), name = "Hi-C z  ",
      guide = if (show_hic_bar) guide_colourbar(
        direction = "horizontal",
        theme = theme(legend.key.width = unit(3.8, "mm"), legend.key.height = unit(1.0, "mm"),
                      legend.title = element_text(size = 5.2, face = "bold", margin = margin(r = 1.6, unit = "mm")),
                      legend.text  = element_text(size = 5.2))
      ) else "none"
    ) +
    scale_x_continuous(limits = c(h_st, h_en), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 0.19), expand = c(0, 0)) +
    theme_void(base_family = "Arial") +
    theme(plot.title = element_text(face = "bold", size = bpt + 0.2, colour = COL_RING, hjust = 0.5, margin = margin(b = 0.5, unit = "mm")),
          legend.position = if (show_hic_bar) "inside" else "none",
          legend.position.inside = c(-0.18, 0.95),
          legend.justification = c(0, 1),
          legend.background = element_rect(fill = alpha("white", 0.90), colour = NA),
          plot.margin = margin(0.4, 1.0, 0.0, 12.8, "mm")) +
    labs(title = title_tag)

  f_l <- (w_st - h_st) / (h_en - h_st); f_r <- (w_en - h_st) / (h_en - h_st)
  p_trap <- ggplot(data.table(x = c(f_l, f_r, 1, 0), y = c(1, 1, 0, 0)), aes(x = x, y = y)) +
    geom_polygon(fill = "#DAD6CF", alpha = 0.72) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void() + theme(plot.margin = margin(0.0, 1.0, 0.0, 12.8, "mm"))

  trk <- copy(bd$tracks)
  trk_as <- c("RNA-seq", "ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3")
  trk[, assay := factor(assay, levels = trk_as)]
  trk_lev <- as.vector(rbind(paste0(trk_as, " (2x)"), paste0(trk_as, " (4x)")))
  trk[, track_id := factor(paste0(assay, " (", ifelse(genotype == "A056", "2x", "4x"), ")"), levels = trk_lev)]
  r_cut <- bd$win_trk[2] - 0.155 * (bd$win_trk[2] - bd$win_trk[1])
  ym_dt <- trk[, {
    in_core   <- pos >= (inf$start - 8000L) & pos <= (inf$end + 8000L)
    v_use     <- if (any(in_core) && max(cpm[in_core], na.rm = TRUE) > 0.25) cpm[in_core] else cpm
    core_ymax <- quantile(v_use, 0.995, na.rm = TRUE) * 1.18
    max_right <- if (any(pos >= r_cut)) max(cpm[pos >= r_cut], na.rm = TRUE) else 0
    .(ymax = round(max(core_ymax, max_right / 0.36, 0.6), 1))
  }, by = assay]
  trk <- merge(trk, ym_dt, by = "assay", sort = FALSE)[, y_norm := pmin(1.0, cpm / ymax)]
  tags <- unique(trk[, .(track_id, ymax)])[, `:=`(x_pos = w_en - (w_en - w_st) * 0.008, y_pos = 1.40, tag = sprintf("[0-%.1f]", ymax))]
  g_hl <- data.table(xmin = inf$start / 1e6 - 0.0007, xmax = inf$end / 1e6 + 0.0007)

  # 莫兰迪柔雾藕荷灰紫纵向调控高亮带 + 莫兰迪组学模态专属轨道
  p_trk <- ggplot(trk, aes(x = pos / 1e6, y = y_norm)) +
    geom_rect(data = g_hl, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1.46), inherit.aes = FALSE, fill = COL_HL_BAND_MOR, alpha = 0.85) +
    geom_ribbon(aes(ymin = 0, ymax = y_norm, fill = assay), alpha = 0.92) +
    geom_label(data = tags, aes(x = x_pos, y = y_pos, label = tag), inherit.aes = FALSE, hjust = 1, vjust = 1,
               size = 5.2 / .pt, colour = COL_RING, family = "Arial",
               fill = alpha("white", 0.88), linewidth = 0, label.padding = unit(0.05, "mm")) +
    facet_grid(track_id ~ ., switch = "y") +
    scale_fill_manual(values = PAL_TRK_ASSAY, guide = "none") +
    scale_x_continuous(limits = c(w_st, w_en), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1.46), expand = c(0, 0), breaks = NULL) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = "#D4D4D8", fill = NA, linewidth = 0.22),
          panel.spacing.y = unit(0.16, "mm"), strip.background = element_blank(),
          strip.text.y.left = element_text(angle = 0, hjust = 1, size = 5.2, face = "bold", colour = COL_RING),
          axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
          plot.margin = margin(0.0, 1.0, 0.0, 0.5, "mm"))

  gn <- copy(bd$genes); ex <- copy(bd$exons)
  gn[, `:=`(is_target = gene_id == inf$gene_id, y_row = ifelse(strand == "+", 1.62, 1.02), mid = (start + end) / 2e6)]
  ex <- merge(ex, gn[, .(gene_id, y_row, is_target)], by = "gene_id")
  t_mid <- (inf$start + inf$end) / 2e6
  gn[, lbl := fifelse(is_target, inf$disp_clean,
                      fifelse(mid > w_st + 0.0085 & mid < w_en - 0.0085 & abs(mid - t_mid) > 0.011, sub("^A157_", "", gene_id), ""))]
  gn_lbl <- gn[nzchar(lbl)][order(-is_target)]
  gn_lbl[, `:=`(lx = mid, ly = fifelse(strand == "+", 2.22, 0.42), hj = 0.50)]

  p_gn <- ggplot() +
    geom_rect(data = g_hl, aes(xmin = xmin, xmax = xmax, ymin = 0.0, ymax = 2.74), fill = COL_HL_BAND_MOR, alpha = 0.85) +
    geom_segment(data = gn, aes(x = start / 1e6, xend = end / 1e6, y = y_row, yend = y_row, colour = is_target), linewidth = 0.36) +
    geom_rect(data = ex, aes(xmin = start / 1e6, xmax = end / 1e6, ymin = y_row - 0.13, ymax = y_row + 0.13, fill = is_target)) +
    geom_text(data = gn_lbl, aes(x = lx, y = ly, label = lbl, hjust = hj,
                                 fontface = ifelse(is_target, "bold.italic", "plain"), colour = is_target),
              size = 5.2 / .pt, family = "Arial", check_overlap = TRUE) +
    scale_fill_manual(values = c("TRUE" = "#4D6982", "FALSE" = "#7C8189"), guide = "none") +
    scale_colour_manual(values = c("TRUE" = "#4D6982", "FALSE" = "#7C8189"), guide = "none") +
    scale_x_continuous(limits = c(w_st, w_en), expand = c(0, 0), labels = function(x) sprintf("%.3f", x)) +
    scale_y_continuous(limits = c(0.0, 2.74), expand = c(0, 0), breaks = NULL) +
    theme_lean(bpt, frame = FALSE) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.x = element_text(size = 5.2),
          plot.margin = margin(0.0, 1.0, 0.8, 12.8, "mm")) +
    labs(x = paste0(sub("^A157_chr", "Chr", inf$chr), " (Mb)"), y = NULL)

  (p_hic / p_trap / p_trk / p_gn) + plot_layout(heights = c(0.68, 0.11, 2.72, 1.00)) + PW_ZERO
}

bd_act  <- dat$loci_bundles$Main_Activated
bd_fls2 <- dat$loci_bundles$Supp_Activated_FLS2
bd_rep  <- dat$loci_bundles$Main_Repressed
p4l_1 <- plot_locus_panel(bd_act,  "Activated cell-cycle TF: E2FB", FALSE, 5.3)
p4l_2 <- plot_locus_panel(bd_fls2, "Activated immune receptor: FLS2", FALSE, 5.3)
p4l_3 <- plot_locus_panel(bd_rep,  "Cis-repressed ABA sensor: PYL4", TRUE,  5.3)
p4l   <- (p4l_1 | p4l_2 | p4l_3) + PW_ZERO

# ==============================================================================
# Track 1: 组装 Fig. 4 整页主图 (183 x 247 mm, 12 面板 a-l)
# ==============================================================================
panels_fig4 <- list(
  list(panel = "a", plot = p4a, x =   2.0, y_top =   2.8, w =  39.6, h = 40.5),
  list(panel = "b", plot = p4b, x =  43.6, y_top =   2.8, w =  50.4, h = 40.5),
  list(panel = "c", plot = p4c, x =  96.0, y_top =   2.8, w =  32.5, h = 40.5),
  list(panel = "d", plot = p4d, x = 130.5, y_top =   2.8, w =  50.5, h = 40.5),

  list(panel = "e", plot = p4e, x =   2.0, y_top =  45.2, w = 179.0, h = 62.5),

  list(panel = "f", plot = p4f, x =   2.0, y_top = 109.6, w =  60.5, h = 43.5),
  list(panel = "g", plot = p4g, x =  64.5, y_top = 109.6, w =  74.0, h = 43.5),
  list(panel = "h", plot = p4h, x = 140.5, y_top = 109.6, w =  40.5, h = 43.5),

  list(panel = "i", plot = p4i, x =   2.0, y_top = 155.0, w =  53.0, h = 42.0),
  list(panel = "j", plot = p4j, x =  57.0, y_top = 155.0, w =  67.0, h = 42.0),
  list(panel = "k", plot = p4k, x = 126.0, y_top = 155.0, w =  55.0, h = 42.0),

  list(panel = "l", plot = p4l, x =   2.0, y_top = 198.9, w = 179.0, h = 46.1)
)

coord_fig4 <- assemble_clean_page(
  panels         = panels_fig4,
  out_dir        = DIR_PLOT4,
  composite_stem = "Fig4_assembled",
  main_plot_stem = file.path(DIR_PLOT4, "Fig4_染色质特征与转录差异整合总图"),
  fig_tag        = "Fig4",
  page_w         = 183,
  page_h         = 247
)
fwrite(coord_fig4, file.path(DIR_PLOT4, "AI_layout_coordinates_Fig4.tsv"), sep = "\t")

# Track 2: 导出 Fig. 4 自然比例独立单图库
save_f4(mk_p4a(6.4, TRUE),                "Fig4a_cross_genotype_transcriptome",  68, 68)
save_f4(mk_p4b(6.4, 0.9, 0.8),            "Fig4b_DEG_volcano_clean_symbols",     98, 72)
save_f4(mk_p4c(6.4, 0.9, 0.8),            "Fig4c_abundance_violin",              72, 66)
save_f4(mk_p4d(6.3, c(1.5, 3.8), 0.9, 0.8), "Fig4d_concordant_marker_dotplot",   94, 82)
save_f4(p4e,                              "Fig4e_DEG_chromatin_deeptools_heatmaps", 180, 92)
save_f4(mk_p4f(6.3, c(1.8, 3.8)),         "Fig4f_GO_KEGG_dotplot_HR_style",     108, 78)
save_f4(wrap_plots(lapply(seq_along(q_assays), mk_quad_one, bpt = 6.1, standalone = FALSE), nrow = 1),
        "Fig4g_four_quadrant_cis_scatters", 164, 66)
save_f4((mk_p4h_or(6.3) | mk_p4h_rho(6.3, FALSE)) + plot_layout(widths = c(1.12, 1.00)),
        "Fig4h_concordance_OR_and_rho", 92, 64)
save_f4(mk_p4i(6.3),                      "Fig4i_three_layer_Sankey_flow",       94, 72)
save_f4(mk_rep22_zheatmap(lit$coupled_rep22_5mod, "148 5-modality coupled DEGs (22 biological replicates)", 6.2),
        "Fig4j_148_5modality_22replicate_Zheatmap", 118, 78)
save_f4(p4k,                              "Fig4k_flow_class_multiomics_boxplots", 122, 66)
save_f4(p4l,                              "Fig4l_representative_3D_epigenome_loci", 183, 86)

# ==============================================================================
# 2. Fig. S4 (9 面板 a-i, 183 x 247 mm): 融合 M4 STAR mm10 重跑验证 + M9 Top 440 四活性模态 22 重复热图
# ==============================================================================
s_lbl6 <- c("2x-1", "2x-2", "2x-3", "4x-1", "4x-2", "4x-3")
rcor <- copy(f1_cor); colnames(rcor) <- s_lbl6; rownames(rcor) <- s_lbl6
rc_dt <- as.data.table(as.table(rcor))
setnames(rc_dt, c("s1", "s2", "r"))
rc_dt[, `:=`(s1 = factor(s1, levels = s_lbl6), s2 = factor(s2, levels = rev(s_lbl6)))]
PAL_COR_HR <- PAL_COR_MOR

mk_s4a <- function(bpt = 5.4, standalone = FALSE) {
  ggplot(rc_dt, aes(x = s1, y = s2, fill = r)) +
    geom_tile(colour = "white", linewidth = 0.28) +
    geom_text(aes(label = sprintf("%.2f", r)),
              size = (if (standalone) 5.6 else 5.2) / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    scale_fill_gradientn(
      colours = PAL_COR_HR, limits = c(min(rc_dt$r) - 0.02, 1.0), breaks = c(0.80, 0.90, 1.00), name = "r",
      guide = guide_colorbar(barwidth = unit(if (standalone) 1.6 else 1.2, "mm"),
                             barheight = unit(if (standalone) 20 else 15, "mm"),
                             frame.colour = COL_RING, frame.linewidth = 0.26, ticks.colour = COL_RING)
    ) +
    coord_fixed(expand = FALSE) +
    theme_lean(bpt) +
    theme(axis.text.x = element_text(size = 5.2, face = "bold"),
          axis.text.y = element_text(size = 5.2, face = "bold"),
          legend.position = "right", legend.margin = margin(l = -0.2, unit = "mm")) +
    labs(title = "RNA log2(TPM+1) r", x = "Library", y = NULL)
}

# S4b (M4 服务器重跑核心验证 1!): STAR mm10 vs mm2 全基因组 log2FC 1:1 密度散点图 (r = 0.969)
mm_cmp <- copy(as.data.table(dat$m4_all_mm10_vs_mm2)[!is.na(lfc_mm2) & !is.na(lfc_mm10)])
r_mm10 <- cor(mm_cmp$lfc_mm2, mm_cmp$lfc_mm10)
mm_cmp[, `:=`(x = pmax(-11, pmin(11, lfc_mm2)), y = pmax(-11, pmin(11, lfc_mm10)))]
kd_m4 <- MASS::kde2d(mm_cmp$x, mm_cmp$y, n = 75)
ix_m4 <- pmax(1L, pmin(75L, findInterval(mm_cmp$x, kd_m4$x)))
iy_m4 <- pmax(1L, pmin(75L, findInterval(mm_cmp$y, kd_m4$y)))
mm_cmp[, dens := kd_m4$z[cbind(ix_m4, iy_m4)]]
set.seed(202612)
mm_sub <- mm_cmp[sample(.N, min(.N, 6500L))][order(dens)]

mk_s4b <- function(bpt = 5.4, standalone = FALSE) {
  ggplot(mm_sub, aes(x = x, y = y, colour = dens)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = COL_RING, linewidth = 0.26) +
    geom_point(size = 0.38, shape = 16, stroke = 0) +
    annotate("label", x = -10.4, y = 10.4, hjust = 0, vjust = 1,
             label = sprintf("r = %.3f\n32/35 FDR<0.05\n35/35 P<0.05", r_mm10),
             size = 5.2 / .pt, fontface = "bold", lineheight = 0.88, family = "Arial",
             colour = COL_RING, fill = alpha("white", 0.88), linewidth = 0, label.padding = unit(0.15, "mm")) +
    scale_colour_gradientn(colours = DENS_COLS_MOR, guide = "none") +
    scale_x_continuous(breaks = c(-8, 0, 8)) +
    scale_y_continuous(breaks = c(-8, 0, 8)) +
    { if (standalone) coord_fixed(xlim = c(-11.4, 11.4), ylim = c(-11.4, 11.4), expand = FALSE)
      else coord_cartesian(xlim = c(-11.4, 11.4), ylim = c(-11.4, 11.4), expand = FALSE) } +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.34),
          plot.margin = margin(1.5, 1.0, 1.4, 1.0, "mm")) +
    labs(title = "STAR mm10 vs mm2", x = "mm2 log2(4x / 2x)", y = "mm10 log2(4x / 2x)")
}

# S4c (M4 服务器重跑核心验证 2!): 完好外显子 DNA IgG 可比对度 + STAR mm10 + 启动子染色质 NLR/防御四重证据
qp_m4 <- copy(as.data.table(dat$m4_quad_proof))
qp_m4[, `:=`(
  pool_s = factor(ifelse(grepl("Intact", alignment_and_universe), "mm10 + Intact DNA", "mm10 All Genes"),
                  levels = c("mm10 All Genes", "mm10 + Intact DNA")),
  term_s = factor(ifelse(grepl("ADP", term_name), "ADP binding (NLR)", "Defense response"),
                  levels = c("ADP binding (NLR)", "Defense response")),
  neg_logP = -log10(fisher_P)
)]

mk_s4c <- function(bpt = 5.4) {
  ggplot(qp_m4, aes(x = term_s, y = fold_enrichment, fill = pool_s)) +
    geom_hline(yintercept = 1.0, linetype = "dashed", colour = "#71717A", linewidth = 0.26) +
    geom_col(position = position_dodge(0.68), width = 0.58, colour = COL_RING, linewidth = 0.22) +
    geom_text(aes(y = fold_enrichment + 0.14, label = sprintf("%.1fx\n***", fold_enrichment)),
              position = position_dodge(0.68), size = 5.2 / .pt, lineheight = 0.86, fontface = "bold", family = "Arial") +
    scale_fill_manual(values = c("mm10 All Genes" = COL_A056, "mm10 + Intact DNA" = COL_CONS), name = NULL) +
    scale_y_continuous(limits = c(0, 3.55), breaks = c(0, 1, 2, 3), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.54, 0.90),
          legend.key.size = unit(1.45, "mm"),
          axis.text.x = element_text(size = 5.2, face = "bold"),
          plot.margin = margin(1.5, 1.0, 1.4, 1.0, "mm")) +
    labs(title = "Intact-DNA NLR loss (M4)", x = "GO functional term", y = "RB-down fold enrich.")
}

c4c <- copy(dat$c4_curves)
mk_s4d_one <- function(as_nm, show_y = FALSE, leg_mode = "none", bpt = 5.4) {
  sd <- rbindlist(list(
    c4c[assay == as_nm, .(bin_idx, deg_class, genotype = "2x", val = A056_enrich)],
    c4c[assay == as_nm, .(bin_idx, deg_class, genotype = "4x", val = RB_enrich)]
  ))[, genotype := factor(genotype, levels = c("4x", "2x"))]
  show_col <- leg_mode %in% c("col", "both")
  show_lty <- leg_mode %in% c("lty", "both")
  leg_pos  <- if (leg_mode == "col") c(0.73, 0.85) else c(0.50, 0.90)
  ggplot(sd, aes(x = bin_idx, y = val, colour = deg_class, linetype = genotype)) +
    geom_vline(xintercept = c(30.5, 80.5), linetype = "dotted", colour = "#D4D4D8", linewidth = 0.24) +
    geom_line(linewidth = 0.54, key_glyph = "path") +
    scale_colour_manual(values = c("RB-up" = COL_RB, "Stable" = COL_STABLE, "RB-down" = COL_A056),
                        labels = c("RB-up" = "4x-up", "Stable" = "Stable", "RB-down" = "2x-up"),
                        guide = if (show_col) guide_legend(order = 1) else "none", name = NULL) +
    scale_linetype_manual(values = c("4x" = "solid", "2x" = "22"),
                          labels = c("4x" = "4x", "2x" = "2x"),
                          guide = if (show_lty) guide_legend(order = 2, override.aes = list(colour = COL_RING)) else "none", name = NULL) +
    scale_x_continuous(breaks = c(1, 30.5, 80.5, 110), labels = c("-3", "TSS", "TES", "3k"), expand = c(0.025, 0.025)) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.24))) +
    theme_lean(bpt) +
    theme(legend.position = if (leg_mode != "none") "inside" else "none",
          legend.position.inside = leg_pos,
          legend.key.height = unit(1.4, "mm"), legend.key.width = unit(2.6, "mm"),
          axis.text.x = element_text(size = 5.2),
          axis.title.y = if (show_y) element_text(size = 5.3) else element_blank()) +
    labs(title = as_nm, x = "Gene body (-3..3 kb)", y = if (show_y) "Signal / IgG" else NULL)
}
p_s4d <- (mk_s4d_one("ATAC-seq", TRUE,  "none", 5.4) |
          mk_s4d_one("H3K4me3",  FALSE, "col",  5.4) |
          mk_s4d_one("H3K27ac",  FALSE, "lty",  5.4) |
          mk_s4d_one("H3K27me3", FALSE, "none", 5.4)) + PW_ZERO

# S4e: M6 三套顺式与归一化敏感性口径 (GeneCis RiP vs Promoter-only vs IgG-calibrated) 对齐验证
m6_s3 <- rbindlist(list(
  copy(as.data.table(dat$quad_summary))[, .(assay, log2_OR, fisher_p, reg = "GeneCis (RiP)")],
  copy(as.data.table(dat$quad_prom_only))[, .(assay, log2_OR, fisher_p, reg = "Promoter-only")],
  copy(as.data.table(dat$quad_igg_cal))[, .(assay, log2_OR, fisher_p, reg = "IgG-calibrated")]
))
m6_s3[, `:=`(
  as_s  = factor(fcase(assay == "H3K4me3", "K4", assay == "H3K27ac", "27ac", assay == "ATAC-seq", "ATAC", default = "27me"),
                 levels = c("K4", "27ac", "ATAC", "27me")),
  reg_f = factor(reg, levels = c("GeneCis (RiP)", "Promoter-only", "IgG-calibrated"))
)]

mk_s4e <- function(bpt = 5.4) {
  ggplot(m6_s3, aes(x = as_s, y = log2_OR, fill = reg_f)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "#71717A", linewidth = 0.26) +
    geom_col(position = position_dodge(0.74), width = 0.66, colour = COL_RING, linewidth = 0.20) +
    annotate("text", x = 4, y = 0.92, label = "all ns", size = 5.2 / .pt, fontface = "bold", colour = "#52525B", family = "Arial") +
    scale_fill_manual(values = c("GeneCis (RiP)" = COL_RB, "Promoter-only" = COL_OCHRE_MOR, "IgG-calibrated" = COL_CONS), name = NULL) +
    scale_y_continuous(limits = c(-0.4, 3.85), breaks = c(0, 1.5, 3.0), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.62, 0.85),
          legend.key.size = unit(1.45, "mm"),
          axis.text.x = element_text(face = "bold", size = 5.2)) +
    labs(title = "Cis-coupling sensitivity (M6)", x = "Chromatin mark", y = "Concordance log2(OR)")
}

enr_all <- copy(dat$enr_all[nchar(Description) <= 38])
used_ids <- enr_pick$ID
enr_rem <- enr_all[!ID %in% used_ids][order(p.adjust)][1:min(.N, 11L)]
enr_rem[, `:=`(neg_logFDR = -log10(pmax(p.adjust, 1e-30)),
               clean_desc = paste0(toupper(substr(Description, 1, 1)), substr(Description, 2, nchar(Description))))]
setorder(enr_rem, RichFactor)
enr_rem[, clean_desc := factor(clean_desc, levels = unique(clean_desc))]

mk_s4f <- function(bpt = 5.4, dot_rng = c(1.4, 2.9)) {
  ggplot(enr_rem, aes(x = RichFactor, y = clean_desc)) +
    geom_point(aes(size = Count, fill = neg_logFDR, shape = database), colour = COL_RING, stroke = 0.26) +
    scale_fill_gradientn(colours = PAL_ENR_HR, breaks = c(2, 6, 12), oob = scales::squish, name = "-logFDR") +
    scale_shape_manual(values = c("GO" = 21, "KEGG" = 22), name = "DB") +
    scale_size_continuous(range = dot_rng, breaks = c(20, 80), name = "Count") +
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.14))) +
    theme_lean(bpt) +
    theme(panel.grid.major = element_line(colour = "#F1F5F9", linewidth = 0.22),
          panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.32),
          axis.text.y = element_text(size = 5.2), legend.position = "right",
          legend.spacing.y = unit(0.3, "mm"), legend.key.height = unit(1.7, "mm"), legend.margin = margin(l = -0.3, unit = "mm")) +
    labs(title = "Extended GO & KEGG functional terms of DEGs", x = "Rich factor", y = NULL)
}

# S4g: M9 透明对照 — Top 440 四活性模态同向协同 DEGs (不强制约束 H3K27me3) 的 22 真实重复 Z-score 热图
p_s4g <- mk_rep22_zheatmap(lit$coupled_rep22_4act, "4-active-mod DEGs (n=440, 22 reps)", 5.3)

p_s4h <- plot_locus_panel(dat$loci_bundles$Supp_Discordant_Q2, "Discordant Q2 locus (Chrom-down / RNA-up): 09G005640", FALSE, 5.3)
p_s4i <- plot_locus_panel(dat$loci_bundles$Supp_Discordant_Q4, "Discordant Q4 locus (Chrom-up / RNA-down): UGT85A1",  TRUE,  5.3)

panels_s4 <- list(
  list(panel = "a", plot = mk_s4a(5.4, FALSE), x =   2.0, y_top =   2.8, w =  51.5, h = 45.0),
  list(panel = "b", plot = mk_s4b(5.4, FALSE), x =  55.5, y_top =   2.8, w =  61.5, h = 45.0),
  list(panel = "c", plot = mk_s4c(5.4),        x = 119.0, y_top =   2.8, w =  62.0, h = 45.0),

  list(panel = "d", plot = p_s4d,              x =   2.0, y_top =  49.8, w = 116.0, h = 48.0),
  list(panel = "e", plot = mk_s4e(5.4),        x = 120.0, y_top =  49.8, w =  61.0, h = 48.0),

  list(panel = "f", plot = mk_s4f(5.4),        x =   2.0, y_top =  99.8, w = 104.0, h = 50.0),
  list(panel = "g", plot = p_s4g,              x = 108.0, y_top =  99.8, w =  73.0, h = 50.0),

  list(panel = "h", plot = p_s4h,              x =   2.0, y_top = 151.8, w =  88.0, h = 93.2),
  list(panel = "i", plot = p_s4i,              x =  93.0, y_top = 151.8, w =  88.0, h = 93.2)
)

coord_s4 <- assemble_clean_page(
  panels         = panels_s4,
  out_dir        = DIR_PLOT4,
  composite_stem = "FigS4_assembled",
  main_plot_stem = file.path(DIR_PLOT4, "FigS4_STAR放宽错配重跑验证与异向基因座附图"),
  fig_tag        = "FigS4",
  page_w         = 183,
  page_h         = 247
)
fwrite(coord_s4, file.path(DIR_PLOT4, "AI_layout_coordinates_FigS4.tsv"), sep = "\t")

# Track 2: 导出 Fig. S4 自然比例独立单图库
save_s4(mk_s4a(6.3, TRUE),  "FigS4a_RNA_replicate_correlation",           78, 74)
save_s4(mk_s4b(6.3, TRUE),  "FigS4b_STAR_mm10_vs_mm2_log2FC_density",     76, 76)
save_s4(mk_s4c(6.3),        "FigS4c_intact_DNA_NLR_defense_enrichment",   84, 68)
save_s4(p_s4d,              "FigS4d_DEG_class_metagene_curves",          172, 66)
save_s4(mk_s4e(6.3),        "FigS4e_cis_coupling_3regime_sensitivity",    84, 66)
save_s4(mk_s4f(6.3),        "FigS4f_extended_GO_KEGG_dotplot",           118, 74)
save_s4(mk_rep22_zheatmap(lit$coupled_rep22_4act, "Top 440 4-active-modality DEGs (22 replicates)", 6.2),
        "FigS4g_440_4active_22replicate_Zheatmap",                       118, 78)
save_s4(p_s4h,              "FigS4h_discordant_Q2_09G005640_locus",       98, 92)
save_s4(p_s4i,              "FigS4i_discordant_Q4_UGT85A1_locus",         98, 92)

# 生成 40 道青线水平对齐终检图 + 独立单图巡检拼表
run_lean_visual_qa(
  composite_pngs = c(file.path(DIR_PLOT4, "Fig4_assembled.png"), file.path(DIR_PLOT4, "FigS4_assembled.png")),
  standalone_dir = DIR_SA_F4_G,
  scratch_dir    = SCRATCH_QA
)
run_lean_visual_qa(
  composite_pngs = character(0),
  standalone_dir = DIR_SA_S4_G,
  scratch_dir    = SCRATCH_QA
)

cat("==== [DONE] Fig. 4 + Fig. S4 原稿风格重绘与青线终检图生成完毕! ====\n")
