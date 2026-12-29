#!/usr/bin/env Rscript
# ==============================================================================
# 03_plot_fig2_and_S2.R — Fig. 2 与 Fig. S2 出版级主附图双轨矢量绘制
# 基于 M1-M11/Mo1-Mo13 定稿数据
# 重绘 Fig. 2 (11 面板 a-k, 183 x 247 mm + 自然比例单图库) 与 Fig. S2 (9 面板 a-i, 183 x 247 mm + 单图库)：
#   - 继承原稿配色体系: A056 深钢蓝 (#245B82) / RB 暖赤陶红 (#C95438) / 鼠尾草青绿 (#4E9A84)；
#   - Fig. 2d : 清洗全部裸拟南芥 AT/At 前缀基因符号，确定性错层引线防散点糊字；
#   - Fig. 2f : 复刻原稿 Fig. 1D 经典 deepTools “上方富集曲线 + 下方白-浅蓝-深海军蓝纵向热图 (±3 kb)”；
#   - Fig. 2g : 复刻原稿 Fig. S1E (image6 E) 同色系 12 类精细基因组特征水平堆叠柱；
#   - Fig. S2b: 新增 Mo3 四套独立着丝粒周围划分口径 (Median / FigS2a 4Mb / PureArm-Core / Hi-C CompA-B) 极性对账；
#   - Fig. S2h: 升级 Mo13 完整 6 位基因编号 (LHCA4 (03G027630), PIN4 (05G004390))。
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

grDevices::pdfFonts(Arial = grDevices::pdfFonts()$Helvetica)
source(file.path(POTATO_CODE, "shared", "lean_6row_kit.R"))
source(file.path(POTATO_CODE, "shared", "morandi_palette_kit.R"))
suppressPackageStartupMessages({
  library(circlize)
  library(RColorBrewer)
  library(png)
  library(scales)
})

RES_ROOT   <- POTATO_RES
SCRATCH_QA <- file.path(POTATO_QA, "qa_step2")

OUT_F2     <- file.path(RES_ROOT, "02_Fig2_染色质特征与协同")
DIR_CACHE2 <- file.path(OUT_F2, "缓存")
DIR_PLOT2  <- file.path(OUT_F2, "图")
ARCH_PLOT2 <- file.path(OUT_F2, "_archive_pre_ppt_replot")

# 增量备份既有图目录（绝不覆盖已有备份）
if (dir.exists(DIR_PLOT2) && !dir.exists(ARCH_PLOT2)) {
  dir.create(ARCH_PLOT2, recursive = TRUE, showWarnings = FALSE)
  file.copy(list.files(DIR_PLOT2, full.names = TRUE), ARCH_PLOT2, recursive = TRUE, overwrite = FALSE)
}
backup_pre_morandi(DIR_PLOT2, OUT_F2)

DIR_SA_F2_G <- file.path(RES_ROOT, "单图_自然比例_手动拼版/Fig2")
DIR_SA_F2_L <- file.path(DIR_PLOT2, "单图_自然比例_手动拼版")
DIR_SA_S2_G <- file.path(RES_ROOT, "单图_自然比例_手动拼版/FigS2")
DIR_SA_S2_L <- file.path(DIR_PLOT2, "单图_自然比例_手动拼版_FigS2")

for (d in c(DIR_SA_F2_G, DIR_SA_F2_L, DIR_SA_S2_G, DIR_SA_S2_L)) {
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
save_f2 <- mk_dual_saver(DIR_SA_F2_G, DIR_SA_F2_L)
save_s2 <- mk_dual_saver(DIR_SA_S2_G, DIR_SA_S2_L)

dat    <- readRDS(file.path(DIR_CACHE2, "fig2_all_data.rds"))
lit    <- readRDS(file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/lit_inspired_modules.rds"))
cs_obj <- readRDS(file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/chipseeker_0d_all.rds"))

# 统一经典冷暖莫兰迪配色体系
COL_A056     <- COL_A056_MOR
COL_RB       <- COL_RB_MOR
COL_CONS     <- COL_CONS_MOR
COL_BORDER   <- COL_BORDER_MOR
COL_RING     <- COL_RING_MOR
PAL_GENO     <- c("A056" = COL_A056, "RB" = COL_RB)
BLUE_HM_HR   <- BLUE_HM_MOR
PAL_GENE_DEN <- c("#4D6D86", "#6B889E", "#96B0C2", "#CAD5DC", "#ECE8DE", "#E2CEB0", "#D3B088", "#C4916E", "#B3745F", "#9E5C50", "#874840")
PAL_K27AC    <- c("#485D73", "#5D7890", "#6E9096", "#7A9E8E", "#A5BCA7", "#DEC796")
PAL_K27ME    <- c("#FAF9F7", "#EAE6F0", "#C8C1D6", "#9F94B5", "#74688C")
PW_ZERO      <- plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0, "mm")))

clean_gene_lbl <- function(s) {
  x <- ifelse(is.na(s), "", as.character(s))
  x <- sub("^(?:AT|At)([A-Z]{2,}[0-9A-Za-z-]*)$", "\\1", x, perl = TRUE)
  x <- sub("^(?:AT|At)(RD22|TAR3|PAL1|PI4Kgamma3|MYB20|MYB15|BCAT-5|VIP1)$", "\\1", x, perl = TRUE)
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
# Rows 1-2 (a | b / c): 9 环全基因组多组学 Circos | 2x2 全基因体富集 + 6 状态模型
# ==============================================================================
t200 <- copy(dat$tile_200k)
setorder(t200, chr, start)
t200[, chr_short := factor(sub("^A157_chr", "Chr", chr), levels = sprintf("Chr%02d", 1:12))]
t200[, bin400 := (seq_len(.N) - 1L) %/% 2L, by = chr_short]

circ_dt <- t200[, .(
  start      = min(start),
  end        = max(end),
  mid        = (min(start) + max(end)) / 2,
  gene_den   = sum(gene_count),
  rna_mean   = mean((A056_RNA + RB_RNA) / 2),
  atac_mean  = mean((log2fc_IgG_A056_ATAC + log2fc_IgG_RB_ATAC) / 2),
  k4_mean    = mean((log2fc_IgG_A056_H3K4me3 + log2fc_IgG_RB_H3K4me3) / 2),
  A056_K27ac = mean(log2fc_IgG_A056_H3K27ac),
  RB_K27ac   = mean(log2fc_IgG_RB_H3K27ac),
  diff_act   = mean(log2(((RB_ATAC + RB_H3K4me3 + RB_H3K27ac) / 3 + 0.05) /
                         ((A056_ATAC + A056_H3K4me3 + A056_H3K27ac) / 3 + 0.05))),
  A056_K27me = mean(log2fc_IgG_A056_H3K27me3),
  RB_K27me   = mean(log2fc_IgG_RB_H3K27me3)
), by = .(chr_short, bin400)]
chr_lim <- circ_dt[, .(xmin = 0, xmax = max(end)), by = chr_short]

draw_nature9_circos_body <- function() {
  op <- par(mar = c(0.10, 0.10, 0.10, 0.10), family = "Helvetica")
  circos.clear()
  circos.par(start.degree = 82, gap.after = c(rep(1.5, 11), 16), cell.padding = c(0, 0, 0, 0),
             track.margin = c(0.005, 0.005), canvas.xlim = c(-1.07, 1.07), canvas.ylim = c(-1.07, 1.07),
             points.overflow.warning = FALSE)
  circos.initialize(factors = chr_lim$chr_short, xlim = as.matrix(chr_lim[, .(xmin, xmax)]))
  label_ring_num <- function(num_str, ym_top) {
    ti <- get.current.track.index()
    rad_m <- mean(circlize(0, c(0, ym_top), sector.index = "Chr01", track.index = ti)[, 2])
    text(0, rad_m, num_str, cex = 0.58, font = 1, col = "black")
  }
  g_max <- 48; col_gene <- colorRamp2(seq(0, g_max, length.out = 11), PAL_GENE_DEN)
  circos.trackPlotRegion(
    factors = chr_lim$chr_short, ylim = c(0, 1), track.height = 0.056,
    bg.border = "black", bg.lwd = 0.45, track.margin = c(0.010, 0.010),
    panel.fun = function(x, y) {
      chr_nm <- CELL_META$sector.index; xlim <- CELL_META$xlim
      sub_d <- circ_dt[chr_short == chr_nm]
      circos.rect(sub_d$start, 0, sub_d$end, 1, col = col_gene(pmin(sub_d$gene_den, g_max)), border = NA)
      minor_tk <- seq(0, xlim[2], by = 10e6)
      lbl_tk   <- ifelse((minor_tk / 1e6) %% 20 == 0, as.character(minor_tk / 1e6), "")
      circos.axis(h = "top", major.at = minor_tk, labels = lbl_tk, minor.ticks = 0,
                  labels.cex = 0.45, major.tick.length = convert_y(0.95, "mm"), lwd = 0.40, col = "black")
      circos.text(mean(xlim), 2.58, labels = chr_nm, cex = 0.64, font = 2, facing = "bending.inside", niceFacing = TRUE)
    }
  )
  label_ring_num("1", 1)
  ym_rna <- 1.8
  circos.trackPlotRegion(
    factors = chr_lim$chr_short, ylim = c(0, ym_rna), track.height = 0.072, bg.border = NA, track.margin = c(0.008, 0.006),
    panel.fun = function(x, y) {
      sub_d <- circ_dt[chr_short == CELL_META$sector.index]
      circos.lines(CELL_META$xlim, c(0, 0), col = "grey72", lwd = 0.30)
      circos.segments(sub_d$mid, 0, sub_d$mid, pmin(pmax(0, sub_d$rna_mean), ym_rna), col = "#2B3440", lwd = 0.36)
    }
  )
  label_ring_num("2", ym_rna)
  ym_atac <- 1.5
  circos.trackPlotRegion(
    factors = chr_lim$chr_short, ylim = c(0, ym_atac), track.height = 0.068, bg.border = NA, track.margin = c(0.008, 0.005),
    panel.fun = function(x, y) {
      sub_d <- circ_dt[chr_short == CELL_META$sector.index]; vv <- pmin(pmax(0, sub_d$atac_mean), ym_atac)
      circos.lines(CELL_META$xlim, c(0, 0), col = "grey80", lwd = 0.28)
      px <- c(sub_d$start[1], sub_d$mid, sub_d$end[nrow(sub_d)])
      circos.polygon(px, c(0, vv, 0), col = adjustcolor(COL_CONS, 0.50), border = COL_CONS, lwd = 0.36)
    }
  )
  label_ring_num("3", ym_atac)
  ym_k4 <- 2.5
  circos.trackPlotRegion(
    factors = chr_lim$chr_short, ylim = c(0, ym_k4), track.height = 0.068, bg.border = NA, track.margin = c(0.011, 0.005),
    panel.fun = function(x, y) {
      sub_d <- circ_dt[chr_short == CELL_META$sector.index]; vv <- pmin(pmax(0, sub_d$k4_mean), ym_k4)
      circos.lines(CELL_META$xlim, c(0, 0), col = "grey80", lwd = 0.28)
      px <- c(sub_d$start[1], sub_d$mid, sub_d$end[nrow(sub_d)])
      circos.polygon(px, c(0, vv, 0), col = adjustcolor(COL_OCHRE_MOR, 0.52), border = "#A67F4E", lwd = 0.36)
    }
  )
  label_ring_num("4", ym_k4)
  ym_k27ac <- 2.4; col_k27ac <- colorRamp2(seq(0, ym_k27ac, length.out = length(PAL_K27AC)), PAL_K27AC)
  for (rk in list(list(col = "A056_K27ac", num = "5", mb = 0.003), list(col = "RB_K27ac", num = "6", mb = 0.012))) {
    circos.trackPlotRegion(
      factors = chr_lim$chr_short, ylim = c(0, 1), track.height = 0.048, bg.border = NA, track.margin = c(rk$mb, 0.002),
      panel.fun = function(x, y) {
        sub_d <- circ_dt[chr_short == CELL_META$sector.index]
        circos.rect(sub_d$start, 0, sub_d$end, 1, col = col_k27ac(pmin(pmax(0, sub_d[[rk$col]]), ym_k27ac)), border = NA)
      }
    )
    label_ring_num(rk$num, 1)
  }
  ym_diff <- 0.9
  circos.trackPlotRegion(
    factors = chr_lim$chr_short, ylim = c(-ym_diff, ym_diff), track.height = 0.068, bg.border = NA, track.margin = c(0.012, 0.004),
    panel.fun = function(x, y) {
      sub_d <- circ_dt[chr_short == CELL_META$sector.index]
      dv <- pmax(-ym_diff, pmin(ym_diff, smooth_k(sub_d$diff_act, 1L)))
      px <- c(sub_d$start[1], sub_d$mid, sub_d$end[nrow(sub_d)])
      circos.polygon(px, c(0, pmax(0, dv), 0), col = adjustcolor(COL_RB, 0.85), border = COL_RB, lwd = 0.24)
      circos.polygon(px, c(0, pmin(0, dv), 0), col = adjustcolor(COL_A056, 0.85), border = COL_A056, lwd = 0.24)
      circos.lines(CELL_META$xlim, c(0, 0), col = "grey65", lwd = 0.28)
    }
  )
  ti7 <- get.current.track.index()
  text(0, mean(circlize(0, c(-ym_diff, ym_diff), sector.index = "Chr01", track.index = ti7)[, 2]), "7", cex = 0.58)
  ym_k27me <- 1.1; col_k27me <- colorRamp2(seq(0, ym_k27me, length.out = length(PAL_K27ME)), PAL_K27ME)
  for (rk in list(list(col = "A056_K27me", num = "8", mb = 0.003), list(col = "RB_K27me", num = "9", mb = 0.006))) {
    circos.trackPlotRegion(
      factors = chr_lim$chr_short, ylim = c(0, 1), track.height = 0.044, bg.border = "grey82", bg.lwd = 0.25, track.margin = c(rk$mb, 0.002),
      panel.fun = function(x, y) {
        sub_d <- circ_dt[chr_short == CELL_META$sector.index]
        circos.rect(sub_d$start, 0, sub_d$end, 1, col = col_k27me(pmin(pmax(0, sub_d[[rk$col]]), ym_k27me)), border = NA)
      }
    )
    label_ring_num(rk$num, 1)
  }
  sp6a_pol <- circlize(54.87e6, 0, sector.index = "Chr05", track.index = 1)
  th <- sp6a_pol[1, 1] * pi / 180; ro <- sp6a_pol[1, 2]
  segments(0.14 * cos(th), 0.14 * sin(th), ro * cos(th), ro * sin(th), lty = 2, lwd = 0.65, col = "#222222")
  text(0,  0.035, "StSP6A", cex = 0.68, font = 4); text(0, -0.045, "Chr05: 54.9 Mb", cex = 0.58, col = "#222222")
  circos.clear(); par(op)
}

circos_raw_png <- tempfile("circos_nature9_", fileext = ".png")
ragg::agg_png(circos_raw_png, width = 5.6, height = 5.6, units = "in", res = 900, background = "white")
draw_nature9_circos_body(); grDevices::dev.off()
circ_img <- png::readPNG(circos_raw_png)
unlink(circos_raw_png)

p2a_left <- ggplot() +
  annotation_custom(rasterGrob(circ_img, width = unit(1, "npc"), height = unit(1, "npc"), interpolate = TRUE),
                    xmin = 0, xmax = 1, ymin = 0, ymax = 1) +
  coord_fixed(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  theme_void(base_family = "Arial")

build_circos_legend <- function(sz_scale = 1.0) {
  grad_n <- 50L; xs <- seq(0.11, 0.31, length.out = grad_n); dx <- (0.31 - 0.11) / grad_n
  g_rdylbu <- data.table(x = xs, col = colorRampPalette(PAL_GENE_DEN)(grad_n))
  g_k27ac  <- data.table(x = xs, col = colorRampPalette(PAL_K27AC)(grad_n))
  g_k27me  <- data.table(x = xs, col = colorRampPalette(PAL_K27ME)(grad_n))
  s1 <- max(5.2, 5.6 * sz_scale) / .pt; s2 <- max(5.2, 5.2 * sz_scale) / .pt
  ggplot() +
    annotate("text", x = 0.02, y = 9.75, label = "Tracks (outer to inner)", hjust = 0, size = s1, fontface = "bold", family = "Arial") +
    annotate("text", x = 0.03, y = 9.05, label = "1", hjust = 0, size = s2, fontface = "bold", family = "Arial") +
    geom_tile(data = g_rdylbu, aes(x = x, y = 9.05, fill = col), width = dx * 1.05, height = 0.23) +
    annotate("rect", xmin = 0.11, xmax = 0.31, ymin = 8.935, ymax = 9.165, fill = NA, colour = "black", linewidth = 0.25) +
    annotate("text", x = 0.35, y = 9.14, label = "Chr01-12 & gene density", hjust = 0, size = s2, family = "Arial") +
    annotate("text", x = 0.35, y = 8.82, label = "20-Mb ticks (0-48 genes)", hjust = 0, size = s2, colour = "#52525B", family = "Arial") +
    annotate("text", x = 0.03, y = 8.15, label = "2", hjust = 0, size = s2, fontface = "bold", family = "Arial") +
    annotate("segment", x = 0.11, xend = 0.31, y = 8.03, yend = 8.03, colour = "black", linewidth = 0.30) +
    annotate("rect", xmin = c(0.12, 0.16, 0.20, 0.24, 0.28), xmax = c(0.145, 0.185, 0.225, 0.265, 0.305),
             ymin = 8.03, ymax = c(8.16, 8.30, 8.21, 8.34, 8.13), fill = "#2B3440") +
    annotate("text", x = 0.35, y = 8.15, label = "RNA-seq (mean CPM)", hjust = 0, size = s2, family = "Arial") +
    annotate("text", x = 0.03, y = 7.30, label = "3", hjust = 0, size = s2, fontface = "bold", family = "Arial") +
    annotate("rect", xmin = c(0.12, 0.18, 0.25), xmax = c(0.17, 0.24, 0.30),
             ymin = 7.18, ymax = c(7.32, 7.44, 7.28), fill = adjustcolor(COL_CONS, 0.65), colour = COL_CONS, linewidth = 0.25) +
    annotate("text", x = 0.35, y = 7.30, label = "ATAC-seq log2(Sig/IgG)", hjust = 0, size = s2, family = "Arial") +
    annotate("text", x = 0.03, y = 6.50, label = "4", hjust = 0, size = s2, fontface = "bold", family = "Arial") +
    annotate("rect", xmin = c(0.12, 0.18, 0.25), xmax = c(0.17, 0.24, 0.30),
             ymin = 6.38, ymax = c(6.52, 6.64, 6.48), fill = adjustcolor(COL_OCHRE_MOR, 0.68), colour = "#A67F4E", linewidth = 0.25) +
    annotate("text", x = 0.35, y = 6.50, label = "H3K4me3 log2(Sig/IgG)", hjust = 0, size = s2, family = "Arial") +
    annotate("text", x = 0.03, y = 5.70, label = "5", hjust = 0, size = s2, fontface = "bold", family = "Arial") +
    geom_tile(data = g_k27ac, aes(x = x, y = 5.70, fill = col), width = dx * 1.05, height = 0.20) +
    annotate("text", x = 0.35, y = 5.70, label = "H3K27ac (A056, 2x)", hjust = 0, size = s2, family = "Arial") +
    annotate("text", x = 0.03, y = 5.20, label = "6", hjust = 0, size = s2, fontface = "bold", family = "Arial") +
    geom_tile(data = g_k27ac, aes(x = x, y = 5.20, fill = col), width = dx * 1.05, height = 0.20) +
    annotate("text", x = 0.35, y = 5.20, label = "H3K27ac (RB, 4x)", hjust = 0, size = s2, family = "Arial") +
    annotate("text", x = 0.03, y = 4.35, label = "7", hjust = 0, size = s2, fontface = "bold", family = "Arial") +
    annotate("segment", x = 0.11, xend = 0.31, y = 4.35, yend = 4.35, colour = "grey45", linewidth = 0.28) +
    annotate("rect", xmin = 0.12, xmax = 0.20, ymin = 4.35, ymax = 4.54, fill = COL_RB) +
    annotate("rect", xmin = 0.22, xmax = 0.30, ymin = 4.16, ymax = 4.35, fill = COL_A056) +
    annotate("text", x = 0.35, y = 4.46, label = "Active log2(4x / 2x)", hjust = 0, size = s2, family = "Arial") +
    annotate("text", x = 0.35, y = 4.15, label = "Out: 4x-up; In: 2x-up", hjust = 0, size = s2, colour = "#52525B", family = "Arial") +
    annotate("text", x = 0.03, y = 3.35, label = "8", hjust = 0, size = s2, fontface = "bold", family = "Arial") +
    geom_tile(data = g_k27me, aes(x = x, y = 3.35, fill = col), width = dx * 1.05, height = 0.20) +
    annotate("rect", xmin = 0.11, xmax = 0.31, ymin = 3.25, ymax = 3.45, fill = NA, colour = "grey75", linewidth = 0.22) +
    annotate("text", x = 0.35, y = 3.35, label = "H3K27me3 (A056, 2x)", hjust = 0, size = s2, family = "Arial") +
    annotate("text", x = 0.03, y = 2.85, label = "9", hjust = 0, size = s2, fontface = "bold", family = "Arial") +
    geom_tile(data = g_k27me, aes(x = x, y = 2.85, fill = col), width = dx * 1.05, height = 0.20) +
    annotate("rect", xmin = 0.11, xmax = 0.31, ymin = 2.75, ymax = 2.95, fill = NA, colour = "grey75", linewidth = 0.22) +
    annotate("text", x = 0.35, y = 2.85, label = "H3K27me3 (RB, 4x)", hjust = 0, size = s2, family = "Arial") +
    annotate("segment", x = 0.11, xend = 0.31, y = 2.05, yend = 2.05, linetype = "dashed", linewidth = 0.40) +
    annotate("text", x = 0.35, y = 2.05, label = "StSP6A (Chr05: 54.9 Mb)", hjust = 0, size = s2, fontface = "italic", family = "Arial") +
    annotate("text", x = 0.02, y = 1.35, label = "400-kb sliding windows", hjust = 0, size = s2, colour = "#3F3F46", family = "Arial") +
    scale_fill_identity() +
    coord_cartesian(xlim = c(0, 1.05), ylim = c(1.00, 10.05), expand = FALSE) +
    theme_void(base_family = "Arial") +
    theme(plot.margin = margin(1, 0.5, 1, 0, "mm"))
}
p2a <- (p2a_left | build_circos_legend(1.0)) + plot_layout(widths = c(1.90, 1.00)) + PW_ZERO

mg <- copy(dat$metagene)
setorder(mg, assay, genotype, bin_idx)
mg[, plot_fc := {
  v <- fold_over_IgG
  if (assay[1] == "ATAC-seq") c(smooth_k(v[1:30], 2L), smooth_k(v[31:80], 3L), smooth_k(v[81:110], 2L)) else v
}, by = .(assay, genotype)]
mg[, assay_lbl := factor(fcase(assay == "H3K27me3", "H3K27me3 (PcG)", default = as.character(assay)),
                         levels = c("H3K4me3", "H3K27ac", "ATAC-seq", "H3K27me3 (PcG)"))]

mk_p2b <- function(bpt = 5.5) {
  ggplot(mg, aes(x = bin_idx, y = plot_fc, colour = genotype)) +
    geom_vline(xintercept = c(30.5, 80.5), linetype = "dashed", colour = "#D4D4D8", linewidth = 0.25) +
    geom_line(linewidth = 0.62, key_glyph = "path") +
    facet_wrap(~ assay_lbl, nrow = 2, ncol = 2, scales = "free_y") +
    scale_colour_manual(values = PAL_GENO, labels = c("A056" = "A056 (2x)", "RB" = "RB (4x)"), name = NULL) +
    scale_x_continuous(breaks = c(1, 30.5, 80.5, 110), labels = c("-3", "TSS", "TES", "3kb"), expand = c(0.02, 0.02)) +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.15)), n.breaks = 3) +
    theme_lean(bpt) +
    theme(legend.position = "top", legend.key.width = unit(3.2, "mm"),
          legend.margin = margin(b = -1.5, unit = "mm"),
          panel.spacing.x = unit(1.5, "mm"), panel.spacing.y = unit(1.2, "mm")) +
    labs(x = "Scaled gene body distance", y = "Signal / IgG")
}
p2b <- mk_p2b(5.5)

st_ord_full  <- c("Pr-A (Active Pro)", "Pr-B (Basal Pro)", "EnL (Enhancer-like)", "Acc (Accessible)", "Bv (Bivalent)", "PcG (Polycomb)")
st_ord_short <- c("Pr-A", "Pr-B", "EnL", "Acc", "Bv", "PcG")
st_map <- setNames(st_ord_short, st_ord_full)
em_dt <- copy(lit$state_emit)[, st_short := factor(st_map[as.character(state)], levels = rev(st_ord_short))]
em_long <- melt(em_dt[, .(st_short, ATAC, H3K4me3, H3K27ac, H3K27me3, Promoter, Genic, Distal)],
                id.vars = "st_short", variable.name = "feat", value.name = "prob")
feat_x_map <- c("ATAC" = 1.00, "H3K4me3" = 2.05, "H3K27ac" = 3.12, "H3K27me3" = 4.25,
                "Promoter" = 5.75, "Genic" = 6.90, "Distal" = 8.00)
em_long[, `:=`(x_pos = feat_x_map[as.character(feat)],
               txt = ifelse(prob >= 0.12, sprintf("%.2f", prob), ""),
               txt_col = ifelse(prob >= 0.60, "white", COL_RING))]
sx_dt <- copy(lit$state_expr)[, st_short := factor(st_map[as.character(state)], levels = rev(st_ord_short))]
sp_dt <- copy(lit$state_geno_prop)[, st_short := factor(st_map[as.character(state)], levels = rev(st_ord_short))]

mk_p2c_emit <- function(bpt = 5.4, standalone = FALSE) {
  ggplot(em_long, aes(x = x_pos, y = st_short, fill = prob)) +
    geom_tile(width = 0.96, height = 0.88, colour = "#E4E4E7", linewidth = 0.22) +
    geom_vline(xintercept = 5.00, colour = COL_BORDER, linewidth = 0.30) +
    geom_text(aes(label = txt, colour = txt_col), size = (if (standalone) 5.5 else 5.2) / .pt, fontface = "bold", family = "Arial") +
    scale_colour_identity() +
    scale_fill_gradientn(name = "Freq.", colours = BLUE_HM_HR, limits = c(0, 1), breaks = c(0, 0.5, 1),
                         guide = if (standalone) guide_colorbar(barwidth = unit(1.5, "mm"), barheight = unit(16, "mm"),
                                                                frame.colour = COL_RING, frame.linewidth = 0.24) else "none") +
    scale_x_continuous(breaks = unname(feat_x_map), labels = c("ATAC", "K4", "27ac", "27me", "Prom", "Gene", "Dist"),
                       limits = c(0.38, 8.62), expand = c(0, 0)) +
    scale_y_discrete(expand = expansion(add = c(0.55, 0.55))) +
    theme_lean(bpt) +
    theme(axis.text.x = element_text(size = 5.2, face = "bold", angle = if (standalone) 0 else 28, hjust = if (standalone) 0.5 else 1),
          axis.text.y = element_text(face = "bold", size = 5.2),
          legend.position = if (standalone) "right" else "none",
          plot.margin = margin(0.9, 0.7, 0.8, 0.9, "mm")) +
    labs(title = "Mark co-occupancy", x = "Marks | Features", y = NULL)
}

mk_p2c_expr <- function(bpt = 5.4, show_y = FALSE, show_leg = FALSE, bot_pad = 2.0, title_bot_mm = 0.9) {
  ggplot(sx_dt, aes(x = log2TPM, y = st_short, fill = genotype)) +
    geom_boxplot(width = 0.64, position = position_dodge(0.72), outlier.shape = NA, colour = COL_RING, linewidth = 0.22, alpha = 0.88) +
    coord_cartesian(xlim = c(0, 9.2)) +
    scale_x_continuous(breaks = c(0, 4, 8)) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"),
                      guide = if (show_leg) "legend" else "none", name = NULL) +
    scale_y_discrete(expand = expansion(add = c(0.55, 0.55))) +
    theme_lean(bpt) +
    theme(plot.title = element_text(size = bpt + 0.3, face = "bold", hjust = 0.5, margin = margin(b = title_bot_mm, unit = "mm")),
          axis.text.y = if (show_y) element_text(face = "bold", size = 5.2) else element_blank(),
          axis.ticks.y = if (show_y) element_line(linewidth = 0.25) else element_blank(),
          legend.position = if (show_leg) "top" else "none",
          legend.direction = "horizontal",
          legend.margin = margin(b = -0.8, unit = "mm"),
          plot.margin = margin(0.9, 0.7, bot_pad, 0.5, "mm")) +
    labs(title = "Expression", x = "log2(TPM+1)", y = NULL)
}

mk_p2c_prop <- function(bpt = 5.4, show_y = FALSE, bot_pad = 2.0, title_bot_mm = 0.9) {
  ggplot(sp_dt, aes(x = pct, y = st_short, fill = genotype)) +
    geom_col(width = 0.64, position = position_dodge(0.72), colour = COL_RING, linewidth = 0.22) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.16)), breaks = c(0, 25, 50)) +
    scale_y_discrete(expand = expansion(add = c(0.55, 0.55))) +
    theme_lean(bpt) +
    theme(plot.title = element_text(size = bpt + 0.3, face = "bold", hjust = 0.5, margin = margin(b = title_bot_mm, unit = "mm")),
          axis.text.y = if (show_y) element_text(face = "bold", size = 5.2) else element_blank(),
          axis.ticks.y = if (show_y) element_line(linewidth = 0.25) else element_blank(),
          legend.position = "inside", legend.position.inside = c(0.74, 0.22),
          plot.margin = margin(0.9, 0.9, bot_pad, 0.5, "mm")) +
    labs(title = "State (%)", x = "Loci (%)", y = NULL)
}
p2c <- (mk_p2c_emit(5.4, FALSE) | mk_p2c_expr(5.4, FALSE, FALSE, bot_pad = 2.0) | mk_p2c_prop(5.4, FALSE, bot_pad = 2.0)) +
  plot_layout(widths = c(2.35, 0.95, 0.90)) + PW_ZERO

# ==============================================================================
# Row 3 (d | e): 清洗裸 AT 前缀的 1x4 差异峰火山图 (确定性错层引线) | 8大模块跨五组学偏移矩阵
# ==============================================================================
dv_all <- copy(as.data.table(lit$diff_peak_volc))
dv_all[, callout := clean_gene_lbl(callout)]
v_assays <- c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3")

mk_volc_one <- function(i, bpt = 5.4, standalone = FALSE) {
  as_nm <- v_assays[i]
  sd <- copy(dv_all[assay == as_nm])
  sd <- sd[order(v_dir, -nLogP, -abs(log2FC))]
  sd[nzchar(callout), callout := ifelse(duplicated(paste(v_dir, callout)), "", callout)]
  xm <- max(8.8, max(abs(sd$log2FC), na.rm = TRUE) * 1.15)
  ym <- max(16.0, max(sd$nLogP, na.rm = TRUE) * 1.24)

  # 确定性象限错层引线: 右象限靠右内缩 (hjust=1)、左象限靠左内缩 (hjust=0)，无论基因名多长均 0% 越界裁切
  call_sub <- copy(sd[nzchar(callout)])
  if (nrow(call_sub) > 0L) {
    setorder(call_sub, v_dir, -nLogP)
    call_sub[, `:=`(rk = seq_len(.N), nn = .N), by = v_dir]
    call_sub[, `:=`(
      lx     = fifelse(v_dir == "RB-up",  xm * 0.93, -xm * 0.93),
      lx_seg = fifelse(v_dir == "RB-up",  xm * 0.52, -xm * 0.52),
      ly     = ym * (0.76 - (rk - 1L) * 0.19),
      hj     = fifelse(v_dir == "RB-up", 1.0, 0.0)
    )]
  }

  ggplot(sd, aes(x = log2FC, y = nLogP)) +
    geom_point(data = sd[v_dir == "ns"],      colour = "#D4D4D8", size = 0.42, alpha = 0.45, shape = 16, stroke = 0) +
    geom_point(data = sd[v_dir == "A056-up"], colour = COL_A056,  size = 0.58, alpha = 0.65, shape = 16, stroke = 0) +
    geom_point(data = sd[v_dir == "RB-up"],   colour = COL_RB,    size = 0.58, alpha = 0.65, shape = 16, stroke = 0) +
    geom_vline(xintercept = c(-0.585, 0.585), linetype = "dashed", colour = "#71717A", linewidth = 0.25) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "#71717A", linewidth = 0.25) +
    { if (nrow(call_sub) > 0L) geom_segment(data = call_sub, aes(x = log2FC, y = nLogP, xend = lx_seg, yend = ly),
                                            inherit.aes = FALSE, colour = "#3F3F46", linewidth = 0.24) } +
    { if (nrow(call_sub) > 0L) geom_point(data = call_sub, aes(fill = v_dir), shape = 21, size = 1.50, colour = COL_RING, stroke = 0.28) } +
    scale_fill_manual(values = c("RB-up" = COL_RB, "A056-up" = COL_A056), guide = "none") +
    { if (nrow(call_sub) > 0L) geom_label(data = call_sub, aes(x = lx, y = ly, label = callout, hjust = hj), inherit.aes = FALSE,
                                          size = 5.2 / .pt, fontface = "italic", family = "Arial", colour = COL_RING,
                                          fill = alpha("white", 0.84), linewidth = 0, label.padding = unit(0.18, "mm")) } +
    annotate("text", x = -xm * 0.94, y = ym * 0.92, hjust = 0, label = sprintf("2x: %s", comma(sd$n_dn[1])), size = 5.2 / .pt, fontface = "bold", colour = COL_A056, family = "Arial") +
    annotate("text", x =  xm * 0.94, y = ym * 0.92, hjust = 1, label = sprintf("4x: %s", comma(sd$n_up[1])), size = 5.2 / .pt, fontface = "bold", colour = COL_RB,   family = "Arial") +
    scale_x_continuous(breaks = c(-8, 0, 8)) +
    scale_y_continuous(n.breaks = 4) +
    coord_cartesian(xlim = c(-xm, xm), ylim = c(0, ym), expand = FALSE) +
    theme_lean(bpt) +
    theme(axis.title.y = if (standalone || i == 1L) element_text(size = 5.3) else element_blank()) +
    labs(title = as_nm, x = "log2(4x / 2x)", y = if (standalone || i == 1L) "-log10(padj)" else NULL)
}
p2d <- wrap_plots(lapply(seq_along(v_assays), mk_volc_one, bpt = 5.4, standalone = FALSE), nrow = 1) + PW_ZERO

m8 <- copy(as.data.table(lit$mod8_dot))
mod8_ord <- rev(c("Photosynthesis (LHC)", "Cell cycle (CYCD/CDK)", "Cytokinin (HK2/3/4)", "Regeneration (WUS/WOX)",
                  "Immunity (NPR1/PR)", "Auxin/Wound (PIN/ARF)", "Photoperiod (BEL5/CDF)", "Tuberization (SP6A)"))
m8[, `:=`(mod_clean = factor(mod_clean, levels = mod8_ord),
          modality  = factor(modality, levels = c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3", "RNA-seq")),
          dot_sz    = fifelse(pct_sig > 0, pct_sig, NA_real_))]

mk_p2e <- function(bpt = 5.4, dot_rng = c(1.0, 2.9)) {
  ggplot(m8, aes(x = modality, y = mod_clean)) +
    geom_point(data = m8[is.na(dot_sz) & n_loci > 0], shape = 21, size = 0.75, fill = "white", colour = "#CBD5E1", stroke = 0.25) +
    geom_point(data = m8[!is.na(dot_sz)], aes(size = dot_sz, fill = mean_lfc), shape = 21, colour = COL_RING, stroke = 0.26) +
    scale_fill_gradientn(colours = DIV_COLS_LEAN, limits = c(-1.5, 1.5), breaks = c(-1.5, 0, 1.5),
                         oob = scales::squish, name = "log2FC") +
    scale_size_continuous(range = dot_rng, limits = c(1, 65), breaks = c(10, 30, 50), name = "% diff.") +
    scale_x_discrete(labels = c("ATAC-seq" = "ATAC", "H3K4me3" = "K4", "H3K27ac" = "27ac", "H3K27me3" = "27me", "RNA-seq" = "RNA"),
                     expand = expansion(add = c(0.55, 0.55)), drop = FALSE) +
    scale_y_discrete(drop = FALSE) +
    theme_lean(bpt) +
    theme(axis.text.x = element_text(size = 5.2, face = "bold"),
          axis.text.y = element_text(size = 5.2, face = "bold"),
          legend.position = "right", legend.key.height = unit(2.1, "mm"), legend.margin = margin(l = -0.2, unit = "mm")) +
    labs(title = "Module multi-omics shifts", x = "Modality", y = NULL)
}
p2e <- mk_p2e(5.4, c(1.0, 2.8))

# ==============================================================================
# Rows 4-5 (f | g): 原稿 Fig. 1D 风格 deepTools 蓝白差异峰热图 | 原稿 Fig. S1E 色系 12 分类特征柱
# ==============================================================================
make_deeptools_panel <- function(as_nm, show_ylab = FALSE, bpt = 5.3) {
  hm <- dat$diff_hm[[as_nm]]; dc <- dat$diff_curves[assay == as_nm]
  XGAP <- 16L; XR_ST <- 60L + XGAP + 1L; XR_EN <- XR_ST + 59L
  prof_list <- list()
  for (grp in c("RB_up", "A056_up")) {
    sub_c <- dc[diff_group == grp]; setorder(sub_c, pos_kb)
    grp_lbl <- if (grp == "RB_up") "RB-up peaks" else "A056-up peaks"
    prof_list[[length(prof_list) + 1L]] <- data.table(x = 1:60,        side = "A056", cluster = grp_lbl, cpm = smooth_k(sub_c$A056_CPM, 1L))
    prof_list[[length(prof_list) + 1L]] <- data.table(x = XR_ST:XR_EN, side = "RB",   cluster = grp_lbl, cpm = smooth_k(sub_c$RB_CPM,   1L))
  }
  prof_dt <- rbindlist(prof_list)[, grp_line := paste0(cluster, "_", side)]
  p_top <- ggplot(prof_dt, aes(x = x, y = cpm, colour = cluster, group = grp_line)) +
    geom_vline(xintercept = c(60.5, XR_ST - 0.5), colour = "#E4E4E7", linewidth = 0.26) +
    geom_line(linewidth = 0.60) +
    annotate("text", x = 30.5,         y = max(prof_dt$cpm) * 1.12, label = "2x", size = 5.2 / .pt, fontface = "bold", family = "Arial") +
    annotate("text", x = XR_ST + 29.5, y = max(prof_dt$cpm) * 1.12, label = "4x", size = 5.2 / .pt, fontface = "bold", family = "Arial") +
    scale_colour_manual(values = c("RB-up peaks" = COL_RB, "A056-up peaks" = COL_A056), guide = "none") +
    scale_x_continuous(limits = c(1, XR_EN), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.22)), n.breaks = 3) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.32),
          axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.title.y = if (show_ylab) element_text(size = 5.2) else element_blank(),
          plot.margin = margin(0.5, 0.7, 0.3, 0.7, "mm")) +
    labs(title = as_nm, y = if (show_ylab) "RiP-norm. CPM" else NULL)

  i_rb <- which(hm$meta$diff_direction == "RB_up"); i_a0 <- which(hm$meta$diff_direction == "A056_up")
  N_RB_VIS <- 90L; N_A0_VIS <- 175L
  rb_L <- bin_avg_rows(hm$mat_A056[i_rb, , drop = FALSE], N_RB_VIS); rb_R <- bin_avg_rows(hm$mat_RB[i_rb, , drop = FALSE], N_RB_VIS)
  a0_L <- bin_avg_rows(hm$mat_A056[i_a0, , drop = FALSE], N_A0_VIS); a0_R <- bin_avg_rows(hm$mat_RB[i_a0, , drop = FALSE], N_A0_VIS)
  zmax <- max(0.50, round(as.numeric(quantile(c(rb_R[, 26:35], a0_L[, 26:35]), 0.92, na.rm = TRUE)), 2))
  # 严格保留矩阵维度截断，绝不使用 pmin(scalar, matrix)
  raw_m <- rbind(cbind(rb_L, matrix(NA_real_, N_RB_VIS, XGAP), rb_R),
                 cbind(a0_L, matrix(NA_real_, N_A0_VIS, XGAP), a0_R))
  raw_m[!is.na(raw_m) & raw_m < 0]    <- 0
  raw_m[!is.na(raw_m) & raw_m > zmax] <- zmax
  tot_r <- nrow(raw_m)
  hm_dt <- data.table(row_y = rep(tot_r:1, times = XR_EN), col_x = rep(1:XR_EN, each = tot_r), val = as.vector(raw_m))

  p_bot <- ggplot(hm_dt, aes(x = col_x, y = row_y, fill = val)) +
    geom_raster() +
    annotate("rect", xmin = 0.5,         xmax = 60.5,        ymin = 0.5, ymax = tot_r + 0.5, fill = NA, colour = COL_RING, linewidth = 0.30) +
    annotate("rect", xmin = XR_ST - 0.5, xmax = XR_EN + 0.5, ymin = 0.5, ymax = tot_r + 0.5, fill = NA, colour = COL_RING, linewidth = 0.30) +
    annotate("segment", x = 0.5, xend = 60.5, y = N_A0_VIS + 0.5, yend = N_A0_VIS + 0.5, colour = COL_RING, linewidth = 0.34) +
    annotate("segment", x = XR_ST - 0.5, xend = XR_EN + 0.5, y = N_A0_VIS + 0.5, yend = N_A0_VIS + 0.5, colour = COL_RING, linewidth = 0.34) +
    scale_fill_gradientn(colours = BLUE_HM_HR, limits = c(0, zmax), breaks = c(0, zmax), na.value = "white", name = NULL,
                         guide = guide_colorbar(barwidth = unit(1.3, "mm"), barheight = unit(20, "mm"),
                                                frame.colour = COL_RING, frame.linewidth = 0.26, ticks.colour = COL_RING)) +
    scale_x_continuous(breaks = c(8, 30.5, 53, XR_ST + 7, XR_ST + 29.5, XR_EN - 7),
                       labels = c("-3", "0", "3", "-3", "0", "3k"), expand = c(0, 0)) +
    scale_y_continuous(breaks = if (show_ylab) c(N_A0_VIS / 2, N_A0_VIS + N_RB_VIS / 2) else NULL,
                       labels = if (show_ylab) c("2x-up", "4x-up") else NULL, expand = c(0, 0)) +
    theme_lean(bpt, frame = FALSE) +
    theme(axis.line = element_blank(),
          axis.text.x = element_text(size = 5.2), axis.ticks.y = element_blank(),
          axis.text.y = if (show_ylab) element_text(size = 5.2, face = "bold", angle = 90, hjust = 0.5) else element_blank(),
          legend.position = "right", legend.margin = margin(l = -0.3, unit = "mm"),
          plot.margin = margin(0.3, 0.7, 0.8, 0.7, "mm")) +
    labs(x = if (as_nm == "H3K4me3") "Distance from peak center (kb)" else " ", y = NULL)
  (p_top / p_bot) + plot_layout(heights = c(1.12, 2.95)) + PW_ZERO
}

p2f_leg <- ggplot(data.table(x = c(1, 2, 1, 2), y = c(1, 1, 2, 2), grp = rep(c("RB-up peaks (4x)", "A056-up peaks (2x)"), each = 2)),
                  aes(x = x, y = y, colour = grp)) +
  geom_line(linewidth = 0.75) +
  scale_colour_manual(values = c("RB-up peaks (4x)" = COL_RB, "A056-up peaks (2x)" = COL_A056), name = NULL) +
  theme_void(base_family = "Arial") +
  theme(legend.position = "inside", legend.position.inside = c(0.5, 0.5), legend.direction = "horizontal",
        legend.key.width = unit(3.6, "mm"), legend.text = element_text(size = 5.3, face = "bold")) +
  coord_cartesian(xlim = c(10, 20), ylim = c(10, 20))

p2f <- (p2f_leg / wrap_plots(list(
  make_deeptools_panel("ATAC-seq", TRUE, 5.3), make_deeptools_panel("H3K4me3", FALSE, 5.3),
  make_deeptools_panel("H3K27ac", FALSE, 5.3), make_deeptools_panel("H3K27me3", FALSE, 5.3)
), nrow = 1)) + plot_layout(heights = c(0.055, 1)) + PW_ZERO

# 复刻原稿 Fig. S1E (image6 E) 同款 12 类基因组特征柔和区分配色
LEV_12 <- c("Promoter (<=1kb)", "Promoter (1-2kb)", "Promoter (2-3kb)", "5' UTR", "1st Exon", "Other Exon",
            "1st Intron", "Other Intron", "3' UTR", "Downstream (<=1kb)", "Downstream (1-3kb)", "Distal Intergenic")
PAL_12_HR <- PAL_FEAT12_MOR
keep_g12 <- c("A056_H3K4me3", "RB_H3K4me3", "A056_H3K27ac", "RB_H3K27ac", "A056_ATAC", "RB_ATAC", "A056_H3K27me3", "RB_H3K27me3", "Genome_Background")
lab_g12  <- c("A056_H3K4me3" = "2x K4me3", "RB_H3K4me3" = "4x K4me3", "A056_H3K27ac" = "2x K27ac", "RB_H3K27ac" = "4x K27ac",
              "A056_ATAC" = "2x ATAC", "RB_ATAC" = "4x ATAC", "A056_H3K27me3" = "2x K27me3", "RB_H3K27me3" = "4x K27me3", "Genome_Background" = "Genome bg")
d12_long <- melt(cs_obj$dist_12[group_id %in% keep_g12], id.vars = c("group_id", "total_peaks"),
                 measure.vars = LEV_12, variable.name = "region_12", value.name = "pct")
d12_long[, `:=`(group_id = factor(group_id, levels = rev(keep_g12)), region_12 = factor(region_12, levels = rev(LEV_12)))]

mk_p2g <- function(bpt = 5.4, top_pad_mm = 3.8) {
  ggplot(d12_long, aes(x = pct, y = group_id, fill = region_12)) +
    geom_col(width = 0.64, colour = "white", linewidth = 0.14) +
    scale_fill_manual(values = PAL_12_HR, breaks = LEV_12, name = NULL, guide = guide_legend(ncol = 2, byrow = TRUE)) +
    scale_x_continuous(limits = c(0, 100.2), expand = c(0, 0), labels = function(x) paste0(x, "%")) +
    scale_y_discrete(labels = lab_g12) +
    theme_lean(bpt) +
    theme(legend.position = "bottom", legend.key.size = unit(1.75, "mm"), legend.text = element_text(size = 5.2),
          axis.text.y = element_text(face = "bold", size = 5.2), plot.margin = margin(top_pad_mm, 2.8, 0.8, 1.0, "mm")) +
    labs(title = "12-class genomic feature annotation", x = "Feature distribution (%)", y = NULL)
}
p2g <- mk_p2g(5.4, 3.8)

# ==============================================================================
# Row 6 (h | i | j | k): UpSet 共定位 | 模块 H3K27ac 箱线 | CRE 可塑性 | 归一化敏感性
# ==============================================================================
up_dt <- copy(dat$upset)
combo_tot <- up_dt[, .(tot = sum(count)), by = .(combo, ATAC, H3K4me3, H3K27ac, H3K27me3)][order(-tot)][1:10]
combo_levels <- combo_tot$combo
grid_up <- merge(CJ(combo = combo_levels, genotype = c("A056", "RB"), sorted = FALSE),
                 up_dt[, .(combo, genotype, count)], by = c("combo", "genotype"), all.x = TRUE, sort = FALSE)
grid_up[is.na(count), count := 0L][, combo := factor(combo, levels = combo_levels)]
mat_long <- melt(combo_tot, id.vars = c("combo", "tot"), variable.name = "mark", value.name = "active")
mat_long[, `:=`(combo = factor(combo, levels = combo_levels),
                y_num = as.integer(factor(mark, levels = c("H3K27me3", "ATAC", "H3K27ac", "H3K4me3"))))]
seg_dt <- mat_long[active == TRUE, .(ymin = min(y_num), ymax = max(y_num)), by = combo][ymin < ymax]

mk_p2h <- function(bpt = 5.4) {
  p_top <- ggplot(grid_up, aes(x = combo, y = count / 1000, fill = genotype)) +
    geom_col(position = position_dodge(0.74), width = 0.66, colour = COL_RING, linewidth = 0.18) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
    theme_lean(bpt) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank(),
          legend.position = "inside", legend.position.inside = c(0.76, 0.82), legend.direction = "horizontal",
          plot.margin = margin(0.9, 1.0, 0.0, 1.0, "mm")) +
    labs(title = "Co-localized marks", y = "Loci (x10^3)")

  p_bot <- ggplot(mat_long, aes(x = combo, y = y_num)) +
    geom_point(data = mat_long[active == FALSE], colour = "#D4D4D8", size = 1.25, stroke = 0) +
    geom_segment(data = seg_dt, aes(x = combo, xend = combo, y = ymin, yend = ymax), inherit.aes = FALSE, colour = COL_RING, linewidth = 0.42) +
    geom_point(data = mat_long[active == TRUE], colour = COL_RING, size = 1.55, stroke = 0) +
    scale_y_continuous(breaks = 1:4, labels = c("K27me3", "ATAC", "K27ac", "K4me3"), limits = c(0.45, 4.55), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.text.y = element_text(face = "bold", size = 5.2),
          plot.margin = margin(0.2, 1.0, 2.7, 1.0, "mm")) +
    labs(x = "Top 10 combinations", y = NULL)

  (p_top / p_bot) + plot_layout(heights = c(1.65, 1.00)) + PW_ZERO
}

mb_dt <- copy(as.data.table(lit$mod8_box)[assay == "H3K27ac"])
mb_short <- c("Photosynthesis (LHC)" = "Photo", "Cell cycle (CYCD/CDK)" = "Cycle", "Cytokinin (HK2/3/4)" = "CK",
              "Regeneration (WUS/WOX)" = "Regen", "Immunity (NPR1/PR)" = "Immun", "Auxin/Wound (PIN/ARF)" = "Auxin",
              "Photoperiod (BEL5/CDF)" = "Photop", "Tuberization (SP6A)" = "Tuber")
mb_dt[, mod_s := factor(mb_short[mod_clean], levels = unname(mb_short))]

mk_p2i <- function(bpt = 5.4, bot_pad = 0.8) {
  ym_i <- max(1.45, quantile(mb_dt$val, 0.99, na.rm = TRUE) * 1.18)
  ggplot(mb_dt, aes(x = mod_s, y = val, fill = genotype)) +
    geom_boxplot(width = 0.62, position = position_dodge(0.74), outlier.shape = NA, colour = COL_RING, linewidth = 0.22, alpha = 0.85) +
    geom_point(position = position_jitterdodge(jitter.width = 0.10, dodge.width = 0.74, seed = 7),
               shape = 21, size = 0.72, alpha = 0.68, colour = COL_RING, stroke = 0.18, show.legend = FALSE) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_y_continuous(n.breaks = 4) +
    coord_cartesian(ylim = c(-0.04, ym_i)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.80, 0.90), legend.direction = "horizontal",
          axis.text.x = element_text(size = 5.2, face = "bold"),
          plot.margin = margin(0.9, 1.0, bot_pad, 1.0, "mm")) +
    labs(title = "Promoter H3K27ac by module", x = "Physiological module", y = "log2(Signal + 1)")
}

rl_dt <- copy(as.data.table(lit$reg3_lfc_dt))[, reg_s := factor(fcase(region_3 == "Promoter", "pCRE", region_3 == "Genic", "gCRE", default = "dCRE"),
                                                                levels = c("pCRE", "gCRE", "dCRE"))]
mk_p2j <- function(bpt = 5.4, bot_pad = 0.8) {
  ggplot(rl_dt, aes(x = reg_s, y = abs_lfc, fill = reg_s)) +
    geom_boxplot(width = 0.56, outlier.shape = NA, colour = COL_RING, linewidth = 0.24, alpha = 0.88) +
    annotate("segment", x = 1, xend = 3, y = 4.78, yend = 4.78, colour = COL_RING, linewidth = 0.26) +
    annotate("segment", x = c(1, 3), xend = c(1, 3), y = 4.66, yend = 4.78, colour = COL_RING, linewidth = 0.26) +
    annotate("text", x = 2, y = 4.98, label = "***", size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    scale_y_continuous(breaks = c(0, 1.5, 3.0, 4.5)) +
    coord_cartesian(ylim = c(0, 5.30)) +
    scale_fill_manual(values = c("pCRE" = COL_OCHRE_MOR, "gCRE" = COL_CONS_MOR, "dCRE" = "#6B88A2"), guide = "none") +
    theme_lean(bpt) +
    theme(axis.text.x = element_text(size = 5.2, face = "bold"),
          plot.margin = margin(0.9, 1.0, bot_pad, 1.0, "mm")) +
    labs(title = "CRE plasticity", x = "CRE class", y = "|log2(4x / 2x)|")
}

ns_bar <- copy(dat$norm_sens[norm_code %in% c("RiP", "Total_CPM", "IgG_cal")])
ns_bar[, `:=`(
  assay_s = factor(fcase(assay == "ATAC-seq", "ATAC", assay == "H3K4me3", "K4",
                         assay == "H3K27ac", "27ac", default = "27me"),
                   levels = c("ATAC", "K4", "27ac", "27me")),
  norm_f  = factor(fcase(norm_code == "RiP", "RiP", norm_code == "Total_CPM", "CPM", default = "IgG"),
                   levels = c("RiP", "CPM", "IgG"))
)]

mk_p2k <- function(bpt = 5.4, bot_pad = 0.8) {
  ggplot(ns_bar, aes(x = assay_s, y = RB_share_of_diff_pct, fill = norm_f)) +
    geom_hline(yintercept = 50, linetype = "dashed", colour = "#71717A", linewidth = 0.26) +
    geom_col(position = position_dodge(0.72), width = 0.64, colour = COL_RING, linewidth = 0.20) +
    scale_fill_manual(values = c("RiP" = COL_A056, "CPM" = COL_CONS, "IgG" = COL_RB), name = NULL) +
    scale_y_continuous(limits = c(0, 134), breaks = c(0, 50, 100), labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.50, 0.92), legend.direction = "horizontal",
          legend.key.size = unit(1.30, "mm"), legend.text = element_text(size = 5.2, face = "bold"),
          legend.key.spacing.x = unit(0.35, "mm"),
          axis.text.x = element_text(size = 5.2, face = "bold"),
          plot.margin = margin(0.9, 1.0, bot_pad, 1.0, "mm")) +
    labs(title = "Norm. sensitivity", x = "Assay", y = "4x-up diff. (%)")
}

p2h <- mk_p2h(5.4)
p2i <- mk_p2i(5.4, bot_pad = 0.8)
p2j <- mk_p2j(5.4, bot_pad = 0.8)
p2k <- mk_p2k(5.4, bot_pad = 0.8)

# ==============================================================================
# Track 1: 组装 Fig. 2 整页主图 (183 x 247 mm, 11 面板 a-k)
# ==============================================================================
panels_fig2 <- list(
  list(panel = "a", plot = p2a, x =   2.0, y_top =   2.8, w = 106.0, h = 83.2),
  list(panel = "b", plot = p2b, x = 110.0, y_top =   2.8, w =  71.0, h = 40.6),
  list(panel = "c", plot = p2c, x = 110.0, y_top =  45.4, w =  71.0, h = 40.6),

  list(panel = "d", plot = p2d, x =   2.0, y_top =  88.0, w = 114.0, h = 39.5),
  list(panel = "e", plot = p2e, x = 118.0, y_top =  88.0, w =  63.0, h = 39.5),

  list(panel = "f", plot = p2f, x =   2.0, y_top = 129.5, w = 112.0, h = 71.5),
  list(panel = "g", plot = p2g, x = 116.0, y_top = 129.5, w =  65.0, h = 71.5),

  list(panel = "h", plot = p2h, x =   2.0, y_top = 203.0, w =  50.0, h = 42.0),
  list(panel = "i", plot = p2i, x =  54.0, y_top = 203.0, w =  64.0, h = 42.0),
  list(panel = "j", plot = p2j, x = 120.0, y_top = 203.0, w =  29.5, h = 42.0),
  list(panel = "k", plot = p2k, x = 151.5, y_top = 203.0, w =  29.5, h = 42.0)
)

coord_fig2 <- assemble_clean_page(
  panels         = panels_fig2,
  out_dir        = DIR_PLOT2,
  composite_stem = "Fig2_assembled",
  main_plot_stem = file.path(DIR_PLOT2, "Fig2_染色质特征及协同变化总图"),
  fig_tag        = "Fig2",
  page_w         = 183,
  page_h         = 247
)
fwrite(coord_fig2, file.path(DIR_PLOT2, "AI_layout_coordinates_Fig2.tsv"), sep = "\t")

# Track 2: 导出 Fig. 2 自然比例独立单图库
save_f2((p2a_left | build_circos_legend(1.15)) + plot_layout(widths = c(1.85, 1.00)),
        "Fig2a_genome_wide_9ring_Circos", 148, 98)
save_f2(p2a_left, "Fig2a_1_Circos_wheel_only", 98, 98)
save_f2(mk_p2b(6.4), "Fig2b_scaled_genebody_metagene", 104, 76)
save_f2((mk_p2c_emit(6.3, TRUE) | mk_p2c_expr(6.3, FALSE, FALSE, 0.8, 1.0) | mk_p2c_prop(6.3, FALSE, 0.8, 1.0)) +
          plot_layout(widths = c(2.35, 1.00, 0.95)), "Fig2c_chromatin_6state_model", 142, 68)
save_f2(mk_p2c_emit(6.4, TRUE),             "Fig2c_1_mark_cooccupancy_only", 84, 68)
save_f2(mk_p2c_expr(6.4, TRUE, TRUE, 0.8),  "Fig2c_2_state_expression_only", 68, 68)
save_f2(mk_p2c_prop(6.4, TRUE, 0.8),        "Fig2c_3_state_proportion_only", 68, 66)
save_f2(wrap_plots(lapply(seq_along(v_assays), mk_volc_one, bpt = 6.2, standalone = FALSE), nrow = 1),
        "Fig2d_diff_chromatin_volcanoes", 172, 66)
for (i in seq_along(v_assays)) {
  save_f2(mk_volc_one(i, 6.4, TRUE), sprintf("Fig2d_%d_%s_volcano_only", i, gsub("-", "", v_assays[i])), 68, 66)
}
save_f2(mk_p2e(6.4, c(1.6, 4.3)), "Fig2e_module_multiomics_dotplot", 106, 72)
save_f2(p2f,                      "Fig2f_diff_peak_deeptools_heatmaps", 148, 94)
save_f2(mk_p2g(6.3, 1.2),         "Fig2g_12class_genomic_features",  106, 92)
save_f2(mk_p2h(6.4),              "Fig2h_colocalized_UpSet_matrix",   84, 68)
save_f2(mk_p2i(6.4, 0.8),         "Fig2i_module_promoter_H3K27ac",   106, 68)
save_f2(mk_p2j(6.4, 0.8),         "Fig2j_CRE_class_plasticity",       64, 66)
save_f2(mk_p2k(6.4, 0.8),         "Fig2k_normalization_sensitivity",  72, 66)

# ==============================================================================
# 2. Fig. S2 (9 面板 a-i, 183 x 247 mm): 融合 Mo3 四套着丝粒口径极性验证 + Mo1/Mo13
# ==============================================================================
smooth_vec <- function(v, k = 3L) {
  n <- length(v); if (n < 2L * k + 1L) return(v)
  as.numeric(stats::filter(c(rep(v[1], k), v, rep(v[n], k)), rep(1 / (2 * k + 1), 2 * k + 1))[(k + 1):(k + n)])
}

med_gd <- median(t200$gene_count[t200$gene_count > 0])
t200[, gd_sm := smooth_vec(gene_count, 4L), by = chr_short]
t200[, is_peri := gd_sm < (med_gd * 0.60)]
t200[, peri_rid := rleid(is_peri), by = chr_short]
peri_runs <- t200[, .(st = min(start) / 1e6, en = max(end) / 1e6, flag = is_peri[1], w = (max(end) - min(start)) / 1e6),
                  by = .(chr_short, peri_rid)][flag == TRUE & w >= 4.0]

s2_levels <- c("ATAC", "K4me3", "K27ac", "K27me", "IgG", "RNA")
diff_spec <- list(
  list(nm = "ATAC",  col = "dd_ATAC"),
  list(nm = "K4me3", col = "dd_K4"),
  list(nm = "K27ac", col = "dd_K27ac"),
  list(nm = "K27me", col = "dd_K27me"),
  list(nm = "IgG",   col = "lfc_IgG"),
  list(nm = "RNA",   col = "lfc_RNA")
)
s2_diff_dt <- rbindlist(lapply(diff_spec, function(sp) {
  d <- t200[, {
    sm_lfc <- pmax(-1.32, pmin(1.32, smooth_vec(get(sp$col), 3L)))
    .(mid_Mb = (start + end) / 2e6, lfc = sm_lfc, pos = pmax(0, sm_lfc), neg = pmin(0, sm_lfc))
  }, by = chr_short]
  d[, assay := sp$nm]
  d
}))[, assay := factor(assay, levels = s2_levels)]

mk_s2a <- function(bpt = 5.4, bot_pad = 1.6) {
  leg_dummy <- data.table(mid_Mb = c(0, 0), pos = c(0, 0),
                          dir = factor(c("4x-enriched (arms)", "2x-enriched (pericentromere)"),
                                       levels = c("4x-enriched (arms)", "2x-enriched (pericentromere)")),
                          chr_short = factor("Chr01", levels = sprintf("Chr%02d", 1:12)),
                          assay = factor("ATAC", levels = s2_levels))
  ggplot(s2_diff_dt, aes(x = mid_Mb)) +
    geom_rect(data = peri_runs, aes(xmin = st, xmax = en, ymin = -1.38, ymax = 1.38),
              inherit.aes = FALSE, fill = "#E4E4E7", alpha = 0.72) +
    geom_point(data = leg_dummy, aes(x = mid_Mb, y = pos, fill = dir), shape = 22, size = 0, alpha = 0) +
    geom_ribbon(aes(ymin = 0, ymax = pos), fill = COL_RB, alpha = 0.88) +
    geom_ribbon(aes(ymin = neg, ymax = 0), fill = COL_A056, alpha = 0.88) +
    geom_hline(yintercept = 0, colour = COL_RING, linewidth = 0.20) +
    facet_grid(assay ~ chr_short, scales = "free_x") +
    scale_fill_manual(values = c("4x-enriched (arms)" = COL_RB, "2x-enriched (pericentromere)" = COL_A056),
                      name = "Grey: pericentromere |") +
    scale_x_continuous(breaks = function(lim) if (lim[2] < 50) c(0, 25) else c(0, 35), expand = c(0.03, 0.04)) +
    scale_y_continuous(limits = c(-1.38, 1.38), breaks = c(-1.0, 0.0, 1.0), expand = c(0, 0)) +
    guides(fill = guide_legend(override.aes = list(size = 2.4, alpha = 1, colour = COL_RING))) +
    theme_lean(bpt) +
    theme(legend.position = "top", legend.margin = margin(b = -1.2, unit = "mm"),
          legend.title = element_text(size = 5.2, face = "bold", colour = "#52525B"),
          panel.spacing.x = unit(0.95, "mm"), panel.spacing.y = unit(0.55, "mm"),
          plot.margin = margin(0.9, 1.0, bot_pad, 1.0, "mm")) +
    labs(title = "IgG-calibrated chromosomal divergence: euchromatic arm gain vs pericentromeric loss",
         x = "Chromosomal coordinate (Mb)", y = "Smoothed Delta log2(4x / 2x)")
}

# S2b 上半框 (Mo3 核心验证!): 四套独立着丝粒周围划分口径 (Median / >=4Mb / PureArm-Core / Hi-C CompA-B) 极性一致性
pol4_dt <- rbindlist(list(
  copy(as.data.table(dat$polarity_igg_dt))[1:6][, def_s := "Median"],
  copy(as.data.table(dat$polarity_figS2a_dt))[1:6][, def_s := ">=4Mb"],
  copy(as.data.table(dat$polarity_corearm_dt))[1:6][, def_s := "CoreArm"],
  copy(as.data.table(dat$polarity_compAB_dt))[1:6][, def_s := "CompA/B"]
))
pol4_dt[, `:=`(
  as_s  = factor(fcase(assay == "ATAC-seq", "ATAC", assay == "H3K4me3", "K4",
                       assay == "H3K27ac", "27ac", assay == "H3K27me3", "27me",
                       assay == "IgG ctrl", "IgG", default = "RNA"),
                 levels = c("ATAC", "K4", "27ac", "27me", "IgG", "RNA")),
  def_f = factor(def_s, levels = c("Median", ">=4Mb", "CoreArm", "CompA/B"))
)]

mk_s2b_top <- function(bpt = 5.3, top_pad = 0.9) {
  ggplot(pol4_dt, aes(x = as_s, y = arm_minus_peri, fill = def_f)) +
    geom_hline(yintercept = 0, colour = COL_RING, linewidth = 0.25) +
    geom_vline(xintercept = 4.5, linetype = "dashed", colour = "#A1A1AA", linewidth = 0.26) +
    geom_col(position = position_dodge(0.76), width = 0.70, colour = COL_RING, linewidth = 0.16) +
    annotate("text", x = 2.5, y = 0.73, label = "4 definitions: all P_chr<=0.001", size = 5.2 / .pt, fontface = "bold", colour = COL_RB, family = "Arial") +
    annotate("text", x = 5.0, y = 0.26, label = "ns", size = 5.2 / .pt, fontface = "bold", colour = "#52525B", family = "Arial") +
    scale_fill_manual(values = c("Median" = COL_RB, ">=4Mb" = COL_OCHRE_MOR, "CoreArm" = COL_CONS, "CompA/B" = COL_A056),
                      labels = c("Median" = "Med", ">=4Mb" = "4Mb", "CoreArm" = "Core", "CompA/B" = "HiC"),
                      guide = guide_legend(nrow = 1), name = NULL) +
    scale_y_continuous(limits = c(-0.26, 0.82), breaks = c(-0.2, 0, 0.3, 0.6), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "top", legend.margin = margin(b = -1.2, unit = "mm"),
          legend.key.size = unit(1.4, "mm"), legend.key.spacing.x = unit(0.4, "mm"),
          axis.text.x = element_text(face = "bold", size = 5.2),
          plot.margin = margin(top_pad, 1.0, 0.5, 1.0, "mm")) +
    labs(title = "Arm - Peri polarity (4 definitions)", x = NULL, y = "Arm - Peri log2FC")
}

ns_s2 <- copy(dat$norm_sens[norm_code %in% c("RiP", "Total_CPM", "IgG_cal")])
ns_s2_m <- rbindlist(list(
  ns_s2[, .(assay, norm_code, dir = "4x-up", val =  RB_up_1p5fold / 1000)],
  ns_s2[, .(assay, norm_code, dir = "2x-up", val = -A056_up_1p5fold / 1000)]
))
ns_s2_m[, `:=`(
  as_s   = factor(fcase(assay == "ATAC-seq", "ATAC", assay == "H3K4me3", "K4",
                        assay == "H3K27ac", "27ac", default = "27me"),
                  levels = c("ATAC", "K4", "27ac", "27me")),
  norm_f = factor(fcase(norm_code == "RiP", "RiP", norm_code == "Total_CPM", "CPM", default = "IgG"),
                  levels = c("RiP", "CPM", "IgG")),
  dir    = factor(dir, levels = c("4x-up", "2x-up"))
)]

mk_s2b_bot <- function(bpt = 5.3) {
  ggplot(ns_s2_m, aes(x = as_s, y = val, fill = dir)) +
    geom_col(width = 0.64, colour = COL_RING, linewidth = 0.18) +
    geom_hline(yintercept = 0, colour = COL_RING, linewidth = 0.25) +
    facet_wrap(~ norm_f, nrow = 1) +
    scale_fill_manual(values = c("4x-up" = COL_RB, "2x-up" = COL_A056), breaks = c("4x-up", "2x-up"), name = NULL) +
    scale_y_continuous(limits = c(-6.4, 15.2), breaks = c(-6, 0, 6, 12), labels = function(x) sprintf("%d", abs(x)), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.19, 0.83), legend.direction = "vertical",
          legend.key.size = unit(1.45, "mm"),
          panel.spacing.x = unit(0.8, "mm"),
          axis.text.x = element_text(size = 5.2, face = "bold", angle = 28, hjust = 1),
          plot.margin = margin(0.6, 1.0, 0.8, 1.0, "mm")) +
    labs(title = "Diff. peaks by normalization", x = "Chromatin mark", y = "Diff. peaks (x10^3)")
}
p_s2b_new <- (mk_s2b_top(5.3, top_pad = 0.9) / mk_s2b_bot(5.3)) + PW_ZERO

ms_dt <- copy(dat$macro_state)
ms_dt[, st_s := factor(fcase(grepl("Active", state_class), "Active", grepl("Accessible", state_class), "Acc-only",
                             grepl("Bivalent", state_class), "Bivalent", default = "Polycomb"),
                       levels = c("Active", "Acc-only", "Polycomb", "Bivalent"))]

mk_s2c <- function(bpt = 5.4) {
  ggplot(ms_dt, aes(x = st_s, y = pct, fill = genotype)) +
    geom_col(position = position_dodge(0.72), width = 0.60, colour = COL_RING, linewidth = 0.22) +
    geom_text(aes(y = pct + 3.2, label = sprintf("%.1f", pct)), position = position_dodge(0.72),
              size = 5.2 / .pt, fontface = "bold", family = "Arial") +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_y_continuous(limits = c(0, 90), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.78, 0.86),
          axis.text.x = element_text(face = "bold", size = 5.2)) +
    labs(title = "Macro-chromatin states", x = "State class", y = "Union loci (%)")
}

gd_cor <- rbindlist(lapply(c("RNA", "ATAC", "H3K4me3", "H3K27ac", "H3K27me3"), function(m) {
  cA <- if (m == "RNA") t200$A056_RNA else t200[[paste0("A056_", m)]]
  cB <- if (m == "RNA") t200$RB_RNA   else t200[[paste0("RB_", m)]]
  data.table(mark = m, genotype = c("A056", "RB"),
             rho = c(cor(t200$gene_count, cA, method = "spearman", use = "complete.obs"),
                     cor(t200$gene_count, cB, method = "spearman", use = "complete.obs")))
}))[, mark := factor(mark, levels = rev(c("H3K4me3", "H3K27ac", "RNA", "ATAC", "H3K27me3")))]

mk_s2d <- function(bpt = 5.4) {
  ggplot(gd_cor, aes(x = rho, y = mark, fill = genotype)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "#71717A", linewidth = 0.28) +
    geom_col(position = position_dodge(0.70), width = 0.60, colour = COL_RING, linewidth = 0.20) +
    geom_text(aes(x = ifelse(rho >= 0, rho + 0.03, rho - 0.03), label = sprintf("%.2f", rho),
                  hjust = ifelse(rho >= 0, 0, 1)),
              position = position_dodge(0.70), size = 5.2 / .pt, family = "Arial") +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_x_continuous(limits = c(-0.88, 1.15), breaks = c(-0.5, 0, 0.5, 1.0), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.84, 0.22),
          axis.text.y = element_text(face = "bold", size = 5.2)) +
    labs(title = "Gene-density coupling", x = "Spearman r vs gene density", y = NULL)
}

mg_igg <- copy(dat$metagene)
mg_long <- rbindlist(list(
  mg_igg[, .(assay, genotype, bin_idx, track = "ChIP", cpm = mean_CPM)],
  mg_igg[, .(assay, genotype, bin_idx, track = "IgG",  cpm = igg_CPM)]
))
mk_s2e <- function(bpt = 5.4) {
  ggplot(mg_long[assay %in% c("H3K4me3", "H3K27ac")], aes(x = bin_idx, y = cpm, colour = genotype, linetype = track)) +
    geom_line(linewidth = 0.55, key_glyph = "path") +
    facet_wrap(~ assay, nrow = 1, scales = "free_y") +
    scale_colour_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_linetype_manual(values = c("ChIP" = "solid", "IgG" = "22"), name = NULL) +
    scale_x_continuous(breaks = c(1, 30.5, 80.5, 110), labels = c("-3", "TSS", "TES", "3k"), expand = c(0.02, 0.02)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.83, 0.78),
          legend.spacing.y = unit(0.1, "mm"), legend.key.height = unit(1.5, "mm"), legend.key.width = unit(2.6, "mm")) +
    labs(title = "Signal vs IgG background", x = "Scaled gene body", y = "Mean CPM")
}

mb_rna <- copy(as.data.table(lit$mod8_box)[assay == "RNA-seq"])
mb_rna[, mod_s := factor(mb_short[mod_clean], levels = unname(mb_short))]

mk_s2f <- function(bpt = 5.4) {
  ggplot(mb_rna, aes(x = mod_s, y = val, fill = genotype)) +
    geom_boxplot(width = 0.62, position = position_dodge(0.74), outlier.shape = NA, colour = COL_RING, linewidth = 0.22, alpha = 0.85) +
    geom_point(position = position_jitterdodge(jitter.width = 0.10, dodge.width = 0.74, seed = 7),
               shape = 21, size = 0.72, alpha = 0.68, colour = COL_RING, stroke = 0.18, show.legend = FALSE) +
    scale_y_continuous(breaks = c(0, 3, 6, 9, 12)) +
    coord_cartesian(ylim = c(-0.3, 12.2)) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "A056 (2x)", "RB" = "RB (4x)"), name = NULL) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.78, 0.91), legend.direction = "horizontal",
          axis.text.x = element_text(face = "bold", size = 5.2)) +
    labs(title = "Transcriptional expression across 8 physiological modules", x = "Physiological module", y = "log2(TPM + 1)")
}

rl_all <- copy(as.data.table(lit$reg3_lfc_dt))
rl_all[, `:=`(reg_s = factor(fcase(region_3 == "Promoter", "pCRE", region_3 == "Genic", "gCRE", default = "dCRE"),
                             levels = c("pCRE", "gCRE", "dCRE")),
              as_s  = factor(fcase(assay == "ATAC-seq", "ATAC", assay == "H3K4me3", "K4", assay == "H3K27ac", "27ac", default = "27me"),
                             levels = c("ATAC", "K4", "27ac", "27me")))]

mk_s2g <- function(bpt = 5.4) {
  ggplot(rl_all, aes(x = as_s, y = abs_lfc, fill = reg_s)) +
    geom_boxplot(width = 0.64, position = position_dodge(0.74), outlier.shape = NA, colour = COL_RING, linewidth = 0.20, alpha = 0.88) +
    scale_y_continuous(breaks = c(0, 2, 4, 6)) +
    coord_cartesian(ylim = c(0, 7.95)) +
    scale_fill_manual(values = c("pCRE" = COL_OCHRE_MOR, "gCRE" = COL_CONS_MOR, "dCRE" = "#6B88A2"), name = NULL) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.50, 0.93), legend.direction = "horizontal",
          legend.key.size = unit(1.6, "mm"), axis.text.x = element_text(face = "bold", size = 5.2)) +
    labs(title = "Plasticity by mark & CRE class", x = "Chromatin mark", y = "|log2(4x / 2x)|")
}

# S2h (Mo13 修复 6 位基因编号!): 14 个八大模块代表候选基因跨五组学差异气泡图
s2h_dt <- copy(as.data.table(lit$s2h_cand_dot))
stopifnot(sum(grepl("\\([0-9]{2}G[0-9]{5}\\)$", s2h_dt$gene_symbol)) == 0L)
g14_ord <- unique(s2h_dt$gene_symbol)
s2h_dt[, `:=`(
  gene_f  = factor(gene_symbol, levels = rev(g14_ord)),
  assay_f = factor(assay, levels = c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3", "RNA-seq"))
)]

mk_s2h <- function(bpt = 5.4, dot_rng = c(1.0, 2.9)) {
  ggplot(s2h_dt, aes(x = assay_f, y = gene_f)) +
    geom_point(aes(size = pmin(10, mlogp), fill = lfc), shape = 21, colour = COL_RING, stroke = 0.26) +
    scale_fill_gradientn(colours = DIV_COLS_LEAN, limits = c(-2, 2), breaks = c(-2, 0, 2),
                         oob = scales::squish, name = "log2FC") +
    scale_size_continuous(range = dot_rng, breaks = c(1, 4, 8), limits = c(0, 10), name = "-log10P") +
    scale_x_discrete(labels = c("ATAC-seq" = "ATAC", "H3K4me3" = "K4me3", "H3K27ac" = "K27ac",
                                "H3K27me3" = "K27me3", "RNA-seq" = "RNA")) +
    theme_lean(bpt) +
    theme(axis.text.y = element_text(face = "italic", size = 5.2),
          axis.text.x = element_text(face = "bold", size = 5.2),
          legend.position = "right", legend.key.height = unit(2.0, "mm"), legend.margin = margin(l = -0.3, unit = "mm")) +
    labs(title = "Representative module candidate loci", x = "Modality", y = NULL)
}

up_full <- copy(dat$upset)
c15 <- up_full[, .(tot = sum(count)), by = combo][order(-tot)][1:min(.N, 15L)]$combo
up15 <- up_full[combo %in% c15][, combo := factor(combo, levels = rev(c15))]

mk_s2i <- function(bpt = 5.4) {
  ggplot(up15, aes(x = log10(count + 1), y = combo, fill = genotype)) +
    geom_col(position = position_dodge(0.74), width = 0.64, colour = COL_RING, linewidth = 0.16) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.84, 0.20),
          axis.text.y = element_text(size = 5.2, face = "bold")) +
    labs(title = "All chromatin co-occupancy states", x = "log10(Loci + 1)", y = NULL)
}

panels_s2 <- list(
  list(panel = "a", plot = mk_s2a(5.4, 2.7), x =   2.0, y_top =   2.8, w = 122.0, h = 88.0),
  list(panel = "b", plot = p_s2b_new,        x = 126.0, y_top =   2.8, w =  55.0, h = 88.0),

  list(panel = "c", plot = mk_s2c(5.4),      x =   2.0, y_top =  92.8, w =  56.0, h = 46.0),
  list(panel = "d", plot = mk_s2d(5.4),      x =  60.0, y_top =  92.8, w =  62.0, h = 46.0),
  list(panel = "e", plot = mk_s2e(5.4),      x = 124.0, y_top =  92.8, w =  57.0, h = 46.0),

  list(panel = "f", plot = mk_s2f(5.4),      x =   2.0, y_top = 140.8, w = 112.0, h = 46.0),
  list(panel = "g", plot = mk_s2g(5.4),      x = 116.0, y_top = 140.8, w =  65.0, h = 46.0),

  list(panel = "h", plot = mk_s2h(5.4),      x =   2.0, y_top = 188.8, w =  94.0, h = 56.2),
  list(panel = "i", plot = mk_s2i(5.4),      x =  98.0, y_top = 188.8, w =  83.0, h = 56.2)
)

coord_s2 <- assemble_clean_page(
  panels         = panels_s2,
  out_dir        = DIR_PLOT2,
  composite_stem = "FigS2_assembled",
  main_plot_stem = file.path(DIR_PLOT2, "FigS2_全基因组染色质状态分布与候选模块附图"),
  fig_tag        = "FigS2",
  page_w         = 183,
  page_h         = 247
)
fwrite(coord_s2, file.path(DIR_PLOT2, "AI_layout_coordinates_FigS2.tsv"), sep = "\t")

# Track 2: 导出 Fig. S2 自然比例独立单图库
save_s2(mk_s2a(6.2, 0.8),      "FigS2a_12chr_IgG_calibrated_divergence", 176, 108)
save_s2(p_s2b_new,             "FigS2b_4definition_polarity_and_norm_peaks", 88, 108)
save_s2(mk_s2c(6.4),           "FigS2c_macro_chromatin_states", 78, 66)
save_s2(mk_s2d(6.4),           "FigS2d_gene_density_coupling", 84, 66)
save_s2(mk_s2e(6.4),           "FigS2e_ChIP_vs_IgG_background", 88, 66)
save_s2(mk_s2f(6.4),           "FigS2f_module_RNA_expression", 118, 68)
save_s2(mk_s2g(6.4),           "FigS2g_plasticity_by_mark_and_CRE", 84, 66)
save_s2(mk_s2h(6.3, c(1.5, 4.0)), "FigS2h_14_candidate_loci_6digit_IDs", 112, 86)
save_s2(mk_s2i(6.3),           "FigS2i_all_15_cooccupancy_combinations", 102, 86)

# 生成 40 道青线水平对齐终检图 + 独立单图巡检拼表
run_lean_visual_qa(
  composite_pngs = c(file.path(DIR_PLOT2, "Fig2_assembled.png"), file.path(DIR_PLOT2, "FigS2_assembled.png")),
  standalone_dir = DIR_SA_F2_G,
  scratch_dir    = SCRATCH_QA
)
run_lean_visual_qa(
  composite_pngs = character(0),
  standalone_dir = DIR_SA_S2_G,
  scratch_dir    = SCRATCH_QA
)

cat("==== [DONE] Fig. 2 + Fig. S2 原稿风格重绘与青线终检图生成完毕! ====\n")
