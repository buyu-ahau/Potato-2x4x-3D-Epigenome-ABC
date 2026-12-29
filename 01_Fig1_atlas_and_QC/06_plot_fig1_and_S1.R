#!/usr/bin/env Rscript
# ==============================================================================
# 06_plot_fig1_and_S1.R — Fig. 1 与 Fig. S1 出版级主附图双轨矢量绘制
# 基于 M1-M11 审计定稿数据
# 重绘 Fig. 1 (14 面板 a-n, 183 x 247 mm + 自然比例单图库) 与 Fig. S1 (9 面板 a-i, 183 x 247 mm + 单图库)：
#   - Fig. 1a : 复刻原稿 Fig. 1A 经典“组培苗实拍 + 四列蓝顶橘腰奶油底插画式组学卡片”流程框（升级为 30 文库 6 模态）；
#   - Fig. 1d : 复刻原稿 Fig. 1B 经典 1:1 方形黑框 PCA（A056 暖棕 #B07D62 vs RB 深青 #2B7A8B，右下角粗体模态标签）；
#   - Fig. 1h : 复刻原稿 Fig. 1C 经典 Distal (#4E79C5) / Genic (#62A388) / Promoter (#F09A36) 三色水平堆叠柱；
#   - Fig. 1j : 复刻原稿 Fig. 1D 经典 deepTools “上方富集曲线 + 下方白-浅蓝-深海军蓝纵向全基因体热图 (-3kb..Gene..+3kb)”；
#   - Fig. 1l : 清洗全部裸拟南芥 AT/At 前缀基因符号，带白底光晕防散点遮挡；
#   - Fig. 1n : 复刻原稿 Fig. 5C 薰衣草紫调控高亮带 + 左上角 [0-ymax] 标尺 IGV 10 轨代表性区域；
#   - Fig. S1 : 纳入 M7 完整 30 文库（含 NC_A056-nc / NC_RB-nc）产出、9,209-SNP 基因型指纹 100% 验证图、
#               原稿 Fig. S1A/B 风格 Rep1 vs Rep2 密度散点图、M5 真 IgG>=4 严格信噪比 ATAC 7 分类分布、Mo13 非重叠 Top 10 窗口。
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

grDevices::pdfFonts(Arial = grDevices::pdfFonts()$Helvetica)
source(file.path(POTATO_CODE, "shared", "lean_6row_kit.R"))
source(file.path(POTATO_CODE, "shared", "morandi_palette_kit.R"))
suppressPackageStartupMessages({
  library(scales)
  library(png)
  library(GenomicRanges)
})

DATA_ROOT <- POTATO_DATA
RES_ROOT  <- POTATO_RES
SCRATCH_QA<- file.path(POTATO_QA, "qa_step1")

OUT_F1    <- file.path(RES_ROOT, "01_Fig1_多组学图谱与质控")
DIR_CACHE1<- file.path(OUT_F1, "缓存")
DIR_PLOT1 <- file.path(OUT_F1, "图")
ARCH_PLOT1<- file.path(OUT_F1, "_archive_pre_ppt_replot")

# 增量备份原图目录（绝不覆盖已有备份）
if (dir.exists(DIR_PLOT1) && !dir.exists(ARCH_PLOT1)) {
  dir.create(ARCH_PLOT1, recursive = TRUE, showWarnings = FALSE)
  file.copy(list.files(DIR_PLOT1, full.names = TRUE), ARCH_PLOT1, recursive = TRUE, overwrite = FALSE)
}
backup_pre_morandi(DIR_PLOT1, OUT_F1)

DIR_SA_F1_G <- file.path(RES_ROOT, "单图_自然比例_手动拼版/Fig1")
DIR_SA_F1_L <- file.path(DIR_PLOT1, "单图_自然比例_手动拼版")
DIR_SA_S1_G <- file.path(RES_ROOT, "单图_自然比例_手动拼版/FigS1")
DIR_SA_S1_L <- file.path(DIR_PLOT1, "单图_自然比例_手动拼版_FigS1")

for (d in c(DIR_SA_F1_G, DIR_SA_F1_L, DIR_SA_S1_G, DIR_SA_S1_L)) {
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
save_f1 <- mk_dual_saver(DIR_SA_F1_G, DIR_SA_F1_L)
save_s1 <- mk_dual_saver(DIR_SA_S1_G, DIR_SA_S1_L)

cs_obj    <- readRDS(file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/chipseeker_0d_all.rds"))
dat       <- readRDS(file.path(DIR_CACHE1, "fig1_all_data.rds"))
lit       <- readRDS(file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/lit_inspired_modules.rds"))
f3_meta   <- readRDS(file.path(RES_ROOT, "03_Fig3_三维基因组与边界/缓存/fig3_all_data.rds"))[c("pca_hic", "cor_hic")]
f4_hm     <- readRDS(file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合/缓存/fig4_all_data.rds"))$c4_hm
plant_img <- png::readPNG(file.path(DIR_CACHE1, "A056_RB_plantlet_photo.png"))
IMG_ASP   <- ncol(plant_img) / nrow(plant_img)

# 统一经典冷暖莫兰迪配色体系
COL_A056     <- COL_A056_MOR   # 2x A056 雾霾灰蓝 (#5B7C99)
COL_RB       <- COL_RB_MOR     # 4x RB 豆沙陶土红 (#C07A67)
COL_PCA_A056 <- COL_A056_MOR   # PCA 2x 雾霾灰蓝
COL_PCA_RB   <- COL_RB_MOR     # PCA 4x 豆沙陶土红
COL_CONS     <- COL_CONS_MOR   # 保守鼠尾草灰绿 (#7A9E8E)
COL_DIST_HR  <- "#6B88A2"      # 莫兰迪 Distal 雾钢蓝
COL_GENIC_HR <- "#7A9E8E"      # 莫兰迪 Genic 鼠尾草灰绿
COL_PROM_HR  <- "#C89F6B"      # 莫兰迪 Promoter 燕麦暖驼金
COL_BORDER   <- COL_BORDER_MOR
COL_RING     <- COL_RING_MOR
PAL_GENO     <- c("A056" = COL_A056, "RB" = COL_RB)
BLUE_HM_HR   <- BLUE_HM_MOR
PW_ZERO      <- plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0, "mm")))

clean_gene_lbl <- function(s) {
  x <- ifelse(is.na(s), "", as.character(s))
  x <- sub("^(?:AT|At)([A-Z]{2,}[0-9A-Za-z-]*)$", "\\1", x, perl = TRUE)
  x <- sub("^(?:AT|At)(RD22|TAR3|PAL1|PI4Kgamma3|MYB20|MYB15|BCAT-5|VIP1)$", "\\1", x, perl = TRUE)
  x
}

# ==============================================================================
# Row 1 (a | b | c): 原稿 Fig. 1A 卡片式流程框 | 30库产出 | 比对率与重复相关性
# ==============================================================================
mk_p1a <- function(bpt = 5.5, sz_scale = 1.0, w_mm = 94.0, h_mm = 41.5) {
  in_w <- max(30, w_mm - 2.0)
  in_h <- max(20, h_mm - 5.0)
  py0 <- 17.0; py1 <- 76.0
  ph_mm <- ((py1 - py0) / 100) * in_h
  pw_mm <- ph_mm * IMG_ASP
  px_span <- min(26.5, (pw_mm / in_w) * 100)
  if (px_span >= 26.5) {
    pw_mm   <- (26.5 / 100) * in_w
    ph_mm   <- pw_mm / IMG_ASP
    py_span <- (ph_mm / in_h) * 100
    py0     <- 46.5 - py_span / 2
    py1     <- 46.5 + py_span / 2
  }
  px_mid <- 14.2
  px0 <- px_mid - px_span / 2; px1 <- px_mid + px_span / 2

  s_hd <- max(5.2, 5.4 * sz_scale) / .pt
  s_tx <- max(5.2, 5.2 * sz_scale) / .pt

  # 四列原稿 Fig. 1A 风格插画卡片坐标: Hi-C | ATAC-seq | CUT&Tag | RNA-seq
  cx0 <- c(32.5, 49.3, 66.1, 82.9)
  cx1 <- cx0 + 15.6
  cmid<- (cx0 + cx1) / 2
  cards <- data.table(
    x0 = cx0, x1 = cx1, xm = cmid,
    hdr = c("Hi-C", "ATAC-seq", "CUT&Tag", "RNA-seq"),
    sub = c("Contact (6)", "Access. (4)", "Marks+IgG (14)", "Expr. (6)")
  )

  # 卡片 1 (Hi-C): 染色质环曲线 + 红白互作热图缩略块
  tt <- seq(0, 2 * pi, length.out = 60)
  hic_loop <- data.table(x = cmid[1] + 4.4 * sin(tt) * cos(tt * 0.5),
                         y = 57.5 + 7.5 * sin(tt))
  g_ij <- CJ(ix = 1:5, iy = 1:5)
  g_ij[, `:=`(
    xmin = cmid[1] - 4.6 + (ix - 1) * 1.84,
    xmax = cmid[1] - 4.6 + ix * 1.84,
    ymin = 20.0 + (iy - 1) * 4.2,
    ymax = 20.0 + iy * 4.2,
    fill_c = c("#9E5548", "#BD7464", "#D8A396", "#EFE0DA", "#FAF6F3")[pmin(5L, abs(ix - (6L - iy)) + 1L)]
  )]

  # 卡片 2 (ATAC-seq): 核小体串珠 + 天蓝色多峰开放染色质峰形
  xx_at <- seq(cx0[2] + 1.3, cx1[2] - 1.3, length.out = 80)
  u_at  <- (xx_at - cmid[2]) / 5.5
  yy_at <- 20.5 + 18.5 * exp(-((u_at + 0.55) / 0.20)^2) * 0.45 +
                  22.0 * exp(-((u_at - 0.02) / 0.17)^2) +
                  11.5 * exp(-((u_at - 0.58) / 0.22)^2)
  atac_pk <- data.table(x = xx_at, y = yy_at)
  nuc_at  <- data.table(x = cmid[2] + c(-4.4, -1.6, 1.8, 4.5), y = c(58.5, 54.0, 59.5, 55.0))

  # 卡片 3 (CUT&Tag): 组蛋白修饰核小体 + pA-Tn5 靶向弧 + 暖橙双峰
  xx_ct <- seq(cx0[3] + 1.3, cx1[3] - 1.3, length.out = 80)
  u_ct  <- (xx_ct - cmid[3]) / 5.5
  yy_ct <- 20.5 + 21.0 * exp(-((u_ct + 0.34) / 0.21)^2) +
                  18.5 * exp(-((u_ct - 0.36) / 0.23)^2)
  ct_pk  <- data.table(x = xx_ct, y = yy_ct)
  nuc_ct <- data.table(x = cmid[3] + c(-3.8, 0.0, 3.8), y = c(56.5, 60.5, 55.5))

  # 卡片 4 (RNA-seq): mRNA 转录本波浪 + 3x4 蓝白红表达热图块
  xx_rn <- seq(cx0[4] + 1.8, cx1[4] - 1.8, length.out = 60)
  rna_w1<- data.table(x = xx_rn, y = 60.5 + 2.4 * sin((xx_rn - cx0[4]) * 1.4))
  rna_w2<- data.table(x = xx_rn, y = 52.5 + 2.2 * cos((xx_rn - cx0[4]) * 1.5))
  hm_ij <- CJ(ix = 1:4, iy = 1:4)
  hm_cols <- c("#557591", "#96B0C4", "#F6F4F0", "#DBA895", "#BC7760")
  hm_vals <- c(1, 2, 4, 5,  5, 4, 2, 1,  2, 1, 5, 4,  4, 5, 2, 1)
  hm_ij[, `:=`(
    xmin = cmid[4] - 5.2 + (ix - 1) * 2.6,
    xmax = cmid[4] - 5.2 + ix * 2.6,
    ymin = 20.5 + (iy - 1) * 4.8,
    ymax = 20.5 + iy * 4.8,
    fill_c = hm_cols[hm_vals]
  )]

  ggplot() +
    # 左侧组培茎段表型瓶实拍框 (原稿 Fig. 1A 左)
    annotate("text", x = px0 + px_span * 0.23, y = 89.5, label = "A056 (2x)", fontface = "bold",
             size = s_hd, colour = COL_A056, family = "Arial") +
    annotate("text", x = px0 + px_span * 0.77, y = 89.5, label = "RB (4x)", fontface = "bold",
             size = s_hd, colour = COL_RB, family = "Arial") +
    annotation_custom(
      grid::rasterGrob(plant_img, width = unit(1, "npc"), height = unit(1, "npc"), interpolate = TRUE),
      xmin = px0, xmax = px1, ymin = py0, ymax = py1
    ) +
    annotate("rect", xmin = px0, xmax = px1, ymin = py0, ymax = py1, fill = NA, colour = "#71717A", linewidth = 0.25) +
    annotate("text", x = px_mid, y = 9.5, label = "0 d stem explants (1 cm)", size = s_tx, colour = "#27272A", family = "Arial") +

    # 指向右侧多组学卡片矩阵的粗箭头
    annotate("segment", x = px1 + 0.9, xend = 30.8, y = 50.0, yend = 50.0, colour = "#3F3F46", linewidth = 0.55,
             arrow = arrow(length = unit(1.1, "mm"), type = "closed")) +

    # 表观+三维虚线外框 (复刻原稿 Fig. 1A 围绕 Hi-C / ATAC / CUT&Tag 的虚线框)
    annotate("rect", xmin = cx0[1] - 0.9, xmax = cx1[3] + 0.9, ymin = 15.5, ymax = 96.8,
             fill = NA, colour = "#52525B", linetype = "dashed", linewidth = 0.26) +

    # 四张莫兰迪风格卡片: 雾蓝灰顶栏 + 暖杏沙副标题栏 + 燕麦奶油主卡片
    geom_rect(data = cards, aes(xmin = x0, xmax = x1, ymin = 83.0, ymax = 94.5),
              fill = "#BCCCD8", colour = COL_BORDER, linewidth = 0.30) +
    geom_text(data = cards, aes(x = xm, y = 88.8, label = hdr),
              size = s_hd, fontface = "bold", colour = COL_RING, family = "Arial") +
    geom_rect(data = cards, aes(xmin = x0, xmax = x1, ymin = 17.5, ymax = 80.8),
              fill = "#F8F6F2", colour = COL_BORDER, linewidth = 0.30) +
    geom_rect(data = cards, aes(xmin = x0 + 0.2, xmax = x1 - 0.2, ymin = 70.5, ymax = 80.5),
              fill = "#E9D6BE", colour = NA) +
    geom_text(data = cards, aes(x = xm, y = 75.5, label = sub),
              size = s_tx, fontface = "bold", colour = COL_RING, family = "Arial") +

    # 卡片 1 内部图形 (Hi-C)
    geom_path(data = hic_loop, aes(x, y), colour = "#627F9A", linewidth = 0.48) +
    annotate("point", x = cmid[1], y = 57.5, colour = COL_RB, size = 1.2) +
    geom_rect(data = g_ij, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = g_ij$fill_c, colour = NA) +
    annotate("rect", xmin = cmid[1] - 4.6, xmax = cmid[1] + 4.6, ymin = 20.0, ymax = 41.0, fill = NA, colour = COL_BORDER, linewidth = 0.26) +

    # 卡片 2 内部图形 (ATAC-seq)
    annotate("curve", x = cx0[2] + 2.0, y = 56.0, xend = cx1[2] - 2.0, yend = 56.5, curvature = 0.18, colour = "#58748E", linewidth = 0.36) +
    geom_point(data = nuc_at, aes(x, y), shape = 21, size = 1.7 * sz_scale, fill = "#7A98B0", colour = COL_BORDER, stroke = 0.24) +
    geom_ribbon(data = atac_pk, aes(x = x, ymin = 20.5, ymax = y), fill = "#9AB8AE", colour = "#668D80", linewidth = 0.32, alpha = 0.88) +

    # 卡片 3 内部图形 (CUT&Tag: K4me3 / K27ac / K27me3 + IgG)
    annotate("curve", x = cx0[3] + 2.0, y = 57.5, xend = cx1[3] - 2.0, yend = 57.0, curvature = -0.18, colour = "#5B6068", linewidth = 0.36) +
    geom_point(data = nuc_ct, aes(x, y + 1.0), shape = 21, size = 1.70 * sz_scale, fill = "#758EA6", colour = COL_BORDER, stroke = 0.24) +
    annotate("curve", x = cmid[3] - 3.6, y = 63.2, xend = cmid[3] + 3.4, yend = 59.0, curvature = -0.35,
             colour = "#B66F5C", linewidth = 0.36, arrow = arrow(length = unit(0.75, "mm"), type = "closed")) +
    annotate("text", x = cmid[3], y = 47.0, label = "K4me3 / K27ac\nK27me3", lineheight = 0.86,
             size = s_tx * 0.94, colour = "#4A5058", family = "Arial") +
    geom_ribbon(data = ct_pk, aes(x = x, ymin = 20.5, ymax = y), fill = "#DDB198", colour = "#B6765C", linewidth = 0.32, alpha = 0.88) +

    # 卡片 4 内部图形 (RNA-seq)
    geom_path(data = rna_w1, aes(x, y), colour = "#7A9E8E", linewidth = 0.48) +
    geom_path(data = rna_w2, aes(x, y), colour = "#6786A2", linewidth = 0.42) +
    geom_rect(data = hm_ij, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = hm_ij$fill_c, colour = "white", linewidth = 0.14) +
    annotate("rect", xmin = cmid[4] - 5.2, xmax = cmid[4] + 5.2, ymin = 20.5, ymax = 39.7, fill = NA, colour = COL_BORDER, linewidth = 0.26) +

    # 底部 30 文库（28 靶向 + 2 IgG，9,209 SNP 100% 校验通过）总括条
    annotate("rect", xmin = cx0[1], xmax = cx1[4], ymin = 2.8, ymax = 13.0, fill = "#EDF2F7", colour = "#A0AEC0", linewidth = 0.24) +
    annotate("text", x = (cx0[1] + cx1[4]) / 2, y = 7.9,
             label = "28 targeted + 2 paired IgG = 30 libraries (9,209-SNP 100% verified)",
             size = s_tx, fontface = "bold", colour = COL_RING, family = "Arial") +

    scale_x_continuous(limits = c(0, 100), expand = c(0, 0), breaks = NULL) +
    scale_y_continuous(limits = c(0, 100), expand = c(0, 0), breaks = NULL) +
    theme_lean(bpt) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank()) +
    labs(title = "Comparative multi-omics framework (0 d stem explants)")
}

# 更新 RNA-seq 为 M4 审定口径 (同时兼容展示 30 库有效对)
qg <- copy(dat$qc_group)
mod6_lev <- rev(c("Hi-C", "RNA-seq", "ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3"))
qg[, assay := factor(assay, levels = mod6_lev)]
max_y_1b <- max(qg$total_valid_M_pairs)

mk_p1b <- function(bpt = 5.5, txt_pt = 5.2) {
  ggplot(qg, aes(x = total_valid_M_pairs, y = assay, fill = genotype)) +
    geom_col(position = position_dodge(0.72), width = 0.64, colour = COL_RING, linewidth = 0.22) +
    geom_text(aes(x = total_valid_M_pairs + max_y_1b * 0.028, label = sprintf("%.1f", total_valid_M_pairs)),
              position = position_dodge(0.72), hjust = 0, size = max(txt_pt, 5.2) / .pt, colour = COL_RING, family = "Arial") +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_x_continuous(limits = c(0, max_y_1b * 1.34), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.80, 0.22)) +
    labs(title = "Valid yield", x = "Valid pairs (M)", y = NULL)
}

qa <- copy(dat$qc_all)[, assay := factor(assay, levels = mod6_lev)]
hc_m <- f3_meta$cor_hic
hic_r_A <- mean(hc_m[1:3, 1:3][upper.tri(hc_m[1:3, 1:3])])
hic_r_B <- mean(hc_m[4:6, 4:6][upper.tri(hc_m[4:6, 4:6])])
cw_all <- rbindlist(list(
  dat$cor_within[, .(mean_r = mean(pearson_r)), by = .(assay, genotype)],
  data.table(assay = c("Hi-C", "Hi-C"), genotype = c("A056", "RB"), mean_r = c(hic_r_A, hic_r_B))
))[, assay := factor(assay, levels = mod6_lev)]
cw_all[, lbl_x := fifelse(mean_r >= 0.85 & mean_r <= 0.905, 0.935, mean_r + 0.03)]

mk_p1c_map <- function(bpt = 5.5, show_leg = FALSE) {
  ggplot(qa, aes(x = align_rate_pct, y = assay, fill = genotype)) +
    geom_bar(stat = "summary", fun = "mean", position = position_dodge(0.72),
             width = 0.62, colour = COL_RING, linewidth = 0.22, alpha = 0.90) +
    geom_point(position = position_jitterdodge(jitter.height = 0.04, dodge.width = 0.72, seed = 1),
               shape = 21, size = 1.15, colour = COL_RING, stroke = 0.22, show.legend = FALSE) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"),
                      guide = if (show_leg) "legend" else "none", name = NULL) +
    scale_x_continuous(limits = c(0, 108), breaks = c(0, 50, 100), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = if (show_leg) "top" else "none",
          plot.margin = margin(0.9, 1.8, 0.8, 1.0, "mm")) +
    labs(title = "Mapping (%)", x = "Rate (%)", y = NULL)
}

mk_p1c_rep <- function(bpt = 5.5, show_y = FALSE, show_leg = FALSE) {
  ggplot(cw_all, aes(x = mean_r, y = assay, fill = genotype)) +
    geom_vline(xintercept = 0.90, linetype = "dashed", colour = "#71717A", linewidth = 0.26) +
    geom_col(position = position_dodge(0.72), width = 0.62, colour = COL_RING, linewidth = 0.22) +
    geom_text(aes(x = lbl_x, label = sprintf("%.2f", mean_r)), position = position_dodge(0.72),
              hjust = 0, size = 5.2 / .pt, colour = COL_RING, family = "Arial") +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"),
                      guide = if (show_leg) "legend" else "none", name = NULL) +
    scale_x_continuous(limits = c(0, 1.38), breaks = c(0, 0.5, 1.0), labels = c("0", "0.5", "1.0"), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(axis.text.y = if (show_y) element_text(size = 5.2) else element_blank(),
          axis.ticks.y = if (show_y) element_line(linewidth = 0.25) else element_blank(),
          legend.position = if (show_leg) "top" else "none",
          plot.margin = margin(0.9, 1.0, 0.8, 1.2, "mm")) +
    labs(title = "Replicate r", x = "Pearson r", y = NULL)
}

p1a <- mk_p1a(5.5, 0.98, w_mm = 94.0, h_mm = 41.5)
p1b <- mk_p1b(5.5, 5.2)
p1c <- (mk_p1c_map(5.5, FALSE) | mk_p1c_rep(5.5, FALSE, FALSE)) + plot_layout(widths = c(1.06, 1.02)) + PW_ZERO

# ==============================================================================
# Row 2 (d | e): 复刻原稿 Fig. 1B 1x6 方形黑框 PCA | Within vs Between r
# ==============================================================================
pca6_dt <- rbindlist(list(
  f3_meta$pca_hic[, .(assay = "Hi-C", genotype, PC1, PC2, var_PC1, var_PC2)],
  dat$pca_all[, .(assay, genotype, PC1, PC2, var_PC1, var_PC2)]
), use.names = TRUE)
pca_assays <- c("Hi-C", "RNA-seq", "ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3")
PAL_PCA_HR <- c("A056" = COL_PCA_A056, "RB" = COL_PCA_RB)

mk_pca_one <- function(i, bpt = 5.4, standalone = FALSE) {
  as_nm <- pca_assays[i]
  sub_p <- copy(pca6_dt[assay == as_nm])
  sub_p[, u1 := (PC1 - mean(range(PC1))) / max(1e-6, diff(range(PC1)) / 2)]
  sub_p[, u2 := (PC2 - mean(range(PC2))) / max(1e-6, diff(range(PC2)) / 2)]
  v1 <- sub_p$var_PC1[1]; v2 <- sub_p$var_PC2[1]
  p2_str <- if (v2 < 2.5) sprintf("%.1f%%", v2) else sprintf("%.0f%%", v2)
  # 自动选择零样本碰撞角放置模态名: 若右下角存在样本点 (如 Hi-C/RNA-seq), 放到底部居中偏左空白处
  d_br <- min(sqrt((sub_p$u1 - 1.05)^2 + (sub_p$u2 - (-1.15))^2), na.rm = TRUE)
  if (d_br < 0.55) {
    lbl_x <- -1.42; lbl_y <- -1.36; lbl_hj <- 0; lbl_vj <- 0
  } else {
    lbl_x <-  1.42; lbl_y <- -1.36; lbl_hj <- 1; lbl_vj <- 0
  }
  ggplot(sub_p, aes(x = u1, y = u2, fill = genotype)) +
    geom_point(shape = 21, size = if (standalone) 2.5 else 1.85, colour = "white", stroke = 0.28, alpha = 0.96) +
    annotate("text", x = lbl_x, y = lbl_y, label = as_nm, hjust = lbl_hj, vjust = lbl_vj,
             size = max(5.2, bpt) / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    scale_fill_manual(values = PAL_PCA_HR, labels = c("A056" = "A056 (2x)", "RB" = "RB (4x)"), name = NULL) +
    scale_x_continuous(breaks = c(-1, 0, 1), labels = c("-1", "0", "1")) +
    scale_y_continuous(breaks = c(-1, 0, 1), labels = c("-1", "0", "1")) +
    coord_fixed(ratio = 1, xlim = c(-1.55, 1.55), ylim = c(-1.55, 1.55)) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.40),
          plot.title = element_text(size = 5.2, face = "plain", colour = "#3F3F46", hjust = 0.5, margin = margin(b = 0.4, unit = "mm")),
          legend.position = if (i == 1L) "inside" else "none",
          legend.position.inside = c(0.36, 0.85),
          legend.key.size = unit(1.6, "mm"),
          axis.title.y = if (standalone || i == 1L) element_text(size = 5.3) else element_blank(),
          axis.text.y  = if (standalone || i == 1L) element_text(size = 5.2) else element_blank(),
          axis.ticks.y = if (standalone || i == 1L) element_line(linewidth = 0.25) else element_blank(),
          plot.margin = margin(0.6, 0.6, 0.6, 0.6, "mm")) +
    labs(title = sprintf("PC2 (%s)", p2_str),
         x = sprintf("PC1 (%.0f%%)", v1),
         y = if (standalone || i == 1L) "PC2" else NULL)
}
p1d <- wrap_plots(lapply(seq_along(pca_assays), mk_pca_one, bpt = 5.4, standalone = FALSE), nrow = 1) + PW_ZERO

wb_dt <- copy(dat$cor_wb_dt)
wb_dt[, `:=`(
  assay_s = factor(fcase(
    assay == "Hi-C", "HiC", assay == "RNA-seq", "RNA", assay == "H3K4me3", "K4",
    assay == "H3K27ac", "27ac", assay == "ATAC-seq", "ATAC", default = "27me"
  ), levels = c("HiC", "RNA", "K4", "27ac", "ATAC", "27me")),
  pair_type = factor(pair_type, levels = c("Within-genotype", "Between-genotype"))
)]

mk_p1e <- function(bpt = 5.5, top_pad = 0.8, bot_pad = 1.6) {
  ggplot(wb_dt, aes(x = assay_s, y = pearson_r, fill = pair_type)) +
    geom_hline(yintercept = 0, colour = COL_RING, linewidth = 0.24) +
    geom_bar(stat = "summary", fun = "mean", position = position_dodge(0.72),
             width = 0.62, colour = COL_RING, linewidth = 0.20, alpha = 0.90) +
    geom_point(position = position_jitterdodge(jitter.width = 0.04, dodge.width = 0.72, seed = 2),
               shape = 21, size = 1.10, colour = COL_RING, stroke = 0.22, show.legend = FALSE) +
    coord_cartesian(ylim = c(-0.22, 1.24)) +
    scale_fill_manual(values = c("Within-genotype" = COL_CONS, "Between-genotype" = "#CBD5E1"),
                      labels = c("Within-genotype" = "Within", "Between-genotype" = "Between"), name = NULL) +
    scale_y_continuous(breaks = c(0, 0.5, 1.0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.64, 0.90), legend.direction = "horizontal",
          legend.key.size = unit(1.6, "mm"), axis.text.x = element_text(size = 5.2, face = "bold"),
          plot.margin = margin(top_pad, 1.0, bot_pad, 1.0, "mm")) +
    labs(title = "Within vs between r", x = "Modality", y = "Pearson r")
}
p1e <- mk_p1e(5.5, top_pad = 0.7, bot_pad = 1.8)

# ==============================================================================
# Row 3 (f | g | h | i): FRiP | ATAC 周期 | 原稿 Fig. 1C 三色峰分布 | 双峰距离波
# ==============================================================================
frip_dt <- copy(dat$qc_all[assay %in% c("ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3")])
frip_dt[, frip_val := 100 * as.numeric(sub(".*FRiP=([0-9.]+).*", "\\1", metric_note))]
frip_dt[, assay_s := factor(fcase(assay == "ATAC-seq", "ATAC", assay == "H3K4me3", "K4me3",
                                  assay == "H3K27ac", "K27ac", default = "K27me3"),
                            levels = c("ATAC", "K4me3", "K27ac", "K27me3"))]

mk_p1f <- function(bpt = 5.5) {
  ggplot(frip_dt, aes(x = assay_s, y = frip_val, fill = genotype)) +
    geom_bar(stat = "summary", fun = "mean", position = position_dodge(0.70),
             width = 0.58, colour = COL_RING, linewidth = 0.22, alpha = 0.90) +
    geom_point(position = position_jitterdodge(jitter.width = 0.05, dodge.width = 0.70, seed = 3),
               shape = 21, size = 1.35, colour = COL_RING, stroke = 0.24, show.legend = FALSE) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_y_continuous(limits = c(0, 48), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.80, 0.86)) +
    labs(title = "Signal-to-noise (FRiP)", x = "Chromatin assay", y = "Reads in peaks (%)")
}

mk_p1g <- function(bpt = 5.5) {
  ym_1g <- max(dat$frag_dt$density_pct)
  ggplot(dat$frag_dt, aes(x = len, y = density_pct, colour = genotype, group = sample_clean)) +
    geom_vline(xintercept = c(100, 200, 400), linetype = "dotted", colour = "#A1A1AA", linewidth = 0.26) +
    geom_line(linewidth = 0.54, alpha = 0.92, key_glyph = "path") +
    annotate("text", x = 82,  y = ym_1g * 1.11, label = "NFR", size = 5.2 / .pt, colour = COL_RING, fontface = "bold", family = "Arial") +
    annotate("text", x = 232, y = ym_1g * 0.64, label = "1N",  size = 5.2 / .pt, colour = COL_RING, fontface = "bold", family = "Arial") +
    scale_colour_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_x_continuous(breaks = c(0, 200, 400, 600), expand = c(0.01, 0.01)) +
    scale_y_continuous(limits = c(0, ym_1g * 1.20), breaks = c(0, 0.2, 0.4, 0.6), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.80, 0.84)) +
    labs(title = "ATAC-seq periodicity", x = "Fragment size (bp)", y = "Fragments (%)")
}

# 严格采用原稿 Fig. 1C 配色与堆叠顺序 (左起 Distal 蓝 -> Genic 青绿 -> Promoter 暖橙)
main8 <- c("A056_ATAC", "RB_ATAC", "A056_H3K27ac", "RB_H3K27ac",
           "A056_H3K4me3", "RB_H3K4me3", "A056_H3K27me3", "RB_H3K27me3")
d3_long <- melt(dat$dist_3[group_id %in% main8], id.vars = c("group_id", "total_peaks"),
                measure.vars = c("Promoter", "Genic", "Distal Intergenic"),
                variable.name = "region_3", value.name = "pct")
# ggplot 水平堆叠条中排在 factor 最后一级的元素位于最左侧 (x=0 起)
d3_long[, `:=`(count_k = total_peaks * pct / 1e5,
               group_id = factor(group_id, levels = rev(main8)),
               region_3 = factor(region_3, levels = c("Promoter", "Genic", "Distal Intergenic")))]
tot_lbl_dt <- unique(d3_long[, .(group_id, tot_k = total_peaks / 1000, total_peaks)])
max_k_1h <- max(tot_lbl_dt$tot_k)
lab8 <- c("A056_ATAC" = "2x ATAC", "RB_ATAC" = "4x ATAC", "A056_H3K27ac" = "2x K27ac", "RB_H3K27ac" = "4x K27ac",
          "A056_H3K4me3" = "2x K4me3", "RB_H3K4me3" = "4x K4me3", "A056_H3K27me3" = "2x K27me3", "RB_H3K27me3" = "4x K27me3")

mk_p1h <- function(bpt = 5.5) {
  ggplot(d3_long, aes(x = count_k, y = group_id, fill = region_3)) +
    geom_col(width = 0.68, colour = "white", linewidth = 0.18) +
    geom_text(data = tot_lbl_dt, aes(x = tot_k + max_k_1h * 0.025, y = group_id, label = comma(total_peaks)),
              inherit.aes = FALSE, hjust = 0, size = 5.2 / .pt, colour = COL_RING, family = "Arial") +
    scale_fill_manual(
      values = c("Distal Intergenic" = COL_DIST_HR, "Genic" = COL_GENIC_HR, "Promoter" = COL_PROM_HR),
      breaks = c("Distal Intergenic", "Genic", "Promoter"),
      labels = c("Distal Intergenic" = "Distal", "Genic" = "Genic", "Promoter" = "Promoter"),
      name = NULL
    ) +
    scale_x_continuous(limits = c(0, max_k_1h * 1.56), breaks = c(0, 10, 20), expand = c(0, 0)) +
    scale_y_discrete(labels = lab8) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.79, 0.14),
          legend.key.size = unit(1.45, "mm"), legend.key.height = unit(1.3, "mm"),
          legend.spacing.y = unit(0.05, "mm")) +
    labs(title = "Peak genomic annotation", x = "Number of peaks (x10^3)", y = NULL)
}

cd_dt <- copy(lit$cre_dist)[, log_d := log10(abs_dist + 1)]
mk_p1i <- function(bpt = 5.5) {
  ggplot(cd_dt, aes(x = log_d, colour = genotype, linetype = assay)) +
    annotate("rect", xmin = log10(3001), xmax = 5.85, ymin = 0, ymax = 0.70, fill = "#F4F4F5") +
    geom_vline(xintercept = log10(3001), linetype = "dashed", colour = "#71717A", linewidth = 0.28) +
    geom_density(linewidth = 0.58, adjust = 1.05, key_glyph = "path") +
    annotate("text", x = 1.65, y = 0.62, label = "pCRE\n(<=3 kb)", size = 5.2 / .pt, fontface = "bold", colour = COL_A056, lineheight = 0.90, family = "Arial") +
    annotate("text", x = 4.62, y = 0.62, label = "dCRE\n(>3 kb)",  size = 5.2 / .pt, fontface = "bold", colour = "#3F3F46", lineheight = 0.90, family = "Arial") +
    scale_colour_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_linetype_manual(values = c("ATAC-seq" = "solid", "H3K27ac" = "22"),
                          labels = c("ATAC-seq" = "ATAC", "H3K27ac" = "K27ac"), name = NULL) +
    scale_x_continuous(limits = c(0, 5.85), breaks = c(0, 2, log10(3001), 4, 5), labels = c("0", "0.1", "3", "10", "100"), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 0.70), expand = c(0, 0), n.breaks = 4) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.24, 0.44),
          legend.spacing.y = unit(0.2, "mm"), legend.key.width = unit(3.0, "mm")) +
    labs(title = "Bimodal CRE-to-TSS wave", x = "|Distance to TSS| (kb)", y = "Density")
}

p1f <- mk_p1f(5.5); p1g <- mk_p1g(5.5); p1h <- mk_p1h(5.5); p1i <- mk_p1i(5.5)

# ==============================================================================
# Row 4 (j | k): 复刻原稿 Fig. 1D deepTools 曲线+蓝白全基因体热图 | 12染色体IgG分化矩阵
# ==============================================================================
bin_avg_rows_hm <- function(mat, n_out = 160L) {
  nr <- nrow(mat)
  if (nr <= n_out) return(mat)
  grp <- as.integer(cut(seq_len(nr), breaks = n_out, labels = FALSE))
  rowsum(mat, grp) / as.vector(table(grp))
}

mk_deeptools_pair <- function(as_nm, ttl_nm, zmax_v, show_y = FALSE, bpt = 5.3) {
  hm_l <- f4_hm[[as_nm]]
  mA_all <- rbind(hm_l$up_A, hm_l$st_A, hm_l$dn_A)
  mB_all <- rbind(hm_l$up_B, hm_l$st_B, hm_l$dn_B)
  ord <- order(rowMeans(mA_all[, 25:85, drop = FALSE]) + rowMeans(mB_all[, 25:85, drop = FALSE]), decreasing = TRUE)
  mA_s <- bin_avg_rows_hm(mA_all[ord, , drop = FALSE], 150L)
  mB_s <- bin_avg_rows_hm(mB_all[ord, , drop = FALSE], 150L)

  c_dt <- rbindlist(list(
    data.table(bin = 1:110, val = colMeans(mA_all), geno = "A056"),
    data.table(bin = 1:110, val = colMeans(mB_all), geno = "RB")
  ))
  p_top <- ggplot(c_dt, aes(x = bin, y = val, colour = geno)) +
    geom_vline(xintercept = c(30.5, 80.5), linetype = "dotted", colour = "#A1A1AA", linewidth = 0.24) +
    geom_line(linewidth = 0.56, key_glyph = "path") +
    scale_colour_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"),
                        guide = if (show_y) "legend" else "none", name = NULL) +
    scale_x_continuous(limits = c(1, 110), expand = c(0, 0), breaks = NULL) +
    scale_y_continuous(n.breaks = 3, expand = expansion(mult = c(0.06, 0.14))) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.32),
          legend.position = if (show_y) "inside" else "none",
          legend.position.inside = c(0.76, 0.78),
          legend.key.width = unit(2.2, "mm"), legend.key.height = unit(1.4, "mm"),
          axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.title.y = if (show_y) element_text(size = 5.2) else element_blank(),
          plot.margin = margin(0.6, 0.7, 0.2, if (show_y) 0.9 else 0.5, "mm")) +
    labs(title = ttl_nm, y = if (show_y) "Sig/IgG" else NULL)

  nr <- nrow(mA_s)
  # 左右并排 A056 (2x) 与 RB (4x) 两条原稿 Fig. 1D 风格蓝白纵向热图柱 (中间留 20 列白缝防 -3k/3k 粘连，且严防 pmin 剥离矩阵维度)
  mA_c <- mA_s; mA_c[mA_c > zmax_v] <- zmax_v
  mB_c <- mB_s; mB_c[mB_c > zmax_v] <- zmax_v
  full_mat <- cbind(mA_c, matrix(NA_real_, nr, 22L), mB_c)
  nc_tot   <- ncol(full_mat)
  dt_hm    <- CJ(r = seq_len(nr), x = seq_len(nc_tot))
  dt_hm[, `:=`(y = nr - r + 1L, z = as.vector(t(full_mat)))]
  p_bot <- ggplot(dt_hm, aes(x = x, y = y, fill = z)) +
    geom_raster() +
    annotate("rect", xmin = 0.5,   xmax = 110.5, ymin = 0.5, ymax = nr + 0.5, fill = NA, colour = COL_RING, linewidth = 0.30) +
    annotate("rect", xmin = 132.5, xmax = 242.5, ymin = 0.5, ymax = nr + 0.5, fill = NA, colour = COL_RING, linewidth = 0.30) +
    annotate("text", x = 55.5,  y = nr * 0.94, label = "2x", size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    annotate("text", x = 187.5, y = nr * 0.94, label = "4x", size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    scale_fill_gradientn(
      colours = BLUE_HM_HR, limits = c(0.6, zmax_v), oob = scales::squish, na.value = "white",
      breaks = c(1, round(zmax_v, 1)), name = NULL,
      guide = guide_colorbar(display = "rectangles", barwidth = unit(1.2, "mm"), barheight = unit(12, "mm"),
                             frame.colour = COL_RING, frame.linewidth = 0.24, ticks.colour = COL_RING)
    ) +
    scale_x_continuous(
      limits = c(0.5, 242.5), expand = c(0, 0),
      breaks = c(12, 55.5, 99, 144, 187.5, 231),
      labels = c("-3k", "Gene", "3k", "-3k", "Gene", "3k")
    ) +
    scale_y_continuous(limits = c(0.5, nr + 0.5), expand = c(0, 0), breaks = NULL) +
    theme_lean(bpt, frame = FALSE) +
    theme(axis.line = element_blank(),
          axis.text.x = element_text(size = 5.2),
          axis.ticks.x = element_line(linewidth = 0.22),
          axis.title.y = if (show_y) element_text(size = 5.2) else element_blank(),
          legend.margin = margin(l = -0.4, unit = "mm"),
          plot.margin = margin(0.1, 0.5, 0.8, if (show_y) 0.9 else 0.5, "mm")) +
    labs(x = if (as_nm == "H3K27ac") "Distance across gene body" else " ", y = if (show_y) "Genes" else NULL)

  (p_top / p_bot) + plot_layout(heights = c(1.05, 2.35)) + PW_ZERO
}

p1j <- (mk_deeptools_pair("ATAC-seq", "ATAC-seq", 1.8, TRUE,  5.2) |
        mk_deeptools_pair("H3K4me3",  "H3K4me3",  6.4, FALSE, 5.2) |
        mk_deeptools_pair("H3K27ac",  "H3K27ac",  4.0, FALSE, 5.2) |
        mk_deeptools_pair("H3K27me3", "H3K27me3", 2.0, FALSE, 5.2)) + PW_ZERO

cm_div <- copy(lit$chr_div_mat)
cm_div[modality == "Hi-C PC1", modality := "Hi-C"]
mod6_lbl_k <- c("Hi-C" = "Hi-C (dPC1)", "RNA-seq" = "RNA-seq", "ATAC-seq" = "ATAC-seq",
                "H3K4me3" = "H3K4me3", "H3K27ac" = "H3K27ac", "H3K27me3" = "H3K27me3")
cm_div[, `:=`(modality = factor(modality, levels = mod6_lev),
              chr_num  = factor(sub("^Chr", "", as.character(chr_short)), levels = sprintf("%02d", 1:12)))]

mk_p1k <- function(bpt = 5.4, dot_rng = c(0.9, 2.6), top_pad = 0.8, bot_pad = 1.6) {
  ggplot(cm_div, aes(x = chr_num, y = modality)) +
    geom_point(aes(size = neg_logP, fill = mean_lfc), shape = 21, colour = COL_RING, stroke = 0.26) +
    scale_fill_gradientn(colours = DIV_COLS_LEAN, limits = c(-0.35, 0.35), breaks = c(-0.3, 0, 0.3),
                         oob = scales::squish, name = "4x-2x  ") +
    scale_size_continuous(range = dot_rng, breaks = c(2, 8, 14), name = "-logP") +
    scale_y_discrete(labels = mod6_lbl_k) +
    theme_lean(bpt) +
    theme(axis.text.x = element_text(size = 5.2, face = "bold"),
          axis.text.y = element_text(size = 5.2, face = "bold"),
          legend.position = "right", legend.key.height = unit(2.2, "mm"),
          legend.margin = margin(l = -0.3, unit = "mm"),
          plot.margin = margin(top_pad, 0.8, bot_pad, 0.8, "mm")) +
    labs(title = "IgG-cal. chromosomal shift", x = "Chromosome (01 - 12)", y = NULL)
}
p1k <- mk_p1k(5.4, c(0.9, 2.5), top_pad = 0.6, bot_pad = 0.8)

# ==============================================================================
# Row 5 (l | m): 清洗裸 AT 前缀的五组学差异位点条带图 | 精细基因组元件富集气泡图
# ==============================================================================
ds5 <- copy(lit$deg_strip_5assay)
ds5[, callout := clean_gene_lbl(callout)]
strip_lev <- c("RNA-seq", "ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3")
ds5[, `:=`(assay = factor(assay, levels = strip_lev), x_num = as.numeric(factor(assay, levels = strip_lev)))]
setorder(ds5, assay, v_dir, padj, -log2FC)
ds5[nzchar(callout), callout := ifelse(duplicated(paste(assay, v_dir, callout)), "", callout)]
set.seed(20261126)
ds5[, x_jit := x_num + runif(.N, -0.25, 0.25)]
cnt_strip <- unique(ds5[, .(assay, x_num, n_up, n_dn)])
thr_bands <- data.table(xmin = c(0.50, 1.50), xmax = c(1.50, 5.50), ymin = c(-1.00, -0.585), ymax = c(1.00, 0.585))
thr_segs  <- data.table(x = c(0.52, 0.52, 1.52, 1.52), xend = c(1.48, 1.48, 5.48, 5.48), y = c(1.00, -1.00, 0.585, -0.585))

mk_p1l <- function(bpt = 5.5, pt_sz = 0.44) {
  # 确定性错层引线锚点: 每列按横坐标排序分配左右错层 (永不碰撞、零截断)
  call_dt <- copy(ds5[nzchar(callout)])
  setorder(call_dt, x_num, v_dir, x_jit)
  call_dt[, rk := seq_len(.N), by = .(x_num, v_dir)]
  call_dt[, nn := .N, by = .(x_num, v_dir)]
  call_dt[, `:=`(
    lx = fifelse(nn == 1L, x_num, fifelse(rk == 1L, x_num - 0.24, x_num + 0.24)),
    ly = fifelse(v_dir == "RB-up",
                 fifelse(rk == 1L, pmax(log2FC + 2.2, 6.2), pmax(log2FC + 2.2, 9.5)),
                 fifelse(rk == 1L, pmin(log2FC - 2.2, -6.6), pmin(log2FC - 2.2, -9.8)))
  )]
  call_dt[, ly := pmax(-10.8, pmin(10.8, ly))]
  call_dt[, ly_seg := fifelse(v_dir == "RB-up", ly - 0.65, ly + 0.65)]

  ggplot(ds5, aes(x = x_jit, y = log2FC)) +
    geom_rect(data = thr_bands, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              inherit.aes = FALSE, fill = "#F4F4F5", alpha = 0.90) +
    geom_segment(data = thr_segs, aes(x = x, xend = xend, y = y, yend = y),
                 inherit.aes = FALSE, linetype = "dashed", colour = "#71717A", linewidth = 0.26) +
    geom_point(data = ds5[v_dir == "ns"],      colour = "#D4D4D8", size = pt_sz * 0.85, alpha = 0.45, shape = 16, stroke = 0) +
    geom_point(data = ds5[v_dir == "A056-up"], colour = COL_A056,  size = pt_sz,        alpha = 0.62, shape = 16, stroke = 0) +
    geom_point(data = ds5[v_dir == "RB-up"],   colour = COL_RB,    size = pt_sz,        alpha = 0.62, shape = 16, stroke = 0) +
    geom_segment(data = call_dt, aes(x = x_jit, y = log2FC, xend = lx, yend = ly_seg),
                 inherit.aes = FALSE, colour = "#3F3F46", linewidth = 0.25) +
    geom_point(data = call_dt, aes(fill = v_dir), shape = 21, size = pt_sz * 3.1, colour = COL_RING, stroke = 0.30) +
    scale_fill_manual(values = c("RB-up" = COL_RB, "A056-up" = COL_A056), guide = "none") +
    geom_label(data = call_dt, aes(x = lx, y = ly, label = callout), inherit.aes = FALSE,
               size = 5.2 / .pt, fontface = "italic", family = "Arial", colour = COL_RING,
               fill = alpha("white", 0.82), label.size = 0, label.padding = unit(0.25, "mm")) +
    geom_text(data = cnt_strip, aes(x = x_num, y =  12.75, label = paste0("4x: ", comma(n_up))),
              inherit.aes = FALSE, size = 5.2 / .pt, fontface = "bold", colour = COL_RB, family = "Arial") +
    geom_text(data = cnt_strip, aes(x = x_num, y = -12.75, label = paste0("2x: ", comma(n_dn))),
              inherit.aes = FALSE, size = 5.2 / .pt, fontface = "bold", colour = COL_A056, family = "Arial") +
    scale_x_continuous(breaks = 1:5, labels = c("RNA-seq", "ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3"),
                       limits = c(0.45, 5.55), expand = c(0, 0)) +
    scale_y_continuous(breaks = c(-10, -5, 0, 5, 10)) +
    coord_cartesian(ylim = c(-14.2, 14.2), expand = FALSE) +
    theme_lean(bpt) +
    theme(axis.text.x = element_text(face = "bold", size = 5.2)) +
    labs(title = "Multi-omics differential loci strip (RB 4x vs A056 2x)", x = "Omics modality", y = "log2(4x / 2x)")
}

fd_dt <- copy(lit$feat_diag_dot)
fg_ord <- c("A056_H3K4me3", "RB_H3K4me3", "A056_H3K27ac", "RB_H3K27ac", "A056_ATAC", "RB_ATAC", "A056_H3K27me3", "RB_H3K27me3")
fg_lbl <- c("2x K4me3", "4x K4me3", "2x K27ac", "4x K27ac", "2x ATAC", "4x ATAC", "2x K27me3", "4x K27me3")
ft_ord <- c("Core Prom", "5' UTR", "1st Exon", "Intron", "3' UTR", "Distal")
fd_dt[, `:=`(grp_f = factor(group_id, levels = rev(fg_ord), labels = rev(fg_lbl)),
             feat_f = factor(feat, levels = ft_ord))]
diag_boxes <- data.table(
  xmin = c(0.52, 2.52, 0.52, 5.52), xmax = c(2.48, 5.48, 1.48, 6.48),
  ymin = c(6.52, 4.52, 2.52, 0.52), ymax = c(8.48, 6.48, 4.48, 2.48)
)

mk_p1m <- function(bpt = 5.5, dot_rng = c(0.9, 2.8)) {
  ggplot(fd_dt, aes(x = feat_f, y = grp_f)) +
    geom_rect(data = diag_boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              inherit.aes = FALSE, fill = NA, colour = "#52525B", linetype = "dashed", linewidth = 0.26) +
    geom_point(aes(size = pct, fill = fold_enr), shape = 21, colour = COL_RING, stroke = 0.26) +
    scale_fill_gradientn(name = "Fold enr.", colours = EXPR_COLS_LEAN, limits = c(0, 5.5), breaks = c(0, 2.5, 5), oob = scales::squish) +
    scale_size_continuous(name = "% peaks", range = dot_rng, breaks = c(10, 35, 60)) +
    theme_lean(bpt) +
    theme(axis.text.x = element_text(size = 5.2, face = "bold"),
          axis.text.y = element_text(size = 5.2, face = "bold"),
          legend.position = "right", legend.key.height = unit(2.1, "mm"), legend.margin = margin(l = 0, unit = "mm")) +
    labs(title = "Genomic feature enrichment", x = "Genomic element", y = NULL)
}

p1l <- mk_p1l(5.5, 0.44)
p1m <- mk_p1m(5.5, c(0.9, 2.7))

# ==============================================================================
# Row 6 (n): 复刻原稿 Fig. 5C 薰衣草紫高亮带 + 左上角 [0 - ymax] 标尺 IGV 10 轨代表性区域
# ==============================================================================
loc <- dat$locus
trk <- copy(loc$tracks)
trk_assays <- c("RNA-seq", "ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3")
trk[, `:=`(assay = factor(assay, levels = trk_assays), g_short = ifelse(genotype == "A056", "2x", "4x"))]
trk_levels <- as.vector(rbind(paste0(trk_assays, " (2x)"), paste0(trk_assays, " (4x)")))
trk[, track_id := factor(paste0(assay, " (", g_short, ")"), levels = trk_levels)]
# 采用原稿 Fig. 5C 按模态分组配色语义 (RNA 暖琥珀橙, ATAC 翠青绿, K4me3/K27ac 钢蓝, K27me3 紫褐)
PAL_TRK_ASSAY <- PAL_TRK_ASSAY_MOR
ymax_by_assay <- trk[, .(ymax = round(max(quantile(cpm, 0.998, na.rm = TRUE) * 1.15, max(cpm, na.rm = TRUE) * 0.7, 0.8), 1)), by = assay]
trk <- merge(trk, ymax_by_assay, by = "assay", sort = FALSE)[, y_norm := pmin(1.0, cpm / ymax)]
w_l_mb <- loc$window$win_start / 1e6; w_r_mb <- loc$window$win_end / 1e6
scale_tags <- unique(trk[, .(track_id, ymax)])[, `:=`(x_pos = w_r_mb - 0.00045, y_pos = 0.78, tag = sprintf("[0 - %.1f]", ymax))]
me_hl <- data.table(xmin = (loc$window$me_start - 300) / 1e6, xmax = (loc$window$me_end + 300) / 1e6)

gn <- copy(loc$genes); ex <- copy(loc$exons)
ex <- ex[start <= end & end >= loc$window$win_start & start <= loc$window$win_end]
gn[, y_row := ifelse(strand == "+", 1.40, 0.62)]
ex <- merge(ex, gn[, .(gene_id, y_row)], by = "gene_id")
gn[, `:=`(mid = (start + end) / 2, short_id = sub("^A157_", "", gene_id))]
gn[, lbl_x := pmin(pmax(mid / 1e6, w_l_mb + 0.0032), w_r_mb - 0.0034)]

mk_p1n <- function(bpt = 5.4) {
  p_tracks <- ggplot(trk, aes(x = pos / 1e6, y = y_norm)) +
    geom_rect(data = me_hl, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1.08), inherit.aes = FALSE, fill = COL_HL_BAND_MOR, alpha = 0.78) +
    geom_ribbon(aes(ymin = 0, ymax = y_norm, fill = assay), alpha = 0.92) +
    geom_text(data = scale_tags, aes(x = x_pos, y = y_pos, label = tag), inherit.aes = FALSE, hjust = 1, size = 5.2 / .pt, colour = "#27272A", family = "Arial") +
    facet_grid(track_id ~ ., switch = "y") +
    scale_fill_manual(values = PAL_TRK_ASSAY, guide = "none") +
    scale_x_continuous(limits = c(w_l_mb, w_r_mb), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1.08), expand = c(0, 0), breaks = NULL) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = "#D4D4D8", fill = NA, linewidth = 0.22),
          panel.spacing.y = unit(0.24, "mm"), strip.background = element_blank(),
          strip.text.y.left = element_text(angle = 0, hjust = 1, size = 5.2, face = "bold", colour = COL_RING),
          axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
          plot.margin = margin(0.7, 1.2, 0.0, 1.0, "mm")) +
    labs(title = "Representative multi-omics locus across active & Polycomb domains (Chr02: 37.27 - 37.34 Mb)")

  p_genes <- ggplot() +
    geom_rect(data = me_hl, aes(xmin = xmin, xmax = xmax, ymin = 0.06, ymax = 1.96), fill = COL_HL_BAND_MOR, alpha = 0.78) +
    geom_hline(yintercept = c(0.62, 1.40), colour = "#F4F4F5", linewidth = 0.24) +
    geom_segment(data = gn, aes(x = start / 1e6, xend = end / 1e6, y = y_row, yend = y_row), colour = "#4D6982", linewidth = 0.42) +
    geom_rect(data = ex, aes(xmin = start / 1e6, xmax = end / 1e6, ymin = y_row - 0.13, ymax = y_row + 0.13), fill = "#4D6982") +
    geom_text(data = gn, aes(x = lbl_x, y = ifelse(strand == "+", y_row + 0.36, y_row - 0.36),
                             label = paste0(short_id, ifelse(strand == "+", " (+)", " (-)"))),
              size = 5.2 / .pt, colour = COL_RING, family = "Arial", check_overlap = TRUE) +
    scale_x_continuous(limits = c(w_l_mb, w_r_mb), expand = c(0, 0), labels = function(x) sprintf("%.3f Mb", x)) +
    scale_y_continuous(limits = c(0.06, 1.96), breaks = c(0.62, 1.40), labels = c("- strand", "+ strand"), expand = c(0, 0)) +
    coord_cartesian(xlim = c(w_l_mb, w_r_mb), ylim = c(0.06, 1.96), clip = "on") +
    theme_lean(bpt, frame = FALSE) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = 5.2, face = "bold"),
          plot.margin = margin(0.0, 1.2, 0.7, 1.0, "mm")) +
    labs(x = "Chr02 coordinate (Mb)", y = NULL)

  (p_tracks / p_genes) + plot_layout(heights = c(3.90, 1.12)) + PW_ZERO
}
p1n <- mk_p1n(5.4)

# ==============================================================================
# Track 1: 组装 Fig. 1 整页主图 (183 x 247 mm, 14 面板 a-n)
# ==============================================================================
panels_fig1 <- list(
  list(panel = "a", plot = p1a, x =   2.0, y_top =   2.8, w =  94.0, h = 41.5),
  list(panel = "b", plot = p1b, x =  98.0, y_top =   2.8, w =  40.0, h = 41.5),
  list(panel = "c", plot = p1c, x = 140.0, y_top =   2.8, w =  41.0, h = 41.5),

  list(panel = "d", plot = p1d, x =   2.0, y_top =  46.2, w = 138.0, h = 33.0),
  list(panel = "e", plot = p1e, x = 142.0, y_top =  46.2, w =  39.0, h = 33.0),

  list(panel = "f", plot = p1f, x =   2.0, y_top =  81.1, w =  41.5, h = 34.0),
  list(panel = "g", plot = p1g, x =  45.5, y_top =  81.1, w =  41.5, h = 34.0),
  list(panel = "h", plot = p1h, x =  89.0, y_top =  81.1, w =  48.5, h = 34.0),
  list(panel = "i", plot = p1i, x = 139.5, y_top =  81.1, w =  41.5, h = 34.0),

  list(panel = "j", plot = p1j, x =   2.0, y_top = 117.0, w = 123.0, h = 47.0),
  list(panel = "k", plot = p1k, x = 127.0, y_top = 117.0, w =  54.0, h = 47.0),

  list(panel = "l", plot = p1l, x =   2.0, y_top = 165.9, w = 104.0, h = 36.0),
  list(panel = "m", plot = p1m, x = 108.0, y_top = 165.9, w =  73.0, h = 36.0),

  list(panel = "n", plot = p1n, x =   2.0, y_top = 203.8, w = 179.0, h = 41.5)
)

coord_fig1 <- assemble_clean_page(
  panels         = panels_fig1,
  out_dir        = DIR_PLOT1,
  composite_stem = "Fig1_assembled",
  main_plot_stem = file.path(DIR_PLOT1, "Fig1_多组学图谱与数据质量总图"),
  fig_tag        = "Fig1",
  page_w         = 183,
  page_h         = 247
)
fwrite(coord_fig1, file.path(DIR_PLOT1, "AI_layout_coordinates_Fig1.tsv"), sep = "\t")

# Track 2: 导出 Fig. 1 自然舒展比例单图库
save_f1(mk_p1a(6.4, 1.12, w_mm = 152, h_mm = 70), "Fig1a_design_and_30lib_cards", 152, 70)
save_f1(mk_p1b(6.5, 5.6), "Fig1b_sequencing_yield", 82, 66)
p1c_sa <- (mk_p1c_map(6.4, TRUE) | mk_p1c_rep(6.4, FALSE, FALSE)) +
  plot_layout(widths = c(1.06, 1.02), guides = "collect") &
  theme(legend.position = "top", legend.direction = "horizontal")
save_f1(p1c_sa, "Fig1c_mapping_and_replicate_r", 108, 68)
save_f1(mk_p1c_map(6.5, TRUE), "Fig1c_1_mapping_rate_only", 68, 68)
save_f1(mk_p1c_rep(6.5, TRUE, TRUE), "Fig1c_2_replicate_r_only", 68, 68)
save_f1(wrap_plots(lapply(seq_along(pca_assays), mk_pca_one, bpt = 6.2, standalone = TRUE), ncol = 3),
        "Fig1d_six_modality_PCA_grid", 176, 122)
save_f1(mk_p1e(6.5, 1.0, 0.8), "Fig1e_within_vs_between_r", 78, 64)
save_f1(mk_p1f(6.5), "Fig1f_FRiP_signal_to_noise", 74, 64)
save_f1(mk_p1g(6.5), "Fig1g_ATAC_periodicity", 76, 64)
save_f1(mk_p1h(6.5), "Fig1h_peak_genomic_annotation", 88, 66)
save_f1(mk_p1i(6.5), "Fig1i_bimodal_TSS_distance_wave", 76, 64)
p1j_sa <- (mk_deeptools_pair("ATAC-seq", "ATAC-seq", 1.8, TRUE,  6.2) |
           mk_deeptools_pair("H3K4me3",  "H3K4me3",  6.4, FALSE, 6.2) |
           mk_deeptools_pair("H3K27ac",  "H3K27ac",  4.0, FALSE, 6.2) |
           mk_deeptools_pair("H3K27me3", "H3K27me3", 2.0, FALSE, 6.2))
save_f1(p1j_sa, "Fig1j_deeptools_metagene_curves_and_heatmaps", 176, 86)
save_f1(mk_p1k(6.4, c(1.5, 4.0), 1.0, 1.0), "Fig1k_chromosomal_divergence_dotplot", 112, 68)
save_f1(mk_p1l(6.5, 0.68), "Fig1l_multiomics_diff_jitter_strip", 138, 76)
save_f1(mk_p1m(6.5, c(1.6, 4.4)), "Fig1m_diagonal_feature_enrichment", 106, 72)
save_f1(mk_p1n(6.3), "Fig1n_representative_Chr02_locus", 183, 84)

# ==============================================================================
# 2. Fig. S1 (9 面板 a-i, 183 x 247 mm): 融合原稿 Fig. S1 密度散点 + M5/M7/Mo13 新数据
# ==============================================================================
q30 <- copy(dat$qc_30libs_full)
q30[, s_short := paste0(
  ifelse(genotype == "A056", "2x-", "4x-"),
  fcase(assay == "Hi-C", "HiC-", assay == "RNA-seq", "RNA-", assay == "ATAC-seq", "ATAC-",
        assay == "H3K4me3", "K4-", assay == "H3K27ac", "27ac-", assay == "H3K27me3", "27me-", default = "IgG"),
  ifelse(assay == "CUT&Tag_IgG", "", sub("rep", "", replicate))
)]
q30[, as_ord := factor(assay, levels = c("Hi-C", "RNA-seq", "ATAC-seq", "H3K4me3", "H3K27ac", "H3K27me3", "CUT&Tag_IgG"))]
setorder(q30, as_ord, genotype, replicate)
q30[, s_short := factor(s_short, levels = unique(s_short))]
q30_melt <- rbindlist(list(
  q30[, .(s_short, genotype, tier = "Raw pairs",   val_M = raw_read_pairs / 1e6)],
  q30[, .(s_short, genotype, tier = "Valid pairs", val_M = valid_pairs / 1e6)]
))[, tier := factor(tier, levels = c("Raw pairs", "Valid pairs"))]

mk_s1a <- function(bpt = 5.4, bot_pad = 0.8) {
  ggplot(q30_melt, aes(x = s_short, y = val_M, fill = interaction(genotype, tier))) +
    geom_col(position = "identity", width = 0.72, colour = COL_RING, linewidth = 0.16) +
    scale_fill_manual(
      values = c("A056.Raw pairs" = COL_A056_LT_MOR, "A056.Valid pairs" = COL_A056,
                 "RB.Raw pairs"   = COL_RB_LT_MOR,   "RB.Valid pairs"   = COL_RB),
      labels = c("A056.Raw pairs" = "2x raw", "A056.Valid pairs" = "2x valid",
                 "RB.Raw pairs"   = "4x raw", "RB.Valid pairs"   = "4x valid"), name = NULL
    ) +
    scale_y_sqrt(breaks = c(0, 10, 50, 150, 350, 600), expand = expansion(mult = c(0, 0.10))) +
    theme_lean(bpt) +
    theme(axis.text.x = element_text(angle = 58, hjust = 1, size = 5.2),
          legend.position = "inside", legend.position.inside = c(0.68, 0.88),
          legend.direction = "horizontal", legend.key.size = unit(1.6, "mm"),
          plot.margin = margin(0.9, 1.0, bot_pad, 1.0, "mm")) +
    labs(title = "Raw vs valid read yield across all 30 libraries (incl. paired IgG)", x = "Individual library (n = 30)", y = "Read pairs (M, sqrt)")
}

q30_dup <- q30[!is.na(dup_rate_pct)]
q30_dup[, as_s := factor(fcase(assay == "Hi-C", "HiC", assay == "ATAC-seq", "ATAC", assay == "H3K4me3", "K4",
                               assay == "H3K27ac", "27ac", assay == "H3K27me3", "27me", default = "IgG"),
                         levels = c("HiC", "ATAC", "K4", "27ac", "27me", "IgG"))]
mk_s1b <- function(bpt = 5.4, bot_pad = 3.8) {
  ggplot(q30_dup, aes(x = as_s, y = dup_rate_pct, fill = genotype)) +
    geom_bar(stat = "summary", fun = "mean", position = position_dodge(0.70), width = 0.60, colour = COL_RING, linewidth = 0.20, alpha = 0.90) +
    geom_point(position = position_jitterdodge(jitter.width = 0.04, dodge.width = 0.70, seed = 1),
               shape = 21, size = 1.20, colour = COL_RING, stroke = 0.22, show.legend = FALSE) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_y_continuous(limits = c(0, 86), breaks = c(0, 25, 50, 75), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.28, 0.86),
          axis.text.x = element_text(face = "bold", size = 5.2),
          plot.margin = margin(0.9, 1.0, bot_pad, 1.0, "mm")) +
    labs(title = "PCR duplication", x = "Assay (+IgG)", y = "Duplicates (%)")
}

# M7 新增面板 S1c: 30 文库 9,209-SNP DNA 基因型指纹二维鉴定散点图 (100% 区分 2x vs 4x 及 Hi-C 互换样本)
snp_dt <- copy(dat$snp_30libs_verify)
snp_dt[, is_special := fifelse(modality == "CUT&Tag_IgG", "Paired IgG",
                        fifelse(library_name %in% c("HiRB-0d_HiRB-0d-1", "HiA056-0d_HiA056-0d-2"), "Curated Hi-C", "Standard"))]
mk_s1c <- function(bpt = 5.4, bot_pad = 5.4, standalone = FALSE) {
  ggplot(snp_dt, aes(x = 100 * A056_ALT_allele_frac, y = 100 * RB_ALT_allele_frac, fill = expected_geno, shape = is_special)) +
    geom_point(size = if (standalone) 2.3 else 1.95, colour = COL_RING, stroke = 0.28, alpha = 0.92) +
    annotate("text", x = 84, y = 14, label = "A056 (2x)\n15/15 PASS", size = 5.2 / .pt, fontface = "bold", colour = COL_A056, lineheight = 0.88, family = "Arial") +
    annotate("text", x = 28, y = 55, label = "RB (4x)\n15/15 PASS",   size = 5.2 / .pt, fontface = "bold", colour = COL_RB,   lineheight = 0.88, family = "Arial") +
    scale_fill_manual(values = PAL_GENO, guide = "none") +
    scale_shape_manual(values = c("Standard" = 21, "Paired IgG" = 22, "Curated Hi-C" = 24), name = NULL) +
    scale_x_continuous(breaks = c(0, 50, 100)) +
    scale_y_continuous(breaks = c(0, 30, 60)) +
    { if (standalone) coord_fixed(ratio = 100 / 72, xlim = c(-6, 108), ylim = c(-4, 72))
      else coord_cartesian(xlim = c(-6, 108), ylim = c(-4, 72)) } +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.68, 0.80),
          legend.key.size = unit(1.5, "mm"),
          plot.margin = margin(0.9, 1.0, bot_pad, 1.0, "mm")) +
    labs(title = "30-lib SNP identity", x = "A056-ALT (%)", y = "RB-ALT (%)")
}

# 复刻原稿 Fig. S1A/B 风格: Rep1 vs Rep2 Log10(CPM + 1) 密度散点图 (蓝-黄-红密度色条 + 左上角 Pearson r)
build_rep_density_dt <- function(fc_rel, ga_nm, gb_nm) {
  fc <- fread(file.path(DATA_ROOT, fc_rel), skip = 1)
  u_gr <- GRanges(fc$Chr, IRanges(fc$Start, fc$End))
  pA <- GRanges(cs_obj$final_anno[[ga_nm]]$chr, IRanges(cs_obj$final_anno[[ga_nm]]$start, cs_obj$final_anno[[ga_nm]]$end))
  pB <- GRanges(cs_obj$final_anno[[gb_nm]]$chr, IRanges(cs_obj$final_anno[[gb_nm]]$start, cs_obj$final_anno[[gb_nm]]$end))
  fc_s <- fc[overlapsAny(u_gr, c(pA, pB))]
  cm <- as.matrix(fc_s[, 7:10, with = FALSE])
  cpm <- sweep(cm, 2, colSums(cm) / 1e6, "/")
  lg  <- log10(cpm + 1)
  mk_one <- function(c1, c2, lbl) {
    x <- lg[, c1]; y <- lg[, c2]
    r_val <- cor(x, y)
    # 二维核密度分级着色 (复刻原稿 Fig. S1A/B 蓝 -> 鹅黄 -> 砖红渐变)
    kd <- MASS::kde2d(x, y, n = 75)
    ix <- findInterval(x, kd$x); iy <- findInterval(y, kd$y)
    ix <- pmax(1L, pmin(75L, ix)); iy <- pmax(1L, pmin(75L, iy))
    dens <- kd$z[cbind(ix, iy)]
    set.seed(42)
    keep_i <- if (length(x) > 5500L) sample(length(x), 5500L) else seq_along(x)
    data.table(panel_lbl = lbl, r1 = x[keep_i], r2 = y[keep_i], dens = dens[keep_i], r_str = sprintf("r = %.2f", r_val))
  }
  list(a = mk_one(1, 2, ga_nm), b = mk_one(3, 4, gb_nm))
}
rd_at <- build_rep_density_dt("02_ATAC_560/counts_diff/ATAC_counts.txt", "A056_ATAC", "RB_ATAC")
rd_ac <- build_rep_density_dt("01_CUTTag_560/counts_diff/27ac/27ac_counts.txt", "A056_H3K27ac", "RB_H3K27ac")

mk_rep_scat_one <- function(dt_in, ttl, show_y = FALSE, show_leg = FALSE, bpt = 5.3) {
  mx <- max(c(dt_in$r1, dt_in$r2), na.rm = TRUE) * 1.03
  setorder(dt_in, dens)
  ggplot(dt_in, aes(x = r1, y = r2, colour = dens)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = COL_RING, linewidth = 0.26) +
    geom_point(size = 0.38, shape = 16, stroke = 0) +
    annotate("text", x = mx * 0.06, y = mx * 0.91, label = dt_in$r_str[1], hjust = 0,
             size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    scale_colour_gradientn(
      colours = DENS_COLS_MOR,
      name = "Dens.",
      guide = if (show_leg) guide_colorbar(barwidth = unit(1.3, "mm"), barheight = unit(13, "mm"),
                                           frame.colour = COL_RING, frame.linewidth = 0.22) else "none"
    ) +
    scale_x_continuous(breaks = c(0, 1, 2)) +
    scale_y_continuous(breaks = c(0, 1, 2)) +
    coord_fixed(ratio = 1, xlim = c(0, mx), ylim = c(0, mx), expand = FALSE) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.34),
          axis.title.y = if (show_y) element_text(size = 5.2) else element_blank(),
          legend.margin = margin(l = -0.3, unit = "mm"),
          plot.margin = margin(0.8, 0.9, 0.8, 0.9, "mm")) +
    labs(title = ttl, x = "Rep1 log10(CPM+1)", y = if (show_y) "Rep2 log10(CPM+1)" else NULL)
}
p_s1d <- (mk_rep_scat_one(rd_at$a, "2x ATAC-seq", TRUE,  FALSE, 5.3) |
          mk_rep_scat_one(rd_at$b, "4x ATAC-seq", FALSE, FALSE, 5.3) |
          mk_rep_scat_one(rd_ac$a, "2x H3K27ac",  FALSE, FALSE, 5.3) |
          mk_rep_scat_one(rd_ac$b, "4x H3K27ac",  FALSE, TRUE,  5.3)) + PW_ZERO

# S1e: 纳入 IgG>=4 严格信噪比阶段的四级峰质控漏斗 (M5)
rs_dt  <- copy(cs_obj$rep_summary)
rs_agg <- rs_dt[, .(macs = as.numeric(mean(macs3_q05_peaks)), numt = as.numeric(mean(numt_removed_peaks))), by = .(genotype, assay)]
d3_pk  <- copy(cs_obj$dist_3[group_id %in% c("A056_ATAC","RB_ATAC","A056_H3K4me3","RB_H3K4me3","A056_H3K27ac","RB_H3K27ac","A056_H3K27me3","RB_H3K27me3")])
d3_pk[, `:=`(genotype = sub("_.*", "", group_id), assay = sub("^[^_]+_", "", group_id))]
ig4_cnt <- rbindlist(lapply(c("A056_ATAC","RB_ATAC","A056_H3K4me3","RB_H3K4me3","A056_H3K27ac","RB_H3K27ac","A056_H3K27me3","RB_H3K27me3"), function(nm) {
  d <- as.data.table(cs_obj$final_anno[[nm]])
  data.table(genotype = sub("_.*", "", nm), assay = sub("^[^_]+_", "", nm), igg4 = as.numeric(sum(d$IgG_ratio >= 4.0, na.rm = TRUE)))
}))
fun_dt <- merge(merge(rs_agg, d3_pk[, .(genotype, assay, igg2 = as.numeric(total_peaks))], by = c("genotype", "assay")),
                ig4_cnt, by = c("genotype", "assay"))
fun_long <- melt(fun_dt, id.vars = c("genotype", "assay"), measure.vars = c("macs", "numt", "igg2", "igg4"),
                 variable.name = "step", value.name = "peaks")
fun_long[, `:=`(
  as_lbl   = factor(fcase(assay == "H3K4me3", "K4me3", assay == "H3K27ac", "K27ac", assay == "H3K27me3", "K27me3", default = "ATAC"),
                    levels = c("K4me3", "K27ac", "ATAC", "K27me3")),
  grp      = paste0(genotype, "_", assay),
  step_lbl = factor(fcase(step == "macs", "MACS3", step == "numt", "-NUMT", step == "igg2", "IgG>=2", default = "IgG>=4"),
                    levels = c("MACS3", "-NUMT", "IgG>=2", "IgG>=4"))
)]

mk_s1e <- function(bpt = 5.4, top_pad = 0.9, bot_pad = 0.8) {
  ggplot(fun_long, aes(x = step_lbl, y = peaks / 1000, group = grp, colour = genotype, shape = as_lbl)) +
    geom_line(linewidth = 0.50, alpha = 0.88, show.legend = FALSE) +
    geom_point(size = 1.55, stroke = 0.32) +
    scale_colour_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL,
                        guide = guide_legend(order = 1, override.aes = list(shape = 16, size = 1.7))) +
    scale_shape_manual(values = c("K4me3" = 17, "K27ac" = 15, "ATAC" = 16, "K27me3" = 18), name = NULL,
                       guide = guide_legend(order = 2, override.aes = list(colour = "#27272A", size = 1.5))) +
    scale_y_continuous(limits = c(0, 78), breaks = c(0, 25, 50, 75), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.76, 0.72),
          legend.spacing.y = unit(0.3, "mm"), legend.key.height = unit(1.4, "mm"),
          axis.text.x = element_text(face = "bold", size = 5.2),
          plot.margin = margin(top_pad, 1.0, bot_pad, 1.0, "mm")) +
    labs(title = "4-stage peak QC funnel", x = "SNR filtering tier", y = "Peaks (x10^3)")
}

# S1f (Mo2 启动子 2kb vs 3kb 窗口一致性) & S1g (表达分层 TSS 富集剖面)
rc_dt <- copy(cs_obj$rep_concord)
rc_dt[, as_s := factor(fcase(assay == "ATAC", "ATAC", assay == "H3K4me3", "K4me3",
                             assay == "H3K27ac", "K27ac", default = "K27me3"),
                       levels = c("K4me3", "K27ac", "ATAC", "K27me3"))]
mk_s1f <- function(bpt = 5.4) {
  rc_j <- melt(rc_dt, id.vars = c("genotype", "as_s"), measure.vars = c("jaccard_prom2kb", "jaccard_prom3kb"),
               variable.name = "win", value.name = "jac")
  ggplot(rc_j, aes(x = as_s, y = jac, fill = genotype, alpha = win)) +
    geom_col(position = position_dodge(0.72), width = 0.64, colour = COL_RING, linewidth = 0.20) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_alpha_manual(values = c("jaccard_prom2kb" = 0.62, "jaccard_prom3kb" = 0.95),
                       labels = c("jaccard_prom2kb" = "-2/+0.5k", "jaccard_prom3kb" = "-3/+0.5k"), name = NULL) +
    scale_y_continuous(limits = c(0, 0.92), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.64, 0.84), legend.direction = "horizontal",
          legend.key.size = unit(1.5, "mm"), axis.text.x = element_text(face = "bold", size = 5.2)) +
    labs(title = "Promoter Jaccard (2k vs 3k)", x = "Chromatin mark", y = "Rep1 vs Rep2 Jaccard")
}

tp_all <- copy(dat$tss_profile)
gset_map <- c("Expressed_TPM1" = "Expressed", "All_genes" = "All genes", "Silent_TPM0.1" = "Silent", "Polycomb_target" = "Polycomb")
tp_all <- tp_all[gene_set %in% names(gset_map)]
tp_all[, gs_lbl := factor(gset_map[gene_set], levels = c("Expressed", "All genes", "Silent", "Polycomb"))]

mk_s1g_one <- function(as_nm, show_y = FALSE, leg_mode = "none", bpt = 5.4) {
  sd <- copy(tp_all[assay == as_nm])
  # 确保背景基线组 Silent 先绘制在底层，核心表达/Polycomb 曲线覆盖在上层，主次层次清晰
  sd[, grp_draw := factor(paste0(gs_lbl, "_", genotype),
                          levels = c("Silent_A056", "Silent_RB", "All genes_A056", "All genes_RB",
                                     "Expressed_A056", "Expressed_RB", "Polycomb_A056", "Polycomb_RB"))]
  setorder(sd, grp_draw, pos_bp)
  ggplot(sd, aes(x = pos_bp / 1000, y = log2_over_IgG, group = grp_draw,
                 colour = gs_lbl, linetype = genotype, linewidth = gs_lbl, alpha = gs_lbl)) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "#D4D4D8", linewidth = 0.24) +
    geom_vline(xintercept = 0, linetype = "dotted", colour = "#E4E4E7", linewidth = 0.24) +
    geom_line(lineend = "round", key_glyph = "path") +
    scale_colour_manual(
      values = c("Expressed" = COL_RB, "All genes" = COL_A056, "Silent" = "#8A9099", "Polycomb" = COL_CONS),
      drop = FALSE, name = NULL,
      guide = if (leg_mode == "col") guide_legend(override.aes = list(linetype = "solid", linewidth = 0.65, alpha = 1)) else "none"
    ) +
    scale_linewidth_manual(
      values = c("Expressed" = 0.58, "All genes" = 0.50, "Silent" = 0.38, "Polycomb" = 0.58),
      guide = "none"
    ) +
    scale_alpha_manual(
      values = c("Expressed" = 0.98, "All genes" = 0.92, "Silent" = 0.75, "Polycomb" = 0.98),
      guide = "none"
    ) +
    scale_linetype_manual(
      values = c("A056" = "32", "RB" = "solid"),
      labels = c("A056" = "2x", "RB" = "4x"), name = NULL,
      guide = if (leg_mode == "lty") guide_legend(override.aes = list(colour = COL_RING, linewidth = 0.65, alpha = 1)) else "none"
    ) +
    scale_x_continuous(breaks = c(-2.5, 0, 2.5), labels = c("-2.5", "TSS", "2.5"), expand = c(0.02, 0.02)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, if (leg_mode == "col") 0.38 else 0.24))) +
    theme_lean(bpt) +
    theme(legend.position = if (leg_mode != "none") "inside" else "none",
          legend.position.inside = if (leg_mode == "lty") c(0.28, 0.86) else c(0.38, 0.83),
          legend.key.height = unit(1.4, "mm"), legend.key.width = unit(2.8, "mm"),
          axis.title.y = if (show_y) element_text(size = 5.3) else element_blank()) +
    labs(title = as_nm, x = "TSS dist. (kb)", y = if (show_y) "log2(Sig / IgG)" else NULL)
}
p_s1g <- (mk_s1g_one("H3K4me3", TRUE, "lty") | mk_s1g_one("H3K27ac", FALSE, "none") |
          mk_s1g_one("ATAC-seq", FALSE, "none") | mk_s1g_one("H3K27me3", FALSE, "col")) + PW_ZERO

# S1h (M5 修复核心!): 真严格信噪比 ATAC (IgG>=4) vs 标准 ATAC (IgG>=2) vs 活性组蛋白重叠子集 (ATAC_ovHist) 7 分类分布
d7 <- copy(cs_obj$dist_7)
d7_cols <- c("Promoter", "5' UTR", "Exon", "Intron", "3' UTR", "Downstream", "Distal Intergenic")
d7_long <- melt(d7, id.vars = "group_id", measure.vars = d7_cols, variable.name = "feat", value.name = "pct")
g7_ord <- c("A056_ATAC", "A056_ATAC_IgG4", "A056_ATAC_ovActiveHistone",
            "RB_ATAC",   "RB_ATAC_IgG4",   "RB_ATAC_ovActiveHistone",
            "A056_H3K27ac", "RB_H3K27ac", "A056_H3K4me3", "RB_H3K4me3", "Genome_Background")
g7_lbl <- c("2x ATAC (IgG>=2)", "2x ATAC (IgG>=4)", "2x ATAC+ActiveHist",
            "4x ATAC (IgG>=2)", "4x ATAC (IgG>=4)", "4x ATAC+ActiveHist",
            "2x H3K27ac", "4x H3K27ac", "2x H3K4me3", "4x H3K4me3", "Genome bg")
d7_sub <- d7_long[group_id %in% g7_ord][, `:=`(
  group_f = factor(group_id, levels = rev(g7_ord), labels = rev(g7_lbl)),
  feat    = factor(feat, levels = rev(d7_cols))
)]
# 采用原稿 Fig. S1E 7 分类配色语义
PAL_FEAT7_HR <- PAL_FEAT7_MOR

mk_s1h <- function(bpt = 5.4) {
  ggplot(d7_sub, aes(x = pct, y = group_f, fill = feat)) +
    geom_col(width = 0.66, colour = "white", linewidth = 0.16) +
    scale_fill_manual(
      values = PAL_FEAT7_HR, breaks = d7_cols,
      labels = c("Promoter" = "Prom", "5' UTR" = "5'UTR", "Exon" = "Exon", "Intron" = "Intr",
                 "3' UTR" = "3'UTR", "Downstream" = "Down", "Distal Intergenic" = "Dist"),
      guide = guide_legend(nrow = 1),
      name = NULL
    ) +
    scale_x_continuous(limits = c(0, 100.3), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "top", legend.direction = "horizontal",
          legend.key.size = unit(1.45, "mm"), legend.key.spacing.x = unit(0.35, "mm"),
          legend.margin = margin(b = -0.6, unit = "mm"),
          axis.text.y = element_text(face = "bold", size = 5.2),
          plot.margin = margin(0.9, 2.6, 0.8, 1.0, "mm")) +
    labs(title = "Stringent SNR (IgG>=4) vs histone ATAC", x = "Genomic feature (%)", y = NULL)
}

# S1i (Mo13 修复!): 16 单文库 pCRE/gCRE/dCRE 稳定性 (左) + 零重叠 Top 10 代表性活跃/Polycomb 窗口 (右)
rs_16 <- copy(cs_obj$rep_summary)
rs_16[, s_lbl := factor(paste0(ifelse(genotype == "A056", "2x ", "4x "),
                               fcase(assay == "ATAC", "ATAC ", assay == "H3K4me3", "K4 ", assay == "H3K27ac", "27ac ", default = "27me "),
                               replicate),
                        levels = rev(unique(paste0(ifelse(genotype == "A056", "2x ", "4x "),
                               fcase(assay == "ATAC", "ATAC ", assay == "H3K4me3", "K4 ", assay == "H3K27ac", "27ac ", default = "27me "), replicate))))]
rs_16m <- melt(rs_16, id.vars = "s_lbl", measure.vars = c("promoter_3kb_pct", "genic_pct", "distal_pct"),
               variable.name = "reg", value.name = "pct")
rs_16m[, reg := factor(reg, levels = c("promoter_3kb_pct", "genic_pct", "distal_pct"))]

mk_s1i_left <- function(bpt = 5.4) {
  ggplot(rs_16m, aes(x = pct, y = s_lbl, fill = reg)) +
    geom_col(width = 0.66, colour = "white", linewidth = 0.14) +
    scale_fill_manual(values = c("distal_pct" = COL_DIST_HR, "genic_pct" = COL_GENIC_HR, "promoter_3kb_pct" = COL_PROM_HR),
                      breaks = c("distal_pct", "genic_pct", "promoter_3kb_pct"),
                      labels = c("Distal", "Genic", "Prom"), name = NULL) +
    scale_x_continuous(limits = c(0, 100.3), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "top", legend.key.size = unit(1.6, "mm"),
          legend.margin = margin(b = -0.6, unit = "mm"),
          axis.text.y = element_text(size = 5.2, face = "bold")) +
    labs(title = "Per-replicate stability (16 libs)", x = "Peak class (%)", y = NULL)
}

c10 <- copy(dat$locus$cand_top10)
c10[, win_lbl := sprintf("%s: %.2f-%.2f Mb", sub("^A157_chr", "Chr", chr), win_start / 1e6, win_end / 1e6)]
stopifnot(uniqueN(c10$win_lbl) == 10L)
c10[, win_lbl := factor(win_lbl, levels = rev(win_lbl))]

mk_s1i_right <- function(bpt = 5.4, dot_rng = c(1.4, 3.0), top_pad = 0.9) {
  ggplot(c10, aes(x = score / 1000, y = win_lbl)) +
    geom_segment(aes(x = 0, xend = score / 1000, yend = win_lbl), colour = "#71717A", linewidth = 0.40) +
    geom_point(aes(size = n_act + n_atac, fill = me_width / 1000), shape = 21, colour = COL_RING, stroke = 0.26) +
    scale_fill_gradientn(colours = EXPR_COLS_LEAN, name = "K27me(kb)") +
    scale_size_continuous(range = dot_rng, name = "CREs") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.14))) +
    theme_lean(bpt) +
    theme(plot.title = element_text(size = bpt + 0.3, face = "bold", hjust = 0.5, margin = margin(b = 3.8, unit = "mm")),
          legend.position = "right", legend.key.height = unit(2.0, "mm"),
          legend.margin = margin(l = -0.3, unit = "mm"),
          axis.text.y = element_text(size = 5.2, face = "bold"),
          plot.margin = margin(top_pad, 0.8, 0.8, 0.8, "mm")) +
    labs(title = "Top 10 distinct 70-kb loci", x = "Multi-omics score (x10^3)", y = NULL)
}
p_s1i <- (mk_s1i_left(5.4) | mk_s1i_right(5.4, c(1.4, 2.9))) + plot_layout(widths = c(0.96, 1.12)) + PW_ZERO

panels_s1 <- list(
  list(panel = "a", plot = mk_s1a(5.4, 0.8),          x =   2.0, y_top =   2.8, w =  88.0, h = 49.0),
  list(panel = "b", plot = mk_s1b(5.4, 5.4),          x =  92.0, y_top =   2.8, w =  42.0, h = 49.0),
  list(panel = "c", plot = mk_s1c(5.4, 5.4, FALSE),   x = 136.0, y_top =   2.8, w =  45.0, h = 49.0),

  list(panel = "d", plot = p_s1d,                     x =   2.0, y_top =  53.8, w = 128.0, h = 41.0),
  list(panel = "e", plot = mk_s1e(5.4, 2.2, 2.0),     x = 132.0, y_top =  53.8, w =  49.0, h = 41.0),

  list(panel = "f", plot = mk_s1f(5.4),               x =   2.0, y_top =  96.8, w =  56.0, h = 45.0),
  list(panel = "g", plot = p_s1g,                     x =  60.0, y_top =  96.8, w = 121.0, h = 45.0),

  list(panel = "h", plot = mk_s1h(5.4),               x =   2.0, y_top = 143.8, w =  78.0, h = 101.2),
  list(panel = "i", plot = p_s1i,                     x =  82.0, y_top = 143.8, w =  99.0, h = 101.2)
)

coord_s1 <- assemble_clean_page(
  panels         = panels_s1,
  out_dir        = DIR_PLOT1,
  composite_stem = "FigS1_assembled",
  main_plot_stem = file.path(DIR_PLOT1, "FigS1_多组学测序质控与重复相关性附图"),
  fig_tag        = "FigS1",
  page_w         = 183,
  page_h         = 247
)
fwrite(coord_s1, file.path(DIR_PLOT1, "AI_layout_coordinates_FigS1.tsv"), sep = "\t")

# Track 2: 导出 Fig. S1 自然比例独立单图库
save_s1(mk_s1a(6.3, 0.8),  "FigS1a_30lib_raw_vs_valid_yield", 142, 74)
save_s1(mk_s1b(6.4, 0.8),  "FigS1b_PCR_duplication_rate", 78, 66)
save_s1(mk_s1c(6.4, 0.8, TRUE), "FigS1c_30lib_DNA_SNP_fingerprint", 82, 68)
save_s1(p_s1d,             "FigS1d_replicate_CPM_density_scatters", 172, 62)
save_s1(mk_s1e(6.4),       "FigS1e_4stage_peak_QC_funnel", 82, 66)
save_s1(mk_s1f(6.4),       "FigS1f_promoter_Jaccard_2k_vs_3k", 84, 66)
save_s1(p_s1g,             "FigS1g_expression_stratified_TSS_profiles", 172, 66)
save_s1(mk_s1h(6.3),       "FigS1h_stringent_IgG4_vs_histone_ATAC", 104, 82)
save_s1(p_s1i,             "FigS1i_replicate_CRE_and_top10_distinct_loci", 176, 86)

# 生成 40 道青色水平参考线终检图与独立单图巡检拼表
run_lean_visual_qa(
  composite_pngs = c(file.path(DIR_PLOT1, "Fig1_assembled.png"), file.path(DIR_PLOT1, "FigS1_assembled.png")),
  standalone_dir = DIR_SA_F1_G,
  scratch_dir    = SCRATCH_QA
)
run_lean_visual_qa(
  composite_pngs = character(0),
  standalone_dir = DIR_SA_S1_G,
  scratch_dir    = SCRATCH_QA
)

cat("==== [DONE] Fig. 1 + Fig. S1 原稿风格重绘与青线终检图生成完毕! ====\n")
