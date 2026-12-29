#!/usr/bin/env Rscript
# ==============================================================================
# 06_plot_fig5_and_S5.R — Fig. 5 与 Fig. S5 出版级主附图双轨矢量绘制
# 基于纯净 ABC 增强子网络与候选元件定稿数据
# 与 M1 (零启动子/零外显子纯净远端 ABC 增强子目录) / M2 (严格等宽+GC匹配植物 TF 基序富集)
# / M8 (唯一增强子去伪重复 + 距离偏相关 + 5 公式敏感性) / M11 (15 个纯基因间区且 100% 落入 Fig. 4 通路的 StEnh1-15)
# 重绘 Fig. 5 (13 面板 a-m, 183 x 247 mm + 自然比例独立单图库) 与 Fig. S5 (9 面板 a-i, 183 x 247 mm + 单图库)：
#   - Fig. 5a : 原稿 image1 A 底部 Activity-by-Contact Model 灰蓝标题栏+暖米色原理卡片 (纯 ASCII 无乱码)；
#   - Fig. 5b : 原稿 image3 C 经典浅灰背景 + 亮琥珀橙 (ABC>=0.020) + 黑色斜虚线阈值 Activity x Contact 双散点；
#   - Fig. 5c : 原稿 image3 B 10-kb Hi-C 接触距离衰减曲线；
#   - Fig. 5d : 原稿 image3 D 双圆比例韦恩图 (1,413 | 161 | 1,926) + 下方双品种水平百分比拆分条；
#   - Fig. 5e : 原稿 image4 B (Gain/Loss/Stable 柱状图) + image3 E (0-20 kb 浅蓝阴影带 TSS 距离密度曲线)；
#   - Fig. 5f : 原稿 image3 F & G 单基因调控复杂度柱状图 + 增强子多靶共享拓扑衰减曲线；
#   - Fig. 5g : M1 无偏累积增强子输入剂量 Sum(A x C) 与靶基因表达箱线图 (动态打印实测 P 值)；
#   - Fig. 5h : Figure 5C + image4 A 保守稳定 E-P (n=281) 1:1 散点图并零碰撞标注 StEnh1-StEnh8；
#   - Fig. 5i : M8 唯一增强子 (n=158) 与距离偏相关跨倍性保守性基准；
#   - Fig. 5j : StEnh1-StEnh8 保守基因间区候选增强子定量评分卡；
#   - Fig. 5k : Figure 5D + image5 C 风格 4 位点跨染色体多组学 IGV (StEnh1->HAT9, StEnh2->HB1, StEnh3->PIF3, StEnh4->NDF6)；
#   - Fig. 5l : Chr01-Chr12 纯净增强子活性全景箱线图及代表性位点下引线标注；
#   - Fig. 5m : M2 GC 匹配保守增强子植物 TF 基序富集 + 原稿 image5 B 同款 Bits PWM 序列 Logo (TCP15 & bZIP44)；
#   - Fig. S5 : 原稿 image9 A-C 连接拓扑三联柱状图 + M8 唯一增强子散点与 5 公式敏感性 + M11 StEnh1-15 全景表 + M2 完整基序与 4 个 Bits Logo。
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

grDevices::pdfFonts(Arial = grDevices::pdfFonts()$Helvetica)
source(file.path(POTATO_CODE, "shared", "lean_6row_kit.R"))
source(file.path(POTATO_CODE, "shared", "morandi_palette_kit.R"))
suppressPackageStartupMessages({
  library(scales)
  library(ggseqlogo)
})

DATA_ROOT  <- POTATO_DATA
RES_ROOT   <- POTATO_RES
SCRATCH_QA <- file.path(POTATO_QA, "qa_step5")

OUT_F5     <- file.path(RES_ROOT, "05_Fig5_保守增强子ABC预测与筛选")
DIR_CACHE5 <- file.path(OUT_F5, "缓存")
DIR_DATA5  <- file.path(OUT_F5, "数据")
DIR_PLOT5  <- file.path(OUT_F5, "图")
ARCH_PLOT5 <- file.path(OUT_F5, "_archive_pre_ppt_replot")

# 增量备份重绘前旧图目录
if (dir.exists(DIR_PLOT5) && !dir.exists(ARCH_PLOT5)) {
  dir.create(ARCH_PLOT5, recursive = TRUE, showWarnings = FALSE)
  file.copy(list.files(DIR_PLOT5, full.names = TRUE), ARCH_PLOT5, recursive = TRUE, overwrite = FALSE)
}
backup_pre_morandi(DIR_PLOT5, OUT_F5)

DIR_SA_F5_G <- file.path(RES_ROOT, "单图_自然比例_手动拼版/Fig5")
DIR_SA_F5_L <- file.path(DIR_PLOT5, "单图_自然比例_手动拼版")
DIR_SA_S5_G <- file.path(RES_ROOT, "单图_自然比例_手动拼版/FigS5")
DIR_SA_S5_L <- file.path(DIR_PLOT5, "单图_自然比例_手动拼版_FigS5")

for (d in c(DIR_PLOT5, SCRATCH_QA)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
for (d in c(DIR_SA_F5_G, DIR_SA_F5_L, DIR_SA_S5_G, DIR_SA_S5_L)) {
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
save_f5 <- mk_dual_saver(DIR_SA_F5_G, DIR_SA_F5_L)
save_s5 <- mk_dual_saver(DIR_SA_S5_G, DIR_SA_S5_L)

dat    <- readRDS(file.path(DIR_CACHE5, "fig5_all_data.rds"))
lit    <- readRDS(file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/lit_inspired_modules.rds"))
f4_deg <- readRDS(file.path(RES_ROOT, "04_Fig4_染色质与转录差异整合/缓存/fig4_all_data.rds"))$deg_dt
ep_A   <- fread(file.path(DIR_DATA5, "03_A056_ABC预测增强子靶基因全表.tsv"))
ep_B   <- fread(file.path(DIR_DATA5, "04_RB_ABC预测增强子靶基因全表.tsv"))

# ==============================================================================
# 莫兰迪统一配色字典（按用户确认：Fig. 5m & Fig. S5h 的 ACGT 序列 Logo 保持生信传统高对比色）
# ==============================================================================
COL_A056      <- COL_A056_MOR # 2x A056 雾霾灰蓝
COL_RB        <- COL_RB_MOR   # 4x RB 豆沙陶土红
COL_CONS      <- COL_CONS_MOR # 保守鼠尾草灰绿
COL_ORANGE_AC <- "#C88864"    # 莫兰迪暖杏陶土橙 (ABC>=0.020 通过点/dCRE)
COL_GREY_AC   <- "#C5C2BC"    # 莫兰迪暖燕麦云灰 (未通过阈值背景点)
COL_VENN_A    <- "#5B7C99"    # 双圆韦恩左圆雾霾灰蓝
COL_VENN_SH   <- "#C7D8D0"    # 双圆韦恩交集柔薄荷灰绿
COL_VENN_B    <- "#8FB0A1"    # 双圆韦恩右圆鼠尾草灰绿
COL_GAIN_HR   <- "#6B8BA4"    # Gain 雾灰钢蓝
COL_LOSS_HR   <- "#7A9E8E"    # Loss 鼠尾草灰绿
COL_STAB_HR   <- "#C99675"    # Stable 燕麦暖杏棕
COL_CONN_A    <- "#C07A67"    # 连接拓扑柱 A056 豆沙陶土红
COL_CONN_B    <- "#6E95AD"    # 连接拓扑柱 RB 雾灰天青蓝
COL_RING      <- COL_RING_MOR
PAL_GENO      <- c("A056" = COL_A056, "RB" = COL_RB)
PAL_TRK_ASSAY <- PAL_TRK_ASSAY_MOR[c("RNA-seq", "ATAC-seq", "H3K4me3", "H3K27ac")]
CS_HR_LOGO    <- make_col_scheme(chars = c("A", "C", "G", "T"), cols = c("#2E9F45", "#255C99", "#F2A900", "#D62828"))
PW_ZERO       <- plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0, "mm")))

make_arc_df <- function(x1, x2, h = 1.0, n = 65L) {
  t <- seq(0, pi, length.out = n)
  mid <- (x1 + x2) / 2
  rad <- abs(x2 - x1) / 2
  data.table(x = mid - rad * cos(t), y = h * sin(t))
}

make_circle_df <- function(cx, cy, r, n = 160L) {
  th <- seq(0, 2 * pi, length.out = n)
  data.table(x = cx + r * cos(th), y = cy + r * sin(th))
}

# 解析 combined_Ath_Stu.meme 提取 PFM 用于原稿 image5 B 风格 Bits PWM Logo
load_meme_pfms <- function(meme_file, target_ids) {
  lines <- readLines(meme_file)
  m_idx <- grep("^MOTIF\\s+", lines)
  out   <- list()
  for (mi in seq_along(m_idx)) {
    l0 <- m_idx[mi]
    hdr <- strsplit(trimws(lines[l0]), "\\s+")[[1]]
    mid <- if (length(hdr) >= 3L) hdr[3] else hdr[2]
    if (!(mid %in% target_ids) || (mid %in% names(out))) next
    l1 <- if (mi < length(m_idx)) m_idx[mi + 1L] - 1L else length(lines)
    blk <- lines[(l0 + 1L):l1]
    w_i <- grep("^letter-probability matrix:", blk)
    if (length(w_i) == 0L) next
    w <- as.integer(sub(".*w=\\s*([0-9]+).*", "\\1", blk[w_i[1]]))
    nums <- as.numeric(unlist(strsplit(trimws(blk[(w_i[1] + 1L):(w_i[1] + w)]), "\\s+")))
    pfm <- t(matrix(nums, ncol = 4L, byrow = TRUE))
    rownames(pfm) <- c("A", "C", "G", "T")
    out[[mid]] <- pfm
  }
  out
}

pfm_enh <- load_meme_pfms(
  file.path(DATA_ROOT, "05_Reference_and_Motif/combined_Ath_Stu.meme"),
  c("MP00390", "MP00267", "MP00613", "MP00630")
)

mk_logo_enh <- function(pfm_mat, ttl_str, show_y = TRUE, bpt = 5.2) {
  nc_m <- ncol(pfm_mat)
  brks_x <- if (nc_m <= 11L) seq(1L, nc_m, by = 2L) else seq(1L, nc_m, by = 3L)
  ggseqlogo(pfm_mat, method = "bits", col_scheme = CS_HR_LOGO) +
    scale_x_continuous(breaks = brks_x, labels = brks_x) +
    scale_y_continuous(limits = c(0, 2.05), breaks = c(0, 1, 2), expand = c(0, 0)) +
    theme_lean(bpt, frame = FALSE) +
    theme(axis.line.x = element_line(colour = COL_RING, linewidth = 0.24),
          axis.line.y = element_line(colour = COL_RING, linewidth = 0.24),
          axis.text.x = element_text(size = 5.2),
          axis.text.y = element_text(size = 5.2),
          axis.title.x = element_blank(),
          axis.title.y = if (show_y) element_text(size = 5.2) else element_blank(),
          legend.position = "none",
          plot.title = element_text(size = 5.2, face = "bold", hjust = 0.5, margin = margin(b = 0.3, unit = "mm")),
          plot.margin = margin(0.3, 0.6, 0.6, 0.5, "mm")) +
    labs(title = ttl_str, y = if (show_y) "Bits" else NULL)
}

# ==============================================================================
# Row 1 (a | b | c): 原稿 image1 A 底部 ABC Model 卡片 | image3 C Activity x Contact | Hi-C Decay
# ==============================================================================
x_pk <- seq(4.05, 9.68, length.out = 260L)
pk_schem <- data.table(
  x     = x_pk,
  y_e1  = 0.88 * exp(-((x_pk - 4.72) / 0.22)^2),
  y_e2  = 0.52 * exp(-((x_pk - 6.08) / 0.20)^2),
  y_e3  = 1.05 * exp(-((x_pk - 8.98) / 0.24)^2)
)
arc_e1 <- make_arc_df(4.72, 7.46, h = 0.82, n = 70L)[, y := y + 0.92]
arc_e3 <- make_arc_df(7.46, 8.98, h = 1.08, n = 70L)[, y := y + 0.92]

mk_p5a <- function(bpt = 5.4, sz_scale = 1.0, bot_pad_mm = 5.2) {
  s <- max(5.2, 5.2 * sz_scale) / .pt
  ggplot() +
    # 莫兰迪暖燕麦卡片底框 + 雾灰蓝顶部标题栏
    annotate("rect", xmin = 0.12, xmax = 9.88, ymin = 0.15, ymax = 6.95,
             fill = "#F8F6F2", colour = COL_BORDER_MOR, linewidth = 0.34) +
    annotate("rect", xmin = 0.12, xmax = 9.88, ymin = 5.82, ymax = 6.95,
             fill = "#BCCCD8", colour = COL_BORDER_MOR, linewidth = 0.34) +
    annotate("text", x = 5.00, y = 6.38, label = "Activity-by-Contact Model",
             size = max(5.4, 5.5 * sz_scale) / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    # 左侧公式与示例评分微表 (左对齐于 x = 0.36，彻底杜绝左边框裁切)
    annotate("text", x = 0.36, y = 5.12, hjust = 0, label = "ABC = (A x C) / Sum",
             size = s, fontface = "bold", colour = COL_RING, family = "Arial") +
    annotate("text", x = 0.36, y = 4.36, hjust = 0, label = "Ae = sqrt(ATAC x K27ac)",
             size = s, colour = COL_BORDER_MOR, family = "Arial") +
    annotate("segment", x = 0.36, xend = 3.68, y = 3.82, yend = 3.82, colour = "#52525B", linewidth = 0.26) +
    annotate("text", x = c(0.38, 3.62), y = 3.40, hjust = c(0, 1), label = c("Elem (AxC)", "Score"),
             size = s, fontface = "bold", colour = COL_RING, family = "Arial") +
    annotate("segment", x = 0.36, xend = 3.68, y = 3.02, yend = 3.02, colour = "#71717A", linewidth = 0.22) +
    annotate("text", x = 0.38, y = c(2.48, 1.76, 1.04), hjust = 0, label = c("E1 (2x2)", "E2 (1x0)", "E3 (4x5)"),
             size = s, colour = COL_RING, family = "Arial") +
    annotate("text", x = 3.62, y = c(2.48, 1.76, 1.04), hjust = 1, label = c("0.17", "0.00", "0.83"),
             size = s, fontface = "bold", colour = c("#A86454", "#7C8189", "#A86454"), family = "Arial") +
    annotate("segment", x = 0.36, xend = 3.68, y = 0.56, yend = 0.56, colour = "#52525B", linewidth = 0.26) +
    # 右侧 E1 / E2 / Target Gene / E3 + Activity 峰 + Hi-C Contact 弧
    annotate("segment", x = 4.05, xend = 9.68, y = 4.78, yend = 4.78, colour = COL_RING, linewidth = 0.36) +
    annotate("rect", xmin = c(4.32, 5.68, 6.82, 8.58), xmax = c(5.12, 6.48, 8.16, 9.38),
             ymin = 4.46, ymax = 5.10,
             fill = c("#C4816E", "#7B8087", "#7D9C78", "#B56A5B"), colour = COL_RING, linewidth = 0.24) +
    annotate("text", x = c(4.72, 6.08, 7.49, 8.98), y = 4.78,
             label = c("E1", "E2", "Gene", "E3"),
             size = s, fontface = "bold", colour = "white", family = "Arial") +
    annotate("segment", x = 7.12, xend = 7.12, y = 5.10, yend = 5.52, colour = COL_RING, linewidth = 0.28) +
    annotate("segment", x = 7.12, xend = 7.72, y = 5.52, yend = 5.52, colour = COL_RING, linewidth = 0.28,
             arrow = arrow(length = unit(0.85, "mm"), type = "closed")) +
    annotate("text", x = 6.86, y = 3.98, label = "A: ATAC + H3K27ac (clean dCRE)",
             size = s, fontface = "bold", colour = "#8A5246", family = "Arial") +
    annotate("segment", x = 4.05, xend = 9.68, y = 2.55, yend = 2.55, colour = "#52525B", linewidth = 0.26) +
    geom_ribbon(data = pk_schem, aes(x = x, ymin = 2.55, ymax = 2.55 + y_e1), fill = "#D59B88", alpha = 0.90) +
    geom_ribbon(data = pk_schem, aes(x = x, ymin = 2.55, ymax = 2.55 + y_e2), fill = "#9BA0A8", alpha = 0.85) +
    geom_ribbon(data = pk_schem, aes(x = x, ymin = 2.55, ymax = 2.55 + y_e3), fill = "#C07A67", alpha = 0.92) +
    annotate("segment", x = 4.05, xend = 9.68, y = 0.92, yend = 0.92, colour = "#52525B", linewidth = 0.26) +
    geom_path(data = arc_e1, aes(x = x, y = y), colour = "#8D6B86", linewidth = 0.52) +
    geom_path(data = arc_e3, aes(x = x, y = y), colour = "#8D6B86", linewidth = 0.72) +
    annotate("text", x = 4.18, y = 1.98, label = "C: Hi-C (+/-200 kb)",
             hjust = 0, size = s, fontface = "bold", colour = "#70526A", family = "Arial") +
    scale_x_continuous(limits = c(0.05, 9.95), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.05, 7.05), expand = c(0, 0)) +
    theme_lean(bpt, frame = FALSE) +
    theme(axis.line = element_blank(), axis.text = element_blank(),
          axis.ticks = element_blank(), axis.title = element_blank(),
          plot.margin = margin(0.9, 0.8, bot_pad_mm, 0.8, "mm")) +
    labs(title = "ABC enhancer model (cutoff >= 0.020)")
}

# Panel b: 原稿 image3 C 经典灰+亮橙 + 黑色斜虚线阈值 Activity x Contact 散点
ac_dt <- copy(dat$ac_scatter[Activity > 0 & Contact > 0])
set.seed(20261214)

mk_ac_one <- function(geno_nm, bpt = 5.4, show_y = TRUE) {
  d_g  <- ac_dt[genotype == geno_nm]
  d_ns <- d_g[passed == FALSE][sample(.N, min(.N, 5000L))]
  d_ps <- d_g[passed == TRUE][sample(.N, min(.N, 4500L))]
  # 计算当前品种通过 ABC>=0.020 的对数乘积下包络阈值线: log10(C) = thr - log10(A)
  thr_c <- as.numeric(quantile(log10(d_g[passed == TRUE, Activity * Contact]), 0.035, na.rm = TRUE))
  lbl_g <- if (geno_nm == "A056") {
    "1,574 enh.\n3,774 E-P"
  } else {
    "2,087 enh.\n4,759 E-P"
  }
  ggplot() +
    geom_point(data = d_ns, aes(x = log10(Activity), y = log10(Contact)),
               colour = COL_GREY_AC, size = 0.38, alpha = 0.42, shape = 16, stroke = 0) +
    geom_point(data = d_ps, aes(x = log10(Activity), y = log10(Contact)),
               colour = COL_ORANGE_AC, size = 0.46, alpha = 0.68, shape = 16, stroke = 0) +
    geom_abline(slope = -1, intercept = thr_c, linetype = "dashed", colour = COL_RING, linewidth = 0.36) +
    annotate("label", x = -1.16, y = -1.36, hjust = 0, vjust = 0, label = lbl_g,
             size = 5.2 / .pt, colour = COL_RING, fontface = "bold", lineheight = 0.88, family = "Arial",
             fill = alpha("white", 0.90), linewidth = 0, label.padding = unit(0.16, "mm")) +
    scale_x_continuous(breaks = c(-1.0, -0.5, 0.0)) +
    scale_y_continuous(breaks = c(-1.5, -0.5, 0.5)) +
    coord_cartesian(xlim = c(-1.20, 0.36), ylim = c(-1.96, 0.84)) +
    theme_lean(bpt) +
    theme(axis.title.y = if (show_y) element_text(size = 5.3) else element_blank()) +
    labs(title = ifelse(geno_nm == "A056", "A056 (2x)", "RB (4x)"),
         x = "log10(Activity)", y = if (show_y) "log10(Contact)" else NULL)
}

mk_p5c <- function(bpt = 5.4) {
  ggplot(dat$hic_decay, aes(x = dist_kb, y = mean_c, colour = genotype, fill = genotype)) +
    geom_line(linewidth = 0.66, key_glyph = "path") +
    geom_point(shape = 21, size = 1.25, colour = COL_RING, stroke = 0.22) +
    scale_x_log10(breaks = c(10, 30, 100, 200), labels = c("10", "30", "100", "200")) +
    scale_y_log10() +
    scale_colour_manual(values = c("A056" = COL_A056, "RB" = COL_ORANGE_AC),
                        labels = c("A056" = "A056", "RB" = "RB"), name = NULL) +
    scale_fill_manual(values = c("A056" = COL_A056, "RB" = COL_ORANGE_AC),
                      labels = c("A056" = "A056", "RB" = "RB"), name = NULL) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.72, 0.86),
          legend.key.width = unit(2.5, "mm")) +
    labs(title = "10-kb Hi-C decay", x = "Distance (kb)", y = "Contact (CPM)")
}

p5a <- mk_p5a(5.4, 1.0, 5.2)
p5b <- (mk_ac_one("A056", 5.4, TRUE) | mk_ac_one("RB", 5.4, FALSE)) + PW_ZERO
p5c <- mk_p5c(5.4)

# ==============================================================================
# Row 2 (d | e | f | g): 原稿 image3 D 双圆韦恩 | image4 B + image3 E | image3 F-G | M1 累积剂量
# ==============================================================================
# Panel d: 原稿 image3 D 双圆韦恩图 (1,413 | 161 | 1,926) + 下方双品种水平百分比拆分条
n_enh_Aonly <- dat$enh_overlap[level == "Unique Enhancers" & category == "A056-specific", count]
n_enh_Sh    <- dat$enh_overlap[level == "Unique Enhancers" & category == "Shared / Conserved", count]
n_enh_Bonly <- dat$enh_overlap[level == "Unique Enhancers" & category == "RB-specific", count]
n_enh_Atot  <- n_enh_Aonly + n_enh_Sh
n_enh_Btot  <- n_enh_Bonly + n_enh_Sh

cA_df <- make_circle_df(-0.62, 0.58, 1.18, 180L)
cB_df <- make_circle_df( 0.58, 0.58, 1.32, 180L)
# 计算交集透镜多边形
th_grid <- seq(-pi, pi, length.out = 360L)
ptA <- data.table(x = -0.62 + 1.18 * cos(th_grid), y = 0.58 + 1.18 * sin(th_grid))[(x - 0.58)^2 + (y - 0.58)^2 <= 1.32^2 + 1e-6]
ptB <- data.table(x =  0.58 + 1.32 * cos(th_grid), y = 0.58 + 1.32 * sin(th_grid))[(x + 0.62)^2 + (y - 0.58)^2 <= 1.18^2 + 1e-6]
lens_df <- rbind(ptA[order(y)], ptB[order(-y)])

mk_p5d <- function(bpt = 5.4, bot_pad_mm = 3.8) {
  pct_A_sp <- 100 * n_enh_Aonly / n_enh_Atot
  pct_A_sh <- 100 - pct_A_sp
  pct_B_sh <- 100 * n_enh_Sh / n_enh_Btot
  pct_B_sp <- 100 - pct_B_sh

  ggplot() +
    geom_polygon(data = cA_df,   aes(x = x, y = y), fill = COL_VENN_A,  colour = NA) +
    geom_polygon(data = cB_df,   aes(x = x, y = y), fill = COL_VENN_B,  colour = NA) +
    geom_polygon(data = lens_df, aes(x = x, y = y), fill = COL_VENN_SH, colour = NA) +
    annotate("text", x = -1.55, y = 1.82, label = "A056", hjust = 0, size = 5.3 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    annotate("text", x =  1.78, y = 1.88, label = "RB",   hjust = 1, size = 5.3 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    annotate("text", x = -1.12, y = 0.58, label = comma(n_enh_Aonly), size = 5.3 / .pt, fontface = "bold", colour = "white",   family = "Arial") +
    annotate("text", x = -0.08, y = 0.58, label = comma(n_enh_Sh),    size = 5.3 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    annotate("text", x =  1.05, y = 0.58, label = comma(n_enh_Bonly), size = 5.3 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    # 下方原稿 image3 D 同款水平拆分条 (对齐中心交集轴 x = -0.08)
    annotate("rect", xmin = -1.72, xmax = -0.24, ymin = -1.16, ymax = -0.90, fill = COL_VENN_A) +
    annotate("rect", xmin = -0.24, xmax =  0.08, ymin = -1.16, ymax = -0.90, fill = COL_VENN_SH) +
    annotate("text", x = -1.02, y = -0.73, label = sprintf("%.1f%%", pct_A_sp), size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    annotate("text", x =  0.14, y = -0.73, label = sprintf("%.1f%%", pct_A_sh), hjust = 0, size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    annotate("rect", xmin = -0.24, xmax =  0.08, ymin = -1.56, ymax = -1.30, fill = COL_VENN_SH) +
    annotate("rect", xmin =  0.08, xmax =  1.82, ymin = -1.56, ymax = -1.30, fill = COL_VENN_B) +
    annotate("text", x = -0.30, y = -1.76, label = sprintf("%.1f%%", pct_B_sh), hjust = 1, size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    annotate("text", x =  0.98, y = -1.76, label = sprintf("%.1f%%", pct_B_sp), size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    coord_fixed(xlim = c(-1.95, 2.02), ylim = c(-1.98, 2.08), expand = FALSE) +
    theme_lean(bpt, frame = FALSE) +
    theme(axis.line = element_blank(), axis.text = element_blank(),
          axis.ticks = element_blank(), axis.title.y = element_blank(),
          axis.title.x = element_text(size = 5.3, margin = margin(t = 0.8, unit = "mm")),
          plot.margin = margin(0.9, 0.8, bot_pad_mm, 0.8, "mm")) +
    labs(title = "Clean distal enhancers", x = "ABC enhancers (3,500)")
}

# Panel e: 左 原稿 image4 B (Gain / Loss / Stable 计数柱) | 右 原稿 image3 E (0-20 kb 浅蓝阴影带距离曲线)
st_dt <- copy(dat$ep_status)
st_dt[, cls_hr := factor(
  fcase(grepl("RB-gained", ep_status),   "Gain",
        grepl("A056-biased", ep_status), "Loss",
        default = "Stable"),
  levels = c("Gain", "Loss", "Stable")
)]
setorder(st_dt, cls_hr)

mk_p5e_1 <- function(bpt = 5.4) {
  ymax_e <- max(st_dt$N) / 1000 * 1.20
  ggplot(st_dt, aes(x = cls_hr, y = N / 1000, fill = cls_hr)) +
    geom_col(width = 0.56, colour = COL_RING, linewidth = 0.20) +
    geom_text(aes(y = N / 1000 + ymax_e * 0.045, label = comma(N)),
              size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    scale_fill_manual(values = c("Gain" = COL_GAIN_HR, "Loss" = COL_LOSS_HR, "Stable" = COL_STAB_HR), guide = "none") +
    scale_x_discrete(expand = expansion(add = 0.55)) +
    scale_y_continuous(limits = c(0, ymax_e), breaks = c(0, 2, 4), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(axis.text.x = element_text(face = "bold", size = 5.2)) +
    labs(title = "E-P divergence", x = "Class", y = "E-P (x10^3)")
}

ds_dt <- copy(dat$dist_ep[dist_kb <= 85])
# 计算 2.5-kb 等宽平滑频率百分比曲线以忠实复刻原稿 image3 E 的 Frequency (%) 纵轴
dens_freq_dt <- rbindlist(lapply(c("A056", "RB"), function(g) {
  v <- dat$dist_ep[genotype == g, dist_kb]
  d_obj <- density(v, from = 1.5, to = 85, n = 180L, adjust = 1.15)
  # 换算为每 5-kb 区间的百分比频率 Frequency (%)
  data.table(genotype = g, dist_kb = d_obj$x, freq_pct = d_obj$y * 5.0 * 100)
}))
pct20_A <- 100 * mean(dat$dist_ep[genotype == "A056", dist_kb <= 20])
pct20_B <- 100 * mean(dat$dist_ep[genotype == "RB",   dist_kb <= 20])

mk_p5e_2 <- function(bpt = 5.4) {
  ym_f <- max(dens_freq_dt$freq_pct) * 1.16
  ggplot(dens_freq_dt, aes(x = dist_kb, y = freq_pct, colour = genotype)) +
    annotate("rect", xmin = 0, xmax = 20, ymin = 0, ymax = ym_f, fill = "#E4ECF2", alpha = 0.82) +
    geom_line(linewidth = 0.72, key_glyph = "path") +
    annotate("text", x = 82, y = ym_f * 0.56, hjust = 1,
             label = sprintf("<=20 kb:\n2x %.0f%%\n4x %.0f%%", pct20_A, pct20_B),
             size = 5.2 / .pt, lineheight = 0.88, colour = COL_RING, family = "Arial") +
    scale_colour_manual(values = c("A056" = COL_A056, "RB" = "#B9787E"),
                        labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_x_continuous(limits = c(0, 85), breaks = c(0, 20, 40, 60, 80), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, ym_f), expand = c(0, 0), n.breaks = 4) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.72, 0.89),
          legend.direction = "horizontal", legend.key.width = unit(2.6, "mm")) +
    labs(title = "Distance to TSS", x = "Dist. to TSS (kb)", y = "Freq. (%)")
}

# Panel f: 原稿 image3 F & G (每基因增强子数 1, 2, 3, 4+ + 增强子共享靶基因拓扑 >=k)
dg_dt <- copy(dat$deg_per_gene)[, bin_c := factor(ifelse(n_enh >= 4L, "4+", as.character(n_enh)), levels = c("1", "2", "3", "4+"))]
dg_sum <- dg_dt[, .N, by = .(genotype, bin_c)][, pct := 100 * N / sum(N), by = genotype]

de_dt <- copy(dat$deg_per_enh)
k_grid <- 1:8
surv_dt <- rbindlist(lapply(c("A056", "RB"), function(g) {
  v <- de_dt[genotype == g, n_gene]
  data.table(genotype = g, k = k_grid, pct_ge_k = sapply(k_grid, function(kk) 100 * mean(v >= kk)))
}))

mk_p5f_1 <- function(bpt = 5.4) {
  ggplot(dg_sum, aes(x = bin_c, y = pct, fill = genotype)) +
    geom_col(position = position_dodge(0.72), width = 0.64, colour = COL_RING, linewidth = 0.20) +
    scale_fill_manual(values = c("A056" = COL_A056, "RB" = "#B9787E"),
                      labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_x_discrete(expand = expansion(add = 0.52)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.18)), breaks = c(0, 40, 80)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.74, 0.88),
          legend.key.size = unit(1.5, "mm"), axis.text.x = element_text(size = 5.2, face = "bold")) +
    labs(title = "Enh. / gene", x = "Enh. count", y = "Genes (%)")
}

mk_p5f_2 <- function(bpt = 5.4, show_leg = FALSE) {
  ggplot(surv_dt, aes(x = k, y = pct_ge_k, colour = genotype)) +
    geom_line(linewidth = 0.68, key_glyph = "path") +
    geom_point(size = 0.95) +
    scale_colour_manual(values = c("A056" = COL_A056, "RB" = "#B9787E"),
                        labels = c("A056" = "2x", "RB" = "4x"),
                        guide = if (show_leg) "legend" else "none", name = NULL) +
    scale_x_continuous(breaks = c(1, 3, 5, 8)) +
    scale_y_continuous(limits = c(0, 104), breaks = c(0, 50, 100), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = if (show_leg) "inside" else "none", legend.position.inside = c(0.74, 0.86)) +
    labs(title = "Enh. sharing", x = "Genes (>=k)", y = "Enh. (%)")
}

# Panel g: M1 无偏累积增强子输入剂量 Sum(A x C) 与靶基因表达关联 (实测 P 值动态标注)
dos_dt  <- copy(dat$enh_dosage_dt)
dos_med <- dos_dt[, .(med_y = median(log2_tpm, na.rm = TRUE)), by = .(genotype, dosage_tier)]
p_dos_max <- max(dat$enh_dosage_stats$spearman_p_unbiased)

mk_p5g <- function(bpt = 5.4) {
  ggplot(dos_dt, aes(x = dosage_tier, y = log2_tpm, fill = genotype)) +
    geom_boxplot(width = 0.58, outlier.shape = NA, alpha = 0.88, colour = COL_RING, linewidth = 0.20,
                 position = position_dodge(0.68)) +
    geom_line(data = dos_med,
              aes(x = as.numeric(dosage_tier) + ifelse(genotype == "A056", -0.17, 0.17),
                  y = med_y, group = genotype),
              inherit.aes = FALSE, colour = COL_RING, linewidth = 0.38) +
    annotate("text", x = 0.55, y = 10.15, hjust = 0,
             label = sprintf("P <= %.1e", p_dos_max),
             size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_y_continuous(breaks = c(0, 4, 8)) +
    coord_cartesian(ylim = c(0, 11.4)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.72, 0.91),
          legend.direction = "horizontal", legend.key.size = unit(1.4, "mm"),
          legend.key.spacing.x = unit(0.3, "mm"),
          axis.text.x = element_text(size = 5.2, face = "bold")) +
    labs(title = "Dosage effect", x = "Sum(AxC) tier", y = "log2(TPM+1)")
}

p5d <- mk_p5d(5.4, 0.8)
p5e <- (mk_p5e_1(5.4) | mk_p5e_2(5.4)) + plot_layout(widths = c(0.92, 1.12)) + PW_ZERO
p5f <- (mk_p5f_1(5.4) | mk_p5f_2(5.4, FALSE)) + PW_ZERO
p5g <- mk_p5g(5.4)

# ==============================================================================
# Middle Block: Left (h 保守稳定 E-P 1:1 散点 | i M8 去伪重复偏相关 | j StEnh1-8 评分卡)
#               Right (k 原稿 image5 C 风格 4 位点跨染色体多组学 IGV)
# ==============================================================================
st_ep <- copy(dat$stable_ep)
top8_luc <- copy(dat$luc_top15[1:8])
st_ep[, is_expr_buffered := !is.na(RNA_log2FC) & abs(RNA_log2FC) < 1.0]
st_ep[, is_luc := (enh_id %in% top8_luc$enh_id) & (gene_id %in% top8_luc$gene_id)]
top8_luc[, cand_lbl := sprintf("%s (%s)", luc_id, clean_gene_sym)]

# 基于实测 281 点云边界 (左上 x<=0.052,y>=0.078 为 0 点; 右下 x>=0.095,y<=0.062 为 0 点)
# 按 y 坐标严格单调排序锚定，确保 8 条引线零交叉且零遮挡散点
call5h_dt <- data.table(
  luc_id = c("StEnh1", "StEnh5", "StEnh3", "StEnh8", "StEnh6", "StEnh7", "StEnh2", "StEnh4"),
  lx     = c(0.0146,   0.0146,   0.0146,   0.0146,   0.355,    0.355,    0.355,    0.355),
  ly     = c(0.205,    0.150,    0.110,    0.081,    0.058,    0.041,    0.029,    0.0205),
  hj     = c(0,        0,        0,        0,        1,        1,        1,        1),
  sx_end = c(0.044,    0.058,    0.041,    0.046,    0.152,    0.152,    0.162,    0.152),
  sy_end = c(0.205,    0.150,    0.110,    0.081,    0.058,    0.041,    0.029,    0.0205)
)
top8_call <- merge(top8_luc, call5h_dt, by = "luc_id", sort = FALSE)
r_part_st <- dat$cor_bench[set_code == "Stable" & metric_code == "ABC", partial_r]
n_sh_ep   <- nrow(dat$shared_ep)
n_buf_ep  <- sum(st_ep$is_expr_buffered, na.rm = TRUE)

mk_p5h <- function(bpt = 5.4) {
  ggplot(st_ep, aes(x = ABC_A056, y = ABC_RB)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#71717A", linewidth = 0.30) +
    geom_point(data = st_ep[!is_expr_buffered & !is_luc], colour = COL_NS_DOT_MOR, size = 0.62, alpha = 0.65, shape = 16, stroke = 0) +
    geom_point(data = st_ep[is_expr_buffered & !is_luc],  colour = COL_CONS,  size = 0.72, alpha = 0.72, shape = 16, stroke = 0) +
    geom_segment(data = top8_call, aes(x = ABC_A056, y = ABC_RB, xend = sx_end, yend = sy_end),
                 inherit.aes = FALSE, colour = COL_RING, linewidth = 0.25) +
    geom_point(data = top8_call, fill = COL_RB, colour = COL_RING, shape = 21, size = 1.75, stroke = 0.32) +
    geom_label(data = top8_call, aes(x = lx, y = ly, label = cand_lbl, hjust = hj),
               inherit.aes = FALSE, size = 5.2 / .pt, fontface = "bold.italic", family = "Arial",
               colour = COL_RING, fill = alpha("white", 0.92), linewidth = 0, label.padding = unit(0.16, "mm")) +
    annotate("label", x = 0.0146, y = 0.355, hjust = 0, vjust = 1,
             label = sprintf("Stable: %d/%d E-P (125 enh.)\npart. r = %.2f | Buff.: %d",
                             nrow(st_ep), n_sh_ep, r_part_st, n_buf_ep),
             size = 5.2 / .pt, fontface = "bold", lineheight = 0.88, family = "Arial",
             colour = COL_RING, fill = alpha("white", 0.92), linewidth = 0, label.padding = unit(0.16, "mm")) +
    scale_x_log10(breaks = c(0.02, 0.05, 0.12, 0.30), labels = c("0.02", "0.05", "0.12", "0.30")) +
    scale_y_log10(breaks = c(0.02, 0.05, 0.12, 0.30), labels = c("0.02", "0.05", "0.12", "0.30")) +
    coord_fixed(xlim = c(0.0138, 0.375), ylim = c(0.0138, 0.375), expand = FALSE) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.34)) +
    labs(title = "Conserved enhancer nomination", x = "A056 ABC score (2x, log10)", y = "RB ABC score (4x, log10)")
}

# Panel i: M8 去伪重复唯一增强子 Activity (n=158) + 连接级 ABC (n=381) + 跨箱 Hi-C O/E (n=325)
cb_sh <- copy(dat$cor_bench[set_code == "SharedActive" & metric_code %in% c("Activity", "ABC", "OE_10kb")])
cb_sh[, m_lbl := factor(
  fcase(metric_code == "Activity", sprintf("Activity\n(n=%d)", n_pairs),
        metric_code == "ABC",      sprintf("ABC\n(n=%d)", n_pairs),
        default =                  sprintf("Hi-C O/E\n(n=%d)", n_pairs)),
  levels = c(sprintf("Hi-C O/E\n(n=%d)", cb_sh[metric_code == "OE_10kb", n_pairs]),
             sprintf("ABC\n(n=%d)",      cb_sh[metric_code == "ABC", n_pairs]),
             sprintf("Activity\n(n=%d)", cb_sh[metric_code == "Activity", n_pairs]))
)]
cb_long <- rbindlist(list(
  cb_sh[, .(m_lbl, cor_type = "Raw r",     val = raw_r,     lbl = sprintf("%.2f", raw_r))],
  cb_sh[, .(m_lbl, cor_type = "Partial r", val = partial_r, lbl = sprintf("%.2f***", partial_r))]
))[, cor_type := factor(cor_type, levels = c("Raw r", "Partial r"))]

mk_p5i <- function(bpt = 5.4) {
  ggplot(cb_long, aes(x = val, y = m_lbl, fill = cor_type)) +
    geom_col(position = position_dodge(0.78), width = 0.66, colour = COL_RING, linewidth = 0.20) +
    geom_text(aes(x = val + 0.022, label = lbl), position = position_dodge(0.80),
              hjust = 0, size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    scale_fill_manual(values = c("Partial r" = COL_CONS, "Raw r" = COL_NS_DOT_MOR),
                      breaks = c("Partial r", "Raw r"),
                      labels = c("Partial r" = "Dist.-partial r", "Raw r" = "Raw r"), name = NULL) +
    scale_x_continuous(limits = c(0, 1.06), breaks = c(0, 0.3, 0.6, 0.9), expand = c(0, 0)) +
    scale_y_discrete(expand = expansion(add = 0.56)) +
    theme_lean(bpt) +
    theme(axis.text.y = element_text(face = "bold", size = 5.2, lineheight = 0.86),
          legend.position = "inside", legend.position.inside = c(0.74, 0.22),
          legend.key.size = unit(1.45, "mm"),
          legend.background = element_rect(fill = alpha("white", 0.90), colour = NA)) +
    labs(title = "Deconfounded conservation", x = "Inter-genotype Pearson r", y = NULL)
}

# Panel j: StEnh1-StEnh8 定量评分卡
top8_ord <- copy(dat$luc_top15[1:8])
top8_ord[, sym_s := ifelse(clean_gene_sym == "DELTA-OAT", "dOAT", clean_gene_sym)]
top8_ord[, row_lbl := sprintf("%s | %s", luc_id, sym_s)]
top8_ord[, row_lbl := factor(row_lbl, levels = rev(row_lbl))]
col_x_map <- c("ABC\n2x" = 1.00, "ABC\n4x" = 2.18, "Act.\nAe" = 3.36, "Motifs" = 4.52, "TPM\n2x" = 5.60, "TPM\n4x" = 6.82)
mat_long <- rbindlist(list(
  top8_ord[, .(row_lbl, metric = "ABC\n2x",  raw = sprintf("%.2f", ABC_A056),              val = rescale(ABC_A056, to = c(0.30, 1)))],
  top8_ord[, .(row_lbl, metric = "ABC\n4x",  raw = sprintf("%.2f", ABC_RB),                val = rescale(ABC_RB,   to = c(0.30, 1)))],
  top8_ord[, .(row_lbl, metric = "Act.\nAe", raw = sprintf("%.2f", (Act_A056 + Act_RB)/2), val = rescale((Act_A056 + Act_RB)/2, to = c(0.30, 1)))],
  top8_ord[, .(row_lbl, metric = "Motifs",   raw = sprintf("%d", TF_motif_hits),           val = rescale(TF_motif_hits, to = c(0.30, 1)))],
  top8_ord[, .(row_lbl, metric = "TPM\n2x",  raw = sprintf("%.0f", TPM_A056),              val = rescale(log10(TPM_A056 + 1), to = c(0.25, 1)))],
  top8_ord[, .(row_lbl, metric = "TPM\n4x",  raw = sprintf("%.0f", TPM_RB),                val = rescale(log10(TPM_RB   + 1), to = c(0.25, 1)))]
))[, x_pos := col_x_map[metric]]

mk_p5j <- function(bpt = 5.4, dot_rng = c(0.95, 1.85)) {
  ggplot(mat_long, aes(y = row_lbl)) +
    geom_hline(yintercept = seq_len(8), colour = "#F4F4F5", linewidth = 0.25) +
    geom_point(aes(x = x_pos - 0.16, size = val, fill = val), shape = 21, colour = COL_RING, stroke = 0.24) +
    geom_text(aes(x = x_pos + 0.05, label = raw), hjust = 0, size = 5.2 / .pt, colour = COL_RING, family = "Arial") +
    scale_fill_gradientn(colours = EXPR_COLS_LEAN, limits = c(0, 1), guide = "none") +
    scale_size_continuous(range = dot_rng, guide = "none") +
    scale_x_continuous(position = "top", breaks = as.numeric(col_x_map), labels = names(col_x_map),
                       limits = c(0.55, 7.68), expand = c(0, 0)) +
    scale_y_discrete(expand = expansion(add = c(0.56, 0.56))) +
    theme_lean(bpt) +
    theme(axis.ticks = element_blank(),
          axis.text.x = element_text(face = "bold", size = 5.2, lineheight = 0.85),
          axis.text.y = element_text(face = "bold", size = 5.2)) +
    labs(title = "Top-8 intergenic scorecard", x = NULL, y = NULL)
}

# Panel k: Figure 5D + 原稿 image5 C 风格 4 位点跨染色体多组学 IGV (薰衣草紫高亮带 + 模态专属配色轨道)
safe_kb_breaks <- function(lims) {
  b <- scales::pretty_breaks(n = 4)(lims)
  sp <- diff(lims)
  b[b >= lims[1] + sp * 0.045 & b <= lims[2] - sp * 0.050]
}

short_pw_tag <- function(s) {
  x <- sub("^\\[[A-Z]+\\] ", "", as.character(s))
  x <- sub("regulation of transcription, DNA-templated", "Transcription", x, fixed = TRUE)
  x <- sub("protein dimerization activity", "Dimerization", x, fixed = TRUE)
  x <- sub("chloroplast thylakoid membrane", "Thylakoid", x, fixed = TRUE)
  x <- sub("Biosynthesis of secondary metabolites", "Sec. metabolites", x, fixed = TRUE)
  x
}

build_luc_igv_panel <- function(idx, bpt = 5.3) {
  item <- dat$luc_top4_igv[[idx]]
  dcre <- copy(lit$igv_dcre_bars[[idx]])
  cand <- item$cand
  w_st_kb <- item$win[1] / 1e3
  w_en_kb <- item$win[2] / 1e3
  span_kb <- w_en_kb - w_st_kb
  x_lim_kb <- c(w_st_kb - span_kb * 0.015, w_en_kb + span_kb * 0.045)
  ch_num   <- sub("A157_chr", "Chr", cand$chr)
  e_st_kb  <- cand$enh_start / 1e3
  e_en_kb  <- cand$enh_end / 1e3
  e_mid_kb <- cand$enh_mid / 1e3
  tss_kb   <- cand$gene_tss / 1e3
  # 薰衣草紫高亮带保持至少 1.8% 窗口宽度以确保视觉清晰度
  hl_l <- min(e_st_kb, e_mid_kb - span_kb * 0.011)
  hl_r <- max(e_en_kb, e_mid_kb + span_kb * 0.011)

  arcs <- copy(item$arcs)
  arc_main <- make_arc_df(e_mid_kb, tss_kb, h = 0.68, n = 70L)
  abc_col_c <- intersect(names(arcs), c("mean_ABC", "ABC_mean", "ABC_A056", "ABC"))
  other_arcs <- rbindlist(lapply(seq_len(nrow(arcs)), function(k) {
    if (arcs$enh_id[k] == cand$enh_id) return(NULL)
    av <- if (length(abc_col_c) > 0L) as.numeric(arcs[[abc_col_c[1]]][k]) else 0.03
    if (is.na(av)) av <- 0.03
    make_arc_df(arcs$enh_mid[k] / 1e3, tss_kb, h = pmin(0.46, 0.22 + av * 2.0), n = 50L)[, `:=`(grp = k, lw = pmin(0.50, 0.22 + av * 2.8))]
  }))
  sb_r <- x_lim_kb[2] - span_kb * 0.025
  sb_l <- sb_r - 5.0
  pw_s <- short_pw_tag(cand$fig4_functional_term)

  p_arc <- ggplot() +
    annotate("rect", xmin = hl_l, xmax = hl_r, ymin = 0, ymax = 1.48, fill = COL_HL_BAND_MOR, alpha = 0.85) +
    { if (nrow(other_arcs) > 0) geom_path(data = other_arcs, aes(x = x, y = y, group = grp, linewidth = lw), colour = "#C8A287", alpha = 0.62) } +
    scale_linewidth_identity() +
    geom_path(data = arc_main, aes(x = x, y = y), colour = "#9A5548", linewidth = 0.76) +
    annotate("point", x = c(e_mid_kb, tss_kb), y = c(0.05, 0.05),
             fill = c(COL_ORANGE_AC, COL_A056), colour = COL_RING, shape = 21, size = 1.40, stroke = 0.26) +
    annotate("label", x = x_lim_kb[1] + span_kb * 0.012, y = 1.43, hjust = 0, vjust = 1,
             label = sprintf("ABC: %.2f / %.2f", cand$ABC_A056, cand$ABC_RB),
             size = 5.2 / .pt, fontface = "bold", colour = "#9A5548", family = "Arial",
             fill = alpha("white", 0.90), linewidth = 0, label.padding = unit(0.12, "mm")) +
    annotate("segment", x = sb_l, xend = sb_r, y = 1.32, yend = 1.32, colour = COL_RING, linewidth = 0.42) +
    annotate("segment", x = c(sb_l, sb_r), xend = c(sb_l, sb_r), y = 1.24, yend = 1.40, colour = COL_RING, linewidth = 0.30) +
    annotate("label", x = (sb_l + sb_r) / 2, y = 1.02, label = "5 kb",
             size = 5.2 / .pt, fontface = "bold", family = "Arial",
             fill = alpha("white", 0.90), linewidth = 0, label.padding = unit(0.08, "mm")) +
    scale_x_continuous(limits = x_lim_kb, expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1.48), expand = c(0, 0)) +
    theme_void(base_family = "Arial") +
    theme(plot.title = element_text(face = "bold", size = bpt, colour = COL_RING, hjust = 0, margin = margin(b = 0.4, unit = "mm")),
          plot.margin = margin(0.6, 1.6, 0.0, 0.8, "mm")) +
    labs(title = sprintf("%s -> %s (%s, %.1f kb) | %s", cand$luc_id, cand$clean_gene_sym, ch_num, cand$dist_bp / 1000, pw_s))

  tdt <- copy(item$tracks)
  t_order <- c("H3K27ac (2x)", "H3K27ac (4x)", "ATAC-seq (2x)", "ATAC-seq (4x)",
               "H3K4me3 (2x)", "H3K4me3 (4x)", "RNA-seq (2x)", "RNA-seq (4x)")
  tdt[, `:=`(
    trk    = factor(sprintf("%s (%s)", assay, ifelse(genotype == "A056", "2x", "4x")), levels = t_order),
    pos_kb = pos / 1e3
  )]
  tdt <- tdt[pos_kb >= x_lim_kb[1] & pos_kb <= x_lim_kb[2]]
  tdt[, ymax := pmax(0.4, max(cpm, na.rm = TRUE) * 1.15), by = assay][, y_norm := pmin(1.0, cpm / ymax)]
  rng_lbl <- unique(tdt[, .(trk, ymax)])[, txt := sprintf("[0-%.1f]", ymax)]

  p_trk <- ggplot(tdt, aes(x = pos_kb, y = y_norm)) +
    annotate("rect", xmin = hl_l, xmax = hl_r, ymin = 0, ymax = 1.50, fill = COL_HL_BAND_MOR, alpha = 0.85) +
    geom_vline(xintercept = tss_kb, linetype = "dotted", colour = "#52525B", linewidth = 0.24) +
    geom_ribbon(aes(ymin = 0, ymax = y_norm, fill = assay), alpha = 0.90) +
    geom_label(data = rng_lbl, aes(x = x_lim_kb[2] - span_kb * 0.008, y = 1.44, label = txt),
               inherit.aes = FALSE, hjust = 1, vjust = 1, size = 5.2 / .pt, colour = "#3F3F46", family = "Arial",
               fill = alpha("white", 0.88), linewidth = 0, label.padding = unit(0.08, "mm")) +
    facet_grid(trk ~ ., switch = "y") +
    scale_fill_manual(values = PAL_TRK_ASSAY, guide = "none") +
    scale_x_continuous(limits = x_lim_kb, expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1.50), expand = c(0, 0), breaks = NULL) +
    theme_lean(bpt) +
    theme(panel.spacing.y = unit(0.16, "mm"),
          panel.border = element_rect(colour = "#D4D4D8", fill = NA, linewidth = 0.22),
          strip.background = element_blank(),
          strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", size = 5.2, colour = COL_RING),
          axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
          plot.margin = margin(0.0, 1.6, 0.0, 0.5, "mm"))

  # 基因结构裁剪至可视窗口内，靶基因名置于外显子下方无碰撞轨道 y = 0.18
  g_dt <- copy(item$genes)
  e_dt <- copy(item$exons)
  g_dt[, `:=`(
    st_c   = pmax(x_lim_kb[1], start / 1e3),
    en_c   = pmin(x_lim_kb[2], end / 1e3),
    is_tgt = gene_id == cand$gene_id,
    y_row  = 0.54
  )]
  g_dt <- g_dt[en_c > st_c]
  e_dt[, `:=`(st_c = pmax(x_lim_kb[1], start / 1e3), en_c = pmin(x_lim_kb[2], end / 1e3))]
  e_dt <- e_dt[en_c > st_c]
  e_dt <- merge(e_dt, g_dt[, .(gene_id, is_tgt, y_row)], by = "gene_id")

  p_gene <- ggplot() +
    annotate("rect", xmin = hl_l, xmax = hl_r, ymin = 0.02, ymax = 1.58, fill = COL_HL_BAND_MOR, alpha = 0.85) +
    geom_hline(yintercept = 0.80, colour = "#E4E4E7", linewidth = 0.22) +
    { if (nrow(dcre) > 0) geom_rect(data = dcre, aes(xmin = start_kb, xmax = pmax(end_kb, start_kb + span_kb * 0.006), ymin = 0.88, ymax = 1.06), fill = "#7C8189", alpha = 0.85) } +
    annotate("rect", xmin = e_st_kb, xmax = pmax(e_en_kb, e_st_kb + span_kb * 0.010), ymin = 0.86, ymax = 1.08,
             fill = COL_ORANGE_AC, colour = COL_RING, linewidth = 0.24) +
    annotate("label", x = e_mid_kb, y = 1.33, label = cand$luc_id,
             size = 5.2 / .pt, fontface = "bold", colour = "#9A5548", family = "Arial",
             fill = alpha("white", 0.88), linewidth = 0, label.padding = unit(0.08, "mm")) +
    geom_segment(data = g_dt, aes(x = st_c, xend = en_c, y = y_row, yend = y_row, colour = is_tgt), linewidth = 0.34) +
    geom_rect(data = e_dt, aes(xmin = st_c, xmax = en_c, ymin = y_row - 0.12, ymax = y_row + 0.12, fill = is_tgt)) +
    geom_text(data = g_dt[is_tgt == TRUE],
              aes(x = (st_c + en_c) / 2, y = 0.18,
                  label = ifelse(strand == "+", paste0(cand$clean_gene_sym, " ->"), paste0("<- ", cand$clean_gene_sym))),
              size = 5.2 / .pt, fontface = "bold.italic", colour = "#4D6982", family = "Arial") +
    scale_colour_manual(values = c("TRUE" = "#4D6982", "FALSE" = "#9FA4AA"), guide = "none") +
    scale_fill_manual(values = c("TRUE" = "#4D6982", "FALSE" = "#9FA4AA"), guide = "none") +
    scale_x_continuous(limits = x_lim_kb, breaks = safe_kb_breaks, expand = c(0, 0), labels = function(x) sprintf("%.0f", x)) +
    scale_y_continuous(limits = c(0.02, 1.58), breaks = c(0.48, 0.98), labels = c("Genes", "dCREs")) +
    theme_lean(bpt, frame = FALSE) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = 5.2, face = "bold"),
          axis.text.x = element_text(size = 5.2),
          plot.margin = margin(0.0, 1.6, 0.6, 0.5, "mm")) +
    labs(x = sprintf("%s coordinate (kb)", ch_num), y = NULL)

  (p_arc / p_trk / p_gene) + plot_layout(heights = c(0.68, 2.24, 0.78)) + PW_ZERO
}

p5h <- mk_p5h(5.4)
p5i <- mk_p5i(5.4)
p5j <- mk_p5j(5.4, c(0.95, 1.85))
igv_list <- lapply(seq_along(dat$luc_top4_igv), build_luc_igv_panel, bpt = 5.3)
p5k <- wrap_plots(igv_list, ncol = 2) + PW_ZERO

# ==============================================================================
# Bottom Row (l | m): Chr01-12 纯净增强子活性全景 | M2 保守增强子 TF 基序 + image5 B Bits Logo
# ==============================================================================
cep <- copy(as.data.table(lit$chr_enh_pano))
# 选取跨 6 条间隔充足染色体的代表位点 (Chr01, Chr02, Chr04, Chr05, Chr08, Chr12)，奇偶双层交错零重叠
pick_pano_ids <- c("StEnh3", "StEnh1", "StEnh12", "StEnh2", "StEnh5", "StEnh4")
top_call <- copy(dat$luc_top15[luc_id %in% pick_pano_ids])
top_call[, `:=`(
  chr_short = factor(sub("^A157_chr", "Chr", chr), levels = sprintf("Chr%02d", 1:12)),
  y_act     = log2((Act_A056 + Act_RB) / 2 + 0.1),
  sym_s     = ifelse(clean_gene_sym == "DELTA-OAT", "dOAT", clean_gene_sym)
)]
setorder(top_call, chr_short)
top_call[, `:=`(
  y_lbl  = ifelse(seq_len(.N) %% 2L == 1L, -1.96, -2.52),
  y_stem = ifelse(seq_len(.N) %% 2L == 1L, -1.80, -2.36),
  hj     = fcase(chr_short == "Chr01", 0.10, chr_short == "Chr12", 0.90, default = 0.50)
)]

mk_p5l <- function(bpt = 5.4) {
  ggplot(cep, aes(x = chr_short, y = log2_act, fill = genotype)) +
    geom_boxplot(width = 0.46, position = position_dodge(0.76), outlier.shape = NA,
                 colour = COL_RING, linewidth = 0.20, alpha = 0.88) +
    geom_segment(data = top_call, aes(x = as.numeric(chr_short), xend = as.numeric(chr_short), y = y_act, yend = y_stem),
                 inherit.aes = FALSE, colour = "#3F3F46", linewidth = 0.25) +
    geom_point(data = top_call, aes(x = chr_short, y = y_act), inherit.aes = FALSE,
               shape = 21, fill = COL_ORANGE_AC, colour = COL_RING, size = 1.55, stroke = 0.28) +
    geom_label(data = top_call, aes(x = chr_short, y = y_lbl, label = sprintf("%s (%s)", luc_id, sym_s), hjust = hj),
               inherit.aes = FALSE, size = 5.2 / .pt, fontface = "bold.italic", family = "Arial",
               colour = COL_RING, fill = alpha("white", 0.94), linewidth = 0, label.padding = unit(0.14, "mm")) +
    coord_cartesian(ylim = c(-2.88, 1.05)) +
    scale_y_continuous(breaks = c(-2, -1, 0, 1)) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "A056 (2x)", "RB" = "RB (4x)"), name = NULL) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.82, 0.90), legend.direction = "horizontal",
          legend.key.size = unit(1.5, "mm"),
          legend.background = element_rect(fill = alpha("white", 0.92), colour = NA),
          axis.text.x = element_text(size = 5.2, face = "bold")) +
    labs(title = "Chromosomal clean enhancer activity (Chr01-Chr12)", x = "Chromosome", y = "log2(Activity + 0.1)")
}

# Panel m: M2 严格等宽+GC匹配保守增强子 TF 基序 Top 5 代表 + 原稿 image5 B 同款 Bits Logo (TCP15 & bZIP44)
em_all <- unique(copy(dat$enh_motif_dt[padj < 0.05][order(padj)]), by = "potato_TF_name")
# 选取跨 4 大富集家族的 Top 5 表达 TF 代表 (TCP15, TCP4, bZIP44, STY1, MYBD)
em_top5 <- rbindlist(list(
  em_all[potato_TF_name %in% c("TCP15", "TCP4", "bZIP44", "STY1", "MYBD")]
))
em_top5[, fam_s := sub("/.*$", "", tf_family)]
em_top5[, `:=`(
  neg_fdr = -log10(pmax(padj, 1e-20)),
  tf_lbl  = sprintf("%s (%s)", potato_TF_name, fam_s)
)]
setorder(em_top5, neg_fdr)
em_top5[, tf_lbl := factor(tf_lbl, levels = unique(tf_lbl))]

mk_p5m_top <- function(bpt = 5.3, dot_rng = c(1.3, 2.5)) {
  xmax_m <- max(em_top5$neg_fdr) * 1.28
  ggplot(em_top5, aes(x = neg_fdr, y = tf_lbl)) +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "#A1A1AA", linewidth = 0.24) +
    geom_segment(aes(x = 0, xend = neg_fdr, yend = tf_lbl), colour = "#71717A", linewidth = 0.40) +
    geom_point(aes(size = fg_carrier_pct, fill = fold_enrichment), shape = 21, colour = COL_RING, stroke = 0.26) +
    geom_text(aes(x = neg_fdr + xmax_m * 0.03, label = sprintf("%.1fx", fold_enrichment)),
              hjust = 0, size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    scale_fill_gradientn(colours = EXPR_COLS_LEAN, guide = "none") +
    scale_size_continuous(range = dot_rng, guide = "none") +
    scale_x_continuous(limits = c(0, xmax_m), breaks = c(0, 2, 4, 6), expand = c(0, 0)) +
    scale_y_discrete(expand = expansion(add = c(0.55, 0.55))) +
    theme_lean(bpt) +
    theme(axis.text.y = element_text(size = 5.2, face = "bold"),
          plot.margin = margin(0.9, 0.8, 0.4, 0.8, "mm")) +
    labs(title = "Conserved dCRE TF motifs (GC P=0.98)", x = "-log10(FDR)", y = NULL)
}

p5m_logos <- (mk_logo_enh(pfm_enh[["MP00390"]], "TCP15 (TCP)",   TRUE,  5.2) |
              mk_logo_enh(pfm_enh[["MP00267"]], "bZIP44 (bZIP)", FALSE, 5.2)) + PW_ZERO
p5l <- mk_p5l(5.4)
p5m <- (mk_p5m_top(5.3) / p5m_logos) + plot_layout(heights = c(1.52, 1.00)) + PW_ZERO

# ==============================================================================
# Track 1: 组装 Fig. 5 (13 面板 a-m, 183 x 247 mm 纯白无胶囊主图)
# ==============================================================================
panels_fig5 <- list(
  list(panel = "a", plot = p5a, x =   2.0, y_top =   2.8, w =  55.0, h =  38.5),
  list(panel = "b", plot = p5b, x =  59.0, y_top =   2.8, w =  82.0, h =  38.5),
  list(panel = "c", plot = p5c, x = 143.0, y_top =   2.8, w =  38.0, h =  38.5),

  list(panel = "d", plot = p5d, x =   2.0, y_top =  43.2, w =  44.5, h =  37.5),
  list(panel = "e", plot = p5e, x =  48.5, y_top =  43.2, w =  56.5, h =  37.5),
  list(panel = "f", plot = p5f, x = 107.0, y_top =  43.2, w =  42.0, h =  37.5),
  list(panel = "g", plot = p5g, x = 151.0, y_top =  43.2, w =  30.0, h =  37.5),

  list(panel = "h", plot = p5h, x =   2.0, y_top =  82.6, w =  58.0, h =  52.0),
  list(panel = "i", plot = p5i, x =   2.0, y_top = 136.2, w =  58.0, h =  29.2),
  list(panel = "j", plot = p5j, x =   2.0, y_top = 167.0, w =  58.0, h =  35.0),
  list(panel = "k", plot = p5k, x =  62.0, y_top =  82.6, w = 119.0, h = 119.4),

  list(panel = "l", plot = p5l, x =   2.0, y_top = 204.0, w = 109.0, h =  41.0),
  list(panel = "m", plot = p5m, x = 113.0, y_top = 204.0, w =  68.0, h =  41.0)
)

coord_fig5 <- assemble_clean_page(
  panels         = panels_fig5,
  out_dir        = DIR_PLOT5,
  composite_stem = "Fig5_assembled",
  main_plot_stem = file.path(DIR_PLOT5, "Fig5_保守增强子预测与候选验证主图"),
  fig_tag        = "Fig5",
  page_w         = 183,
  page_h         = 247
)
fwrite(coord_fig5, file.path(DIR_PLOT5, "AI_layout_coordinates_Fig5.tsv"), sep = "\t")

# ==============================================================================
# Track 2: 导出 Fig. 5 自然舒展比例独立单图库
# ==============================================================================
save_f5(mk_p5a(6.3, 1.10, 1.2), "Fig5a_ABC_model_card", 96, 68)
save_f5((mk_ac_one("A056", 6.3, TRUE) | mk_ac_one("RB", 6.3, FALSE)), "Fig5b_Activity_by_Contact_scatters", 136, 68)
save_f5(mk_ac_one("A056", 6.4, TRUE), "Fig5b_1_A056_AC_only", 72, 68)
save_f5(mk_ac_one("RB",   6.4, TRUE), "Fig5b_2_RB_AC_only",   72, 68)
save_f5(mk_p5c(6.4), "Fig5c_10kb_HiC_contact_decay", 74, 66)
save_f5(mk_p5d(6.4, 1.2), "Fig5d_clean_enhancer_Venn", 76, 68)
save_f5((mk_p5e_1(6.3) | mk_p5e_2(6.3)) + plot_layout(widths = c(0.92, 1.12)), "Fig5e_EP_divergence_and_distance", 114, 64)
save_f5(mk_p5e_1(6.4), "Fig5e_1_EP_divergence_only", 64, 64)
save_f5(mk_p5e_2(6.4), "Fig5e_2_EP_distance_only",   68, 64)
save_f5((mk_p5f_1(6.3) | mk_p5f_2(6.3, TRUE)), "Fig5f_multiplicity_and_sharing", 106, 64)
save_f5(mk_p5g(6.4), "Fig5g_cumulative_enhancer_dosage", 72, 64)
save_f5(mk_p5h(6.4), "Fig5h_conserved_ABC_nomination",   92, 92)
save_f5(mk_p5i(6.3), "Fig5i_deconfounded_conservation",  92, 62)
save_f5(mk_p5j(6.3, c(1.5, 3.0)), "Fig5j_StEnh1_to_8_scorecard", 106, 72)
save_f5(wrap_plots(lapply(seq_along(dat$luc_top4_igv), build_luc_igv_panel, bpt = 6.0), ncol = 2),
        "Fig5k_Top4_StEnh_multiomics_IGV", 180, 156)
for (i in seq_along(dat$luc_top4_igv)) {
  cd_i <- dat$luc_top4_igv[[i]]$cand
  save_f5(build_luc_igv_panel(i, 6.2), sprintf("Fig5k_%d_%s_%s_IGV_only", i, cd_i$luc_id, cd_i$clean_gene_sym), 96, 84)
}
save_f5(mk_p5l(6.4), "Fig5l_chromosomal_enhancer_panorama", 148, 72)
save_f5((mk_p5m_top(6.2, c(1.6, 3.2)) /
         (mk_logo_enh(pfm_enh[["MP00390"]], "TCP15 (TCP)", TRUE, 6.0) |
          mk_logo_enh(pfm_enh[["MP00267"]], "bZIP44 (bZIP)", FALSE, 6.0))) + plot_layout(heights = c(1.45, 1.0)),
        "Fig5m_conserved_enhancer_TF_motifs_and_logos", 102, 76)

# ==============================================================================
# Fig. S5 (9 非冗余面板 a-i, 183 x 247 mm):
#   a: ABC ECDF & 阈值 | b: 原稿 image9 A-C 连接拓扑三联柱 | c: 12 染色体纯净增强子计数
#   d: M8 唯一共享增强子 Activity 1:1 散点 (n=161) | e: M8 距离分层 r + 5 公式敏感性 | f: 转录缓冲效应
#   g: M11 StEnh1-StEnh15 完整 15 位点 8 指标评分卡 | h: M2 完整显著 TF 基序 + 4 个 Bits Logo
#   i: StEnh9-StEnh15 克隆区间与 Fig. 4 通路 + 靶基因表达 + Shared vs Specific ABC 强度
# ==============================================================================
ac_all <- copy(dat$ac_scatter[ABC > 0.001])
mk_s5a <- function(bpt = 5.4) {
  ggplot(ac_all, aes(x = log10(ABC), colour = genotype)) +
    geom_vline(xintercept = log10(0.020), linetype = "dashed", colour = "#52525B", linewidth = 0.28) +
    stat_ecdf(geom = "step", linewidth = 0.68) +
    annotate("label", x = log10(0.020) + 0.12, y = 0.24, hjust = 0, label = "ABC >= 0.020\ncutoff",
             size = 5.2 / .pt, fontface = "bold", colour = COL_RING, lineheight = 0.88, family = "Arial",
             fill = alpha("white", 0.90), linewidth = 0, label.padding = unit(0.14, "mm")) +
    scale_colour_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    coord_cartesian(xlim = c(-2.8, -0.4)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.24, 0.86)) +
    labs(title = "ABC ECDF & cutoff", x = "log10(ABC score)", y = "Cumulative fraction")
}

# S5b: 原稿 image9 A-C 连接拓扑统计三联柱状图 (Mean / Median / Max connections)
conn_sum <- rbindlist(list(
  dat$deg_per_enh[,  .(dir_cls = "Enh->G", mean_v = mean(n_gene), med_v = as.numeric(median(n_gene)), max_v = as.numeric(max(n_gene))), by = genotype],
  dat$deg_per_gene[, .(dir_cls = "G->Enh", mean_v = mean(n_enh),  med_v = as.numeric(median(n_enh)),  max_v = as.numeric(max(n_enh))),  by = genotype]
))
conn_sum[, dir_cls := factor(dir_cls, levels = c("Enh->G", "G->Enh"))]

mk_conn_sub <- function(col_nm, ttl_s, ylab_s, fmt_s, show_leg = FALSE, bpt = 5.3) {
  d_c <- copy(conn_sum)[, val := get(col_nm)][, lbl := sprintf(fmt_s, val)]
  ym <- max(d_c$val) * 1.22
  ggplot(d_c, aes(x = dir_cls, y = val, fill = genotype)) +
    geom_col(position = position_dodge(0.74), width = 0.64, colour = COL_RING, linewidth = 0.18) +
    geom_text(aes(y = val + ym * 0.04, label = lbl), position = position_dodge(0.74),
              size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    scale_fill_manual(values = c("A056" = COL_CONN_A, "RB" = COL_CONN_B),
                      labels = c("A056" = "A056", "RB" = "RB"),
                      guide = if (show_leg) "legend" else "none", name = NULL) +
    scale_x_discrete(expand = expansion(add = 0.56)) +
    scale_y_continuous(limits = c(0, ym), expand = c(0, 0), n.breaks = 4) +
    theme_lean(bpt) +
    theme(axis.text.x = element_text(size = 5.2, face = "bold"),
          legend.position = if (show_leg) "inside" else "none",
          legend.position.inside = c(0.72, 0.88), legend.key.size = unit(1.4, "mm")) +
    labs(title = ttl_s, x = "Direction", y = ylab_s)
}
p_s5b <- (mk_conn_sub("mean_v", "Mean links",   "Mean count", "%.2f", FALSE, 5.3) |
          mk_conn_sub("med_v",  "Median links", "Median",     "%.0f", FALSE, 5.3) |
          mk_conn_sub("max_v",  "Max links",    "Max",        "%.0f", TRUE,  5.3)) + PW_ZERO

# S5c: Chr01-Chr12 纯净增强子染色体分布
uA_chr <- unique(ep_A, by = "enh_id")[, .N, by = .(chr_s = factor(sub("^A157_chr", "", chr), levels = sprintf("%02d", 1:12)))][, grp := "2x"]
uB_chr <- unique(ep_B, by = "enh_id")[, .N, by = .(chr_s = factor(sub("^A157_chr", "", chr), levels = sprintf("%02d", 1:12)))][, grp := "4x"]
uS_chr <- unique(st_ep, by = "enh_id")[, .N, by = .(chr_s = factor(sub("^A157_chr", "", chr), levels = sprintf("%02d", 1:12)))][, grp := "Cons"]
enh_chr_dt <- rbindlist(list(uA_chr, uB_chr, uS_chr))[, grp := factor(grp, levels = c("2x", "Cons", "4x"))]

mk_s5c <- function(bpt = 5.4) {
  ggplot(enh_chr_dt, aes(x = chr_s, y = N, fill = grp)) +
    geom_col(position = position_dodge(0.76), width = 0.68, colour = COL_RING, linewidth = 0.16) +
    annotate("text", x = 1.0, y = max(enh_chr_dt$N) * 1.11, hjust = 0,
             label = "68.6% Intergenic | 31.4% Intronic",
             size = 5.2 / .pt, fontface = "bold", colour = "#3F3F46", family = "Arial") +
    scale_fill_manual(values = c("2x" = COL_A056, "Cons" = COL_CONS, "4x" = COL_RB), name = NULL) +
    scale_y_continuous(limits = c(0, max(enh_chr_dt$N) * 1.22), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.72, 0.80), legend.direction = "horizontal",
          legend.key.size = unit(1.4, "mm"), axis.text.x = element_text(size = 5.2, face = "bold")) +
    labs(title = "Chromosomal clean enhancers", x = "Chromosome", y = "Enhancers")
}

# S5d: M8 去伪重复唯一共享增强子 Activity 1:1 散点 (n = 161 unique shared enhancers)
u_sh <- copy(dat$unique_shared_enh)
cb_dt <- copy(dat$cor_bench)
r_u_act  <- cb_dt[set_code == "SharedActive" & metric_code == "Activity", raw_r]
rp_u_act <- cb_dt[set_code == "SharedActive" & metric_code == "Activity", partial_r]
r_s_act  <- cb_dt[set_code == "Stable"       & metric_code == "Activity", raw_r]
rp_s_act <- cb_dt[set_code == "Stable"       & metric_code == "Activity", partial_r]

mk_s5d <- function(bpt = 5.4) {
  ggplot() +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#71717A", linewidth = 0.28) +
    geom_point(data = u_sh[in_stable_ep == FALSE], aes(x = log2(Act_A056 + 0.05), y = log2(Act_RB + 0.05)),
               colour = "#94A3B8", size = 0.72, alpha = 0.70, shape = 16, stroke = 0) +
    geom_point(data = u_sh[in_stable_ep == TRUE],  aes(x = log2(Act_A056 + 0.05), y = log2(Act_RB + 0.05)),
               colour = COL_CONS,  size = 0.85, alpha = 0.82, shape = 16, stroke = 0) +
    annotate("label", x = -2.25, y = 1.88, hjust = 0, vjust = 1,
             label = sprintf("Unique (158): r=%.2f | part. %.2f\nStable (125): r=%.2f | part. %.2f",
                             r_u_act, rp_u_act, r_s_act, rp_s_act),
             size = 5.2 / .pt, fontface = "bold", lineheight = 0.88, family = "Arial",
             fill = alpha("white", 0.90), linewidth = 0, label.padding = unit(0.16, "mm")) +
    scale_x_continuous(breaks = c(-2, -1, 0, 1)) +
    scale_y_continuous(breaks = c(-2, -1, 0, 1)) +
    coord_fixed(xlim = c(-2.35, 1.98), ylim = c(-2.35, 1.98), expand = FALSE) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.32)) +
    labs(title = "Unique shared Activity (M8)", x = "log2(Activity, 2x)", y = "log2(Activity, 4x)")
}

# S5e: M8 三距离分层 r (左) + 5 套 Hi-C 接触公式敏感性基准 (右)
ds_cor <- copy(dat$dist_strat_cor)
ds_long <- rbindlist(list(
  ds_cor[, .(dist_stratum, metric = "Activity (unique)", r_val = r_Activity)],
  ds_cor[, .(dist_stratum, metric = "10-kb Hi-C O/E",    r_val = r_OE_10kb)]
))[, metric := factor(metric, levels = c("Activity (unique)", "10-kb Hi-C O/E"))]

mk_s5e_1 <- function(bpt = 5.3) {
  ggplot(ds_long, aes(x = dist_stratum, y = r_val, colour = metric, fill = metric, group = metric, shape = metric)) +
    geom_line(linewidth = 0.62, key_glyph = "path") +
    geom_point(size = 1.55, colour = COL_RING, stroke = 0.24) +
    geom_label(aes(y = r_val + 0.062, label = sprintf("%.2f", r_val)),
               size = 5.2 / .pt, fontface = "bold", show.legend = FALSE, family = "Arial",
               fill = alpha("white", 0.86), linewidth = 0, label.padding = unit(0.08, "mm")) +
    scale_colour_manual(values = c("Activity (unique)" = COL_CONS, "10-kb Hi-C O/E" = COL_RB), name = NULL) +
    scale_fill_manual(values   = c("Activity (unique)" = COL_CONS, "10-kb Hi-C O/E" = COL_RB), name = NULL) +
    scale_shape_manual(values  = c("Activity (unique)" = 21,       "10-kb Hi-C O/E" = 22),     name = NULL) +
    scale_y_continuous(limits = c(0, 0.98), breaks = c(0, 0.3, 0.6, 0.9), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(axis.text.x = element_text(size = 5.2, face = "bold"),
          legend.position = "inside", legend.position.inside = c(0.52, 0.16),
          legend.key.height = unit(1.5, "mm")) +
    labs(title = "Dist.-stratified r", x = "Distance (kb)", y = "Pearson r")
}

cs_dt <- copy(dat$contact_sensitivity)
cs_dt[, m_short := factor(c("M0", "M1", "M2", "M3", "M4"), levels = c("M0", "M1", "M2", "M3", "M4"))]
cs_long <- rbindlist(list(
  cs_dt[, .(m_short, metric = "Rank rho vs M0", val = (spearman_ABC_vs_M0_A056 + spearman_ABC_vs_M0_RB) / 2)],
  cs_dt[, .(m_short, metric = "ABC partial r",  val = shared_ABC_partial_r)]
))[, metric := factor(metric, levels = c("Rank rho vs M0", "ABC partial r"))]

mk_s5e_2 <- function(bpt = 5.3) {
  ggplot(cs_long, aes(x = m_short, y = val, fill = metric)) +
    geom_col(position = position_dodge(0.74), width = 0.66, colour = COL_RING, linewidth = 0.18) +
    scale_fill_manual(values = c("Rank rho vs M0" = COL_A056, "ABC partial r" = COL_ORANGE_AC), name = NULL) +
    scale_y_continuous(limits = c(0, 1.18), breaks = c(0, 0.5, 1.0), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(axis.text.x = element_text(size = 5.2, face = "bold"),
          legend.position = "inside", legend.position.inside = c(0.55, 0.90),
          legend.key.size = unit(1.35, "mm")) +
    labs(title = "5-model Hi-C sens.", x = "Contact model", y = "r / rho")
}
p_s5e <- (mk_s5e_1(5.3) | mk_s5e_2(5.3)) + PW_ZERO

# S5f: 转录缓冲效应 (实测 Wilcoxon P 值动态计算)
cons_genes   <- unique(st_ep$gene_id)
all_ep_genes <- unique(c(ep_A$gene_id, ep_B$gene_id))
deg_ep <- copy(f4_deg[!is.na(log2FoldChange)])
deg_ep[, ep_cls := factor(
  fcase(gene_id %in% cons_genes,   "Conserved",
        gene_id %in% all_ep_genes, "Specific",
        default =                  "None"),
  levels = c("Conserved", "Specific", "None")
)]
p_buf_cs <- wilcox.test(deg_ep[ep_cls == "Conserved", abs(log2FoldChange)],
                        deg_ep[ep_cls == "Specific",  abs(log2FoldChange)])$p.value

mk_s5f <- function(bpt = 5.4) {
  ggplot(deg_ep, aes(x = ep_cls, y = abs(log2FoldChange), fill = ep_cls)) +
    geom_boxplot(width = 0.54, outlier.shape = NA, colour = COL_RING, linewidth = 0.20, alpha = 0.88) +
    annotate("text", x = 0.58, y = 4.62, hjust = 0,
             label = sprintf("Cons vs Spec: P = %.1e", p_buf_cs),
             size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    coord_cartesian(ylim = c(0, 5.10)) +
    scale_y_continuous(breaks = c(0, 1.5, 3.0, 4.5)) +
    scale_fill_manual(values = c("Conserved" = COL_CONS, "Specific" = COL_RB, "None" = "#D4D4D8"), guide = "none") +
    theme_lean(bpt) +
    theme(axis.text.x = element_text(face = "bold", size = 5.2)) +
    labs(title = "Transcriptional buffering", x = "Target E-P class", y = "|RNA log2(4x / 2x)|")
}

# S5g: M11 StEnh1-StEnh15 完整 15 位点定量评分卡 (100% 纯基因间区 & 100% 落入 Fig. 4 GO/KEGG 通路)
t15 <- copy(dat$luc_top15)
t15[, sym_s := ifelse(clean_gene_sym == "DELTA-OAT", "dOAT", clean_gene_sym)]
t15[, row_lbl := factor(
  sprintf("%s | %s (%s)", luc_id, sym_s, sub("^A157_chr", "Chr", chr)),
  levels = rev(sprintf("%s | %s (%s)", luc_id, sym_s, sub("^A157_chr", "Chr", chr)))
)]
s5g_col_x <- c("Dist kb" = 1.00, "ABC 2x" = 2.15, "ABC 4x" = 3.30, "ATAC" = 4.45,
               "K27ac" = 5.60, "Motifs" = 6.72, "TPM 2x" = 7.76, "TPM 4x" = 8.94)
t15_long <- rbindlist(list(
  t15[, .(row_lbl, col_m = "Dist kb", raw = sprintf("%.1f", dist_bp / 1000), v = rescale(dist_bp / 1000, to = c(0.28, 1)))],
  t15[, .(row_lbl, col_m = "ABC 2x",  raw = sprintf("%.2f", ABC_A056),       v = rescale(ABC_A056, to = c(0.28, 1)))],
  t15[, .(row_lbl, col_m = "ABC 4x",  raw = sprintf("%.2f", ABC_RB),         v = rescale(ABC_RB,   to = c(0.28, 1)))],
  t15[, .(row_lbl, col_m = "ATAC",    raw = sprintf("%.2f", (ATAC_A056 + ATAC_RB)/2),       v = rescale((ATAC_A056 + ATAC_RB)/2, to = c(0.28, 1)))],
  t15[, .(row_lbl, col_m = "K27ac",   raw = sprintf("%.2f", (H3K27ac_A056 + H3K27ac_RB)/2), v = rescale((H3K27ac_A056 + H3K27ac_RB)/2, to = c(0.28, 1)))],
  t15[, .(row_lbl, col_m = "Motifs",  raw = sprintf("%d", TF_motif_hits),    v = rescale(TF_motif_hits, to = c(0.28, 1)))],
  t15[, .(row_lbl, col_m = "TPM 2x",  raw = sprintf("%.0f", TPM_A056),       v = rescale(log10(TPM_A056 + 1), to = c(0.25, 1)))],
  t15[, .(row_lbl, col_m = "TPM 4x",  raw = sprintf("%.0f", TPM_RB),         v = rescale(log10(TPM_RB   + 1), to = c(0.25, 1)))]
))[, `:=`(col_m = factor(col_m, levels = names(s5g_col_x)), x_num = s5g_col_x[col_m])]

mk_s5g <- function(bpt = 5.4, dot_rng = c(1.15, 2.40), txt_dx = 0.28) {
  ggplot(t15_long, aes(x = x_num, y = row_lbl)) +
    geom_hline(yintercept = 1:15, colour = "#F4F4F5", linewidth = 0.24) +
    geom_point(aes(size = v, fill = v), shape = 21, colour = COL_RING, stroke = 0.24) +
    geom_text(aes(x = x_num + txt_dx, label = raw), hjust = 0, size = 5.2 / .pt, colour = COL_RING, family = "Arial") +
    scale_fill_gradientn(colours = EXPR_COLS_LEAN, limits = c(0, 1), guide = "none") +
    scale_size_continuous(range = dot_rng, guide = "none") +
    scale_x_continuous(position = "top", breaks = unname(s5g_col_x) + 0.20, labels = names(s5g_col_x),
                       limits = c(0.56, 9.75), expand = c(0, 0)) +
    scale_y_discrete(expand = expansion(add = c(0.55, 0.55))) +
    theme_lean(bpt) +
    theme(axis.ticks = element_blank(),
          axis.text.x = element_text(face = "bold", size = 5.2),
          axis.text.y = element_text(face = "bold", size = 5.2)) +
    labs(title = "Complete Top-15 pure-intergenic conserved enhancer atlas (StEnh1-StEnh15)", x = NULL, y = NULL)
}

# S5h: M2 完整显著植物 TF 基序棒棒糖图 (上) + 4 个原稿 image5 B 同款 Bits Logo (2x2: TCP15, bZIP44, STY1, MYBD) (下)
em_dt <- unique(copy(dat$enh_motif_dt[padj < 0.05][order(padj)]), by = "potato_TF_name")[1:min(.N, 12L)]
em_dt[, fam_s := sub("/.*$", "", tf_family)]
em_dt[, `:=`(
  neg_fdr  = -log10(pmax(padj, 1e-20)),
  tf_l2tpm = log2((TF_TPM_A056 + TF_TPM_RB) / 2 + 1),
  tf_lbl   = sprintf("%s (%s)", potato_TF_name, fam_s)
)]
setorder(em_dt, neg_fdr)
em_dt[, tf_lbl := factor(tf_lbl, levels = unique(tf_lbl))]

mk_s5h_top <- function(bpt = 5.3, dot_rng = c(1.2, 2.5)) {
  xmax_s <- max(em_dt$neg_fdr) * 1.28
  ggplot(em_dt, aes(x = neg_fdr, y = tf_lbl)) +
    geom_hline(yintercept = seq_len(nrow(em_dt)), colour = "#F4F4F5", linewidth = 0.22) +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "#71717A", linewidth = 0.24) +
    geom_segment(aes(x = 0, xend = neg_fdr, yend = tf_lbl), colour = "#71717A", linewidth = 0.40) +
    geom_point(aes(size = tf_l2tpm, fill = fold_enrichment), shape = 21, colour = COL_RING, stroke = 0.25) +
    geom_text(aes(x = neg_fdr + xmax_s * 0.03, label = sprintf("%.1fx", fold_enrichment)),
              hjust = 0, size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    scale_fill_gradientn(colours = EXPR_COLS_LEAN, guide = "none") +
    scale_size_continuous(range = dot_rng, breaks = c(3, 7), name = "log2TPM") +
    scale_x_continuous(position = "top", limits = c(0, xmax_s), breaks = c(0, 2, 4, 6), expand = c(0, 0)) +
    scale_y_discrete(expand = expansion(add = c(0.52, 0.52))) +
    guides(size = guide_legend(override.aes = list(fill = COL_ORANGE_AC))) +
    theme_lean(bpt) +
    theme(axis.ticks = element_blank(),
          axis.text.x = element_text(face = "bold", size = 5.2),
          axis.text.y = element_text(face = "bold", size = 5.2),
          legend.position = "inside", legend.position.inside = c(0.75, 0.22),
          legend.key.height = unit(1.7, "mm")) +
    labs(title = "GC-matched TF motifs (-log10 FDR)", x = NULL, y = NULL)
}

p_s5h_logos <- ((mk_logo_enh(pfm_enh[["MP00390"]], "TCP15",  TRUE,  5.2) |
                 mk_logo_enh(pfm_enh[["MP00267"]], "bZIP44", FALSE, 5.2)) /
                (mk_logo_enh(pfm_enh[["MP00613"]], "STY1",   TRUE,  5.2) |
                 mk_logo_enh(pfm_enh[["MP00630"]], "MYBD",   FALSE, 5.2))) + PW_ZERO
p_s5h <- (mk_s5h_top(5.3) / p_s5h_logos) + plot_layout(heights = c(1.65, 1.05)) + PW_ZERO

# S5i: StEnh9-StEnh15 基因组克隆区间与精简通路注释 + 靶基因丰度 + Shared vs Specific ABC 强度
t9_15 <- copy(t15[9:15])
t9_15[, `:=`(
  lbl_left  = sprintf("%s -> %s", luc_id, clean_gene_sym),
  lbl_coord = sprintf("%s:%s-%s (%d bp)", sub("^A157_chr", "Chr", chr),
                      comma(enh_start), comma(enh_end), enh_end - enh_start + 1L),
  pw_clean  = fcase(
    grepl("transcription", fig4_functional_term), "Transcription (GO)",
    grepl("secondary",     fig4_functional_term), "Sec. metabolites (KEGG)",
    grepl("dimerization",  fig4_functional_term), "Dimerization (GO)",
    grepl("membrane",      fig4_functional_term), "Membrane (GO)",
    default = short_pw_tag(fig4_functional_term)
  )
)]
t9_exp <- rbindlist(list(
  t9_15[, .(lbl_left = factor(lbl_left, levels = rev(lbl_left)), genotype = "A056", l2tpm = log2(TPM_A056 + 1))],
  t9_15[, .(lbl_left = factor(lbl_left, levels = rev(lbl_left)), genotype = "RB",   l2tpm = log2(TPM_RB   + 1))]
))
ecb <- copy(as.data.table(lit$enh_class_box))[, grp := factor(grp, levels = c("Shared", "Specific"))]

mk_s5i_left <- function(bpt = 5.3) {
  ggplot(t9_15, aes(y = factor(lbl_left, levels = rev(lbl_left)))) +
    geom_tile(aes(x = 1), width = 1.90, height = 0.82, fill = "#FAFAFA", colour = "#E4E4E7", linewidth = 0.20) +
    geom_text(aes(x = 0.08, label = lbl_coord), hjust = 0, size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    geom_text(aes(x = 1.92, label = pw_clean),  hjust = 1, size = 5.2 / .pt, colour = "#3F3F46", family = "Arial") +
    scale_x_continuous(limits = c(0.05, 1.95), breaks = c(0.48, 1.58), labels = c("Cloning coordinate", "Fig. 4 pathway"), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(axis.ticks = element_blank(),
          axis.text.y = element_text(face = "bold.italic", size = 5.2),
          axis.text.x = element_text(size = 5.2, face = "bold")) +
    labs(title = "Extended intergenic candidates (StEnh9-StEnh15)", x = "A6-26 interval & pathway", y = NULL)
}

mk_s5i_mid <- function(bpt = 5.3, show_y = FALSE, show_leg = FALSE) {
  ggplot(t9_exp, aes(x = l2tpm, y = lbl_left, fill = genotype)) +
    geom_col(position = position_dodge(0.72), width = 0.62, colour = COL_RING, linewidth = 0.18) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"),
                      guide = if (show_leg) "legend" else "none", name = NULL) +
    scale_x_continuous(limits = c(0, 8.6), breaks = c(0, 2, 4, 6, 8), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(axis.text.y = if (show_y) element_text(face = "bold.italic", size = 5.2) else element_blank(),
          axis.ticks.y = element_blank(),
          legend.position = if (show_leg) "inside" else "none",
          legend.position.inside = c(0.84, 0.88),
          legend.key.size = unit(1.4, "mm")) +
    labs(title = "Target TPM", x = "log2(TPM + 1)", y = NULL)
}

mk_s5i_right <- function(bpt = 5.3) {
  ggplot(ecb, aes(x = grp, y = log10(ABC), fill = genotype)) +
    geom_boxplot(width = 0.54, position = position_dodge(0.66), outlier.shape = NA,
                 colour = COL_RING, linewidth = 0.20, alpha = 0.88) +
    coord_cartesian(ylim = c(-1.76, -0.32)) +
    scale_y_continuous(breaks = c(-1.6, -1.2, -0.8, -0.4)) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    theme_lean(bpt) +
    theme(axis.text.x = element_text(size = 5.2, face = "bold"),
          legend.position = "inside", legend.position.inside = c(0.56, 0.90),
          legend.direction = "horizontal", legend.key.size = unit(1.4, "mm")) +
    labs(title = "ABC strength", x = "Repertoire", y = "log10(ABC)")
}

p_s5i <- (mk_s5i_left(5.3) | mk_s5i_mid(5.3, FALSE, FALSE) | mk_s5i_right(5.3)) +
  plot_layout(widths = c(2.05, 0.82, 0.85)) + PW_ZERO

panels_s5 <- list(
  list(panel = "a", plot = mk_s5a(5.4), x =   2.0, y_top =   2.8, w =  46.0, h = 44.0),
  list(panel = "b", plot = p_s5b,       x =  50.0, y_top =   2.8, w =  74.0, h = 44.0),
  list(panel = "c", plot = mk_s5c(5.4), x = 126.0, y_top =   2.8, w =  55.0, h = 44.0),

  list(panel = "d", plot = mk_s5d(5.4), x =   2.0, y_top =  48.8, w =  51.0, h = 47.0),
  list(panel = "e", plot = p_s5e,       x =  55.0, y_top =  48.8, w =  72.0, h = 47.0),
  list(panel = "f", plot = mk_s5f(5.4), x = 129.0, y_top =  48.8, w =  52.0, h = 47.0),

  list(panel = "g", plot = mk_s5g(5.4, c(1.15, 2.40), 0.28), x =   2.0, y_top =  97.8, w = 109.0, h = 91.0),
  list(panel = "h", plot = p_s5h,                            x = 113.0, y_top =  97.8, w =  68.0, h = 91.0),

  list(panel = "i", plot = p_s5i,                            x =   2.0, y_top = 190.8, w = 179.0, h = 54.2)
)

coord_s5 <- assemble_clean_page(
  panels         = panels_s5,
  out_dir        = DIR_PLOT5,
  composite_stem = "FigS5_assembled",
  main_plot_stem = file.path(DIR_PLOT5, "FigS5_增强子调控网络拓扑与表达关联附图"),
  fig_tag        = "FigS5",
  page_w         = 183,
  page_h         = 247
)
fwrite(coord_s5, file.path(DIR_PLOT5, "AI_layout_coordinates_FigS5.tsv"), sep = "\t")

# 导出 Fig. S5 自然比例独立单图库
save_s5(mk_s5a(6.4), "FigS5a_ABC_ECDF_and_cutoff", 76, 66)
save_s5((mk_conn_sub("mean_v", "Mean links",   "Mean count", "%.2f", FALSE, 6.2) |
         mk_conn_sub("med_v",  "Median links", "Median",     "%.0f", FALSE, 6.2) |
         mk_conn_sub("max_v",  "Max links",    "Max",        "%.0f", TRUE,  6.2)),
        "FigS5b_connection_topology_metrics", 128, 66)
save_s5(mk_s5c(6.4), "FigS5c_chromosomal_clean_enhancers", 96, 66)
save_s5(mk_s5d(6.4), "FigS5d_unique_shared_Activity_scatter", 76, 76)
save_s5((mk_s5e_1(6.2) | mk_s5e_2(6.2)), "FigS5e_distance_stratified_and_5model_HiC_sens", 122, 68)
save_s5(mk_s5f(6.4), "FigS5f_transcriptional_buffering", 78, 68)
save_s5(mk_s5g(6.2, c(1.6, 3.4), 0.28), "FigS5g_Top15_StEnh_scorecard", 152, 98)
save_s5((mk_s5h_top(6.2, c(1.5, 3.2)) / p_s5h_logos) + plot_layout(heights = c(1.6, 1.0)),
        "FigS5h_conserved_enhancer_TF_motifs_and_4logos", 108, 112)
save_s5((mk_s5i_left(6.1) | mk_s5i_mid(6.1, FALSE, FALSE) | mk_s5i_right(6.1)) + plot_layout(widths = c(2.05, 0.82, 0.85)),
        "FigS5i_StEnh9_to_15_coordinates_and_ABC_strength", 180, 74)

# 生成 40 道青线水平对齐终检图 + 独立单图巡检拼表
run_lean_visual_qa(
  composite_pngs = c(file.path(DIR_PLOT5, "Fig5_assembled.png"), file.path(DIR_PLOT5, "FigS5_assembled.png")),
  standalone_dir = DIR_SA_F5_G,
  scratch_dir    = SCRATCH_QA
)
run_lean_visual_qa(
  composite_pngs = character(0),
  standalone_dir = DIR_SA_S5_G,
  scratch_dir    = SCRATCH_QA
)

cat("==== [DONE] Fig. 5 + Fig. S5 原稿风格重绘与青线终检图生成完毕! ====\n")
