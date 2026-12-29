# ==============================================================================
# morandi_palette_kit.R
# 全项目 10 套主附图 (Fig. 1-5 & Fig. S1-S5) 统一莫兰迪科研配色字典
# 核心基调：经典冷暖莫兰迪
#   - 2x A056      : 雾霾灰蓝 (#5B7C99)
#   - 4x RB        : 豆沙陶土红 (#C07A67)
#   - 保守/共享    : 鼠尾草灰绿 (#7A9E8E)
#   - 暖调辅色     : 燕麦暖驼金 (#C89F6B)
#   - 抑制/Polycomb: 烟熏藕荷紫 (#8E829D)
# 注：按用户确认，Fig. 3a / 3i / S3a 的 Hi-C 接触矩阵与全部 ACGT 序列 Logo 保持生信传统高对比色。
# ==============================================================================

# 1. 核心双品种、保守与中性墨色
COL_A056_MOR      <- "#5B7C99"
COL_A056_LT_MOR   <- "#A3B7C8"
COL_RB_MOR        <- "#C07A67"
COL_RB_LT_MOR     <- "#DDB0A2"
COL_CONS_MOR      <- "#7A9E8E"
COL_CONS_LT_MOR   <- "#B9CEC4"
COL_OCHRE_MOR     <- "#C89F6B"
COL_MAUVE_MOR     <- "#8E829D"
COL_HL_BAND_MOR   <- "#EAE6F1"
COL_NS_DOT_MOR    <- "#D2CEC8"
COL_RING_MOR      <- "#2F343B"
COL_BORDER_MOR    <- "#4A5058"

# 2. 覆盖 lean_6row_kit.R 默认发散/递进色阶为莫兰迪灰调色阶
DIV_COLS_LEAN     <- c("#4D6D86", "#8EA6B8", "#F6F4F0", "#DBA895", "#BC7760")
EXPR_COLS_LEAN    <- c("#F6F3EE", "#DFC9AE", "#C89F6B", "#B87A62", "#8E5549")
COL_UP_LEAN       <- COL_RB_MOR
COL_DN_LEAN       <- COL_A056_MOR

# 3. 常用连续热图与密度散点莫兰迪色阶
BLUE_HM_MOR       <- c("#FAF9F7", "#E2EAF0", "#B4C6D6", "#7895AE", "#496780")
DENS_COLS_MOR     <- c("#557591", "#89A6BC", "#EAE4D3", "#D19D74", "#A85E4E")
PAL_ZHM_MOR       <- c("#47657D", "#859FB3", "#F6F4F0", "#DBA989", "#BE795B")
PAL_ENR_MOR       <- c("#6987A1", "#9B8FA4", "#C88B7B", "#AE5D52")
PAL_COR_MOR       <- c("#5D6B8E", "#9DA5BC", "#EAE8E3", "#DEC3A2", "#BC7B66")
PAL_APA_MOR       <- c("#FAF6F2", "#EFE0DC", "#DFB9B0", "#CC9286", "#B66E61", "#9A4F44")

# 4. 五组学轨道与基因组功能区段莫兰迪色盘
PAL_TRK_ASSAY_MOR <- c(
  "RNA-seq"  = "#C89F6B",
  "ATAC-seq" = "#739B8C",
  "H3K4me3"  = "#6485A1",
  "H3K27ac"  = "#C48575",
  "H3K27me3" = "#8E829D"
)

PAL_FEAT7_MOR <- c(
  "Promoter"          = "#62809B",
  "5' UTR"            = "#8D829E",
  "Exon"              = "#C48773",
  "Intron"            = "#9B8779",
  "3' UTR"            = "#C6AE82",
  "Downstream"        = "#B893A8",
  "Distal Intergenic" = "#7A9E8E"
)

PAL_FEAT12_MOR <- c(
  "Promoter (<=1kb)"   = "#5B7C99",
  "Promoter (1-2kb)"   = "#7A9E8E",
  "Promoter (2-3kb)"   = "#B4787D",
  "5' UTR"             = "#8D829E",
  "1st Exon"           = "#6E99A6",
  "Other Exon"         = "#C68B6E",
  "1st Intron"         = "#A3A09B",
  "Other Intron"       = "#958274",
  "3' UTR"             = "#C5B084",
  "Downstream (<=1kb)" = "#B68FA5",
  "Downstream (1-3kb)" = "#D5BCCB",
  "Distal Intergenic"  = "#D8E1E8"
)

# 5. 柔化 theme_lean 的纯黑文字/边框为哑光深炭墨灰 (#2F343B)
theme_lean_orig <- theme_lean
theme_lean <- function(base_pt = 5.6, frame = TRUE) {
  th <- theme_lean_orig(base_pt = base_pt, frame = frame) +
    theme(
      plot.title   = element_text(size = base_pt + 0.3, face = "bold", colour = COL_RING_MOR,
                                  hjust = 0.5, margin = margin(b = 0.9, unit = "mm")),
      axis.title   = element_text(size = max(base_pt - 0.1, 5.3), colour = COL_RING_MOR),
      axis.text    = element_text(size = max(base_pt - 0.4, 5.2), colour = "#3A3F46"),
      axis.ticks   = element_line(colour = "#555B63", linewidth = 0.25),
      strip.text   = element_text(size = max(base_pt - 0.3, 5.2), face = "bold", colour = COL_RING_MOR,
                                  margin = margin(0.65, 0.8, 0.65, 0.8, "mm")),
      legend.title = element_text(size = max(base_pt - 0.3, 5.2), face = "bold", colour = COL_RING_MOR),
      legend.text  = element_text(size = max(base_pt - 0.5, 5.2), colour = "#3A3F46")
    )
  if (frame) {
    th <- th + theme(panel.border = element_rect(colour = "#5B616A", fill = NA, linewidth = 0.32))
  } else {
    th <- th + theme(axis.line = element_line(colour = "#3F454D", linewidth = 0.28))
  }
  th
}

# 6. 增量备份莫兰迪重绘前图目录工具
backup_pre_morandi <- function(plot_dir, out_dir) {
  arch_dir <- file.path(out_dir, "_archive_pre_morandi_replot")
  if (dir.exists(plot_dir) && !dir.exists(arch_dir)) {
    dir.create(arch_dir, recursive = TRUE, showWarnings = FALSE)
    fs <- list.files(plot_dir, full.names = TRUE)
    if (length(fs) > 0L) file.copy(fs, arch_dir, recursive = TRUE, overwrite = FALSE)
  }
}
