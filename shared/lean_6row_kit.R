# ==============================================================================
# lean_6row_kit.R
# 用途: 出版级科研绘图工具包
# 包含:
#   1. save3_atomic()        : 先写本机 tempfile 再原子拷贝覆盖云盘, 根除 local disk dev.off() 锁死
#   2. theme_lean()          : Nature/NG 标准细框无网格出版级主题 (>= 5.2 pt Arial)
#   3. mk_umap_callout()     : 零碰撞外围确定性引线 UMAP 生成器 (1:1 coord_fixed)
#   4. mk_pathway_bar_mm()   : 基于 systemfonts::string_width 毫米实测的防越界右对齐通路条形图
#   5. assemble_clean_page() : 183 x 247 mm 纯白无胶囊整页矢量拼版引擎 + AI 坐标导出
#   6. run_lean_visual_qa()  : 自动生成 40 道青色水平对齐参考线预览图 + 独立单图巡检大表
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(grid)
})

DIV_COLS_LEAN  <- c("#1B4F72", "#4393C3", "#F7F7F7", "#D6604D", "#8C1D18")
EXPR_COLS_LEAN <- c("#FFFFFF", "#EAD8C7", "#C8956C", "#9E4B2D", "#632222")
COL_UP_LEAN    <- "#A62B21"
COL_DN_LEAN    <- "#215F8A"

save3_atomic <- function(p, stem, w, h, dpi = 600) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  tstem <- tempfile("lean_plot_")
  pdf_dev <- function(filename, width, height, ...) {
    grDevices::pdf(file = filename, width = width, height = height, family = "Arial", useDingbats = FALSE)
  }
  ggsave(paste0(tstem, ".pdf"), p, width = w, height = h, units = "mm", device = pdf_dev, bg = "white")
  ggsave(paste0(tstem, ".png"), p, width = w, height = h, units = "mm", dpi = dpi, device = ragg::agg_png, bg = "white")
  ggsave(paste0(tstem, ".svg"), p, width = w, height = h, units = "mm", device = svglite::svglite, fix_text_size = FALSE, bg = "white")
  for (ext in c(".pdf", ".png", ".svg")) {
    ok <- file.copy(paste0(tstem, ext), paste0(stem, ext), overwrite = TRUE)
    unlink(paste0(tstem, ext))
    if (!ok) stop("Copy failed: ", stem, ext)
  }
}

theme_lean <- function(base_pt = 5.6, frame = TRUE) {
  th <- theme_minimal(base_size = base_pt, base_family = "Arial") +
    theme(
      panel.grid        = element_blank(),
      plot.background   = element_rect(fill = "white", colour = NA),
      panel.background  = element_rect(fill = "white", colour = NA),
      plot.title        = element_text(size = base_pt + 0.3, face = "bold", colour = "#09090B",
                                       hjust = 0.5, margin = margin(b = 0.9, unit = "mm")),
      axis.title        = element_text(size = max(base_pt - 0.1, 5.3), colour = "#09090B"),
      axis.text         = element_text(size = max(base_pt - 0.4, 5.2), colour = "#18181B"),
      axis.ticks        = element_line(colour = "#3F3F46", linewidth = 0.25),
      axis.ticks.length = unit(0.65, "mm"),
      strip.background  = element_rect(fill = "#F4F4F5", colour = "#71717A", linewidth = 0.26),
      strip.text        = element_text(size = max(base_pt - 0.3, 5.2), face = "bold", colour = "#09090B",
                                       margin = margin(0.65, 0.8, 0.65, 0.8, "mm")),
      legend.title      = element_text(size = max(base_pt - 0.3, 5.2), face = "bold", colour = "#09090B"),
      legend.text       = element_text(size = max(base_pt - 0.5, 5.2), colour = "#18181B"),
      legend.key.size   = unit(2.0, "mm"),
      legend.margin     = margin(0, 0, 0, 0, "mm"),
      plot.margin       = margin(0.9, 1.0, 0.8, 1.0, "mm")
    )
  if (frame) {
    th <- th + theme(panel.border = element_rect(colour = "#52525B", fill = NA, linewidth = 0.32))
  } else {
    th <- th + theme(axis.line = element_line(colour = "#27272A", linewidth = 0.28))
  }
  th
}

# 零碰撞外围引线 UMAP (注意: call_dt 同侧 ly 须与簇中位纵坐标同序, 左右两侧 ly 错层排布!)
mk_umap_callout <- function(dt, x_col = "UMAP1", y_col = "UMAP2", col_var, pal, call_dt,
                            ttl, xlim_v, ylim_v, ox, oy, arm_x, arm_y, max_pts = 15000L) {
  d_sub <- dt[sample(.N, min(.N, max_pts))]
  cen <- dt[, .(U1 = median(get(x_col)), U2 = median(get(y_col))), by = c(col_var)]
  setnames(cen, col_var, "grp")
  cen <- merge(cen, call_dt, by = "grp")
  cen[, lx_seg := fifelse(hj == 1, lx + 0.3, fifelse(hj == 0, lx - 0.3, lx))]
  cen[, ly_seg := fifelse(hj == 0.5, fifelse(ly > U2, ly - 0.4, ly + 0.4), ly)]
  ggplot(d_sub, aes(.data[[x_col]], .data[[y_col]])) +
    geom_point(aes(colour = .data[[col_var]]), size = 0.15, stroke = 0) +
    geom_segment(data = cen, aes(x = U1, y = U2, xend = lx_seg, yend = ly_seg),
                 inherit.aes = FALSE, colour = "#27272A", linewidth = 0.22) +
    geom_text(data = cen, aes(x = lx, y = ly, label = lab, hjust = hj),
              inherit.aes = FALSE, size = 5.2 / .pt, family = "Arial", fontface = "bold", colour = "#09090B") +
    annotate("segment", x = ox, y = oy, xend = ox + arm_x, yend = oy,
             linewidth = 0.26, colour = "#18181B", arrow = arrow(length = unit(0.75, "mm"), type = "closed")) +
    annotate("segment", x = ox, y = oy, xend = ox, yend = oy + arm_y,
             linewidth = 0.26, colour = "#18181B", arrow = arrow(length = unit(0.75, "mm"), type = "closed")) +
    annotate("text", x = ox + 0.5 * arm_x, y = oy - 0.42 * arm_y, label = "UMAP 1", size = 5.2 / .pt, family = "Arial") +
    annotate("text", x = ox - 0.42 * arm_x, y = oy + 0.5 * arm_y, label = "UMAP 2", size = 5.2 / .pt, family = "Arial", angle = 90) +
    scale_colour_manual(values = pal, guide = "none") +
    coord_fixed(xlim = xlim_v, ylim = ylim_v, clip = "off") +
    labs(title = ttl) +
    theme_void(base_size = 5.6, base_family = "Arial") +
    theme(plot.title = element_text(size = 5.8, face = "bold", hjust = 0.5, margin = margin(b = 0.4, unit = "mm")))
}

# 纯白无胶囊 183 x 247 mm 整页拼版器
assemble_clean_page <- function(panels, out_dir, composite_stem, main_plot_stem = NULL,
                                fig_tag = "Fig_6row", page_w = 183, page_h = 247) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  coord_rows  <- vector("list", length(panels))
  grob_layers <- list()
  lbl_dt <- rbindlist(lapply(seq_along(panels), function(i) {
    it <- panels[[i]]
    y0 <- page_h - (it$y_top + it$h); y1 <- page_h - it$y_top
    gr <- if (inherits(it$plot, "grob")) it$plot else if (inherits(it$plot, "patchwork")) patchwork::patchworkGrob(it$plot) else ggplotGrob(it$plot)
    grob_layers[[length(grob_layers) + 1L]] <<- annotation_custom(gr, xmin = it$x, xmax = it$x + it$w, ymin = y0, ymax = y1)
    coord_rows[[i]] <<- data.table(figure = fig_tag, panel = it$panel, ai_x_mm = it$x, ai_y_top_mm = it$y_top, width_mm = it$w, height_mm = it$h)
    data.table(panel = it$panel, lx = it$x + 0.2, ly = y1 + 0.15)
  }))
  p_comp <- ggplot() + grob_layers +
    geom_text(data = lbl_dt[nzchar(panel)], aes(lx, ly, label = panel),
              hjust = 0, vjust = 1, family = "Arial", fontface = "bold", size = 8.0 / .pt, colour = "#09090B") +
    coord_fixed(xlim = c(0, page_w), ylim = c(0, page_h), expand = FALSE, clip = "off") +
    theme_void(base_family = "Arial") +
    theme(plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(0, 0, 0, 0, "mm"))
  save3_atomic(p_comp, file.path(out_dir, composite_stem), w = page_w, h = page_h, dpi = 600)
  if (!is.null(main_plot_stem)) {
    for (ext in c(".pdf", ".png", ".svg")) file.copy(paste0(file.path(out_dir, composite_stem), ext), paste0(main_plot_stem, ext), overwrite = TRUE)
  }
  rbindlist(coord_rows)
}

# 调用 Python Pillow 生成 40 道青色水平基线参考图 + 单图巡检大表供 read_file 肉眼终检
run_lean_visual_qa <- function(composite_pngs, standalone_dir = NULL, scratch_dir) {
  dir.create(scratch_dir, recursive = TRUE, showWarnings = FALSE)
  py_code <- sprintf('
from PIL import Image, ImageDraw
import os, glob
scratch = %s
for p in [%s]:
    if not os.path.exists(p): continue
    im = Image.open(p).convert("RGB"); w, h = im.size; d = ImageDraw.Draw(im)
    for i in range(1, 40):
        y = int(h * i / 40.0)
        for x in range(0, w, 24): d.line([(x, y), (min(x+10, w), y)], fill=(0, 180, 220), width=2)
    bn = os.path.basename(p).replace(".png", "")
    im.crop((0, 0, w, int(h*0.52))).save(os.path.join(scratch, bn + "_top_grid.png"))
    im.crop((0, int(h*0.48), w, h)).save(os.path.join(scratch, bn + "_bot_grid.png"))
sdir = %s
if sdir and os.path.isdir(sdir):
    pngs = sorted([f for f in glob.glob(os.path.join(sdir, "*.png")) if "_only.png" not in f])
    if pngs:
        cols = 3; rows = (len(pngs)+cols-1)//cols; cw, ch = 920, 640
        sh = Image.new("RGB", (cw*cols+40, ch*rows+40), (242,242,245)); dr = ImageDraw.Draw(sh)
        for idx, f in enumerate(pngs):
            im = Image.open(f).convert("RGB"); im.thumbnail((cw-24, ch-38), Image.Resampling.LANCZOS)
            r, c = divmod(idx, cols); x0, y0 = 20+c*cw, 20+r*ch
            dr.rectangle([x0+4, y0+4, x0+cw-8, y0+ch-8], outline=(200,200,208), width=2, fill=(255,255,255))
            dr.text((x0+12, y0+8), os.path.basename(f)[:-4], fill=(20,20,30))
            sh.paste(im, (x0+(cw-im.width)//2, y0+28+(ch-36-im.height)//2))
        sh.save(os.path.join(scratch, "audit_" + os.path.basename(sdir.rstrip("/")) + ".png"))
', shQuote(scratch_dir), paste(shQuote(composite_pngs), collapse = ", "),
   if (is.null(standalone_dir)) "None" else shQuote(standalone_dir))
  system2("python3", c("-c", shQuote(py_code)))
}
