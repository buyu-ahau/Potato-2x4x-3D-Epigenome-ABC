#!/usr/bin/env Rscript
# ==============================================================================
# 05_plot_fig3_and_S3.R — Fig. 3 与 Fig. S3 出版级主附图双轨矢量绘制
# 基于三维基因组与边界基序定稿数据
# 与 M3 (GC-matched TAD 边界基序) / M10 (真双端 eq33M + CompA 分层环) 定稿数据重绘 Fig. 3 & Fig. S3：
#   - 100% 还原原稿 image2 A 与 image8: Log1p(ICE) 深酒红-鹅黄-天蓝-深海蓝棋盘格矩阵 + 顶部红蓝 PC1 柱 (Chr01/09 主图, 其余10条染色体 S3a)；
#   - 100% 还原原稿 image2 B/C/D/E/F/G: Compartment A/B (#5E9E8B/#4F81BD)、四象限 PC1 散点、DDI/PDI/PPI (#4F81BD/#5E9E8B/#EE9B3A)、
#     TAD 小提琴 (#5E9E8B vs #EE854A)、原稿 image2 F 同款无框上下堆叠鲜红-暖白镜像 TAD 三角 (Chr01: 46.5-53.5 Mb, Chr09: 11.5-16.5 Mb)、粉白-正红 APA 热图；
#   - 升级 Figure 新增模块: TAD 边界 ±50 kb deepTools 蓝白曲线+热图、M3 零微卫星污染的 GC 匹配植物 TF 基序 + 原稿 image5 B 风格 Bits PWM Logos、
#     M10 Compartment A 分层环锚点染色质富集 OR 与环锚定基因高表达箱线图。
# ==============================================================================

# 注册与 macOS 原生 Arial TrueType 度量 1:1 对齐的四国标字重 (ArialMT / Bold / Italic / BoldItalic)，
# 并在 PDF 落盘后自动无损内嵌系统 Arial*.ttf 真字体流，确保 Poppler/pdftoppm/Illustrator 100% 呈现真斜体且零位图翻转
source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

local({
  afm_dir <- file.path(R.home("library"), "grDevices", "afm")
  afm_src <- file.path(afm_dir, c("Helvetica.afm.gz", "Helvetica-Bold.afm.gz",
                                  "Helvetica-Oblique.afm.gz", "Helvetica-BoldOblique.afm.gz"))
  ps_nms  <- c("ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT")
  afm_tmp <- vapply(seq_along(afm_src), function(i) {
    ln <- readLines(gzfile(afm_src[i]))
    ln <- sub("^FontName .*", paste("FontName", ps_nms[i]), ln)
    tf <- tempfile(pattern = paste0("arial_afm_", i, "_"), fileext = ".afm")
    writeLines(ln, tf)
    tf
  }, character(1))
  grDevices::pdfFonts(Arial = grDevices::Type1Font("Arial", afm_tmp))
})
source(file.path(POTATO_CODE, "shared", "lean_6row_kit.R"))

embed_arial_truetype_pdf <- function(pdf_path) {
  py_script <- "
import re, sys, zlib, pathlib
pdf_path = sys.argv[1]
ttf_files = {
    b'ArialMT':            '/System/Library/Fonts/Supplemental/Arial.ttf',
    b'Arial-BoldMT':       '/System/Library/Fonts/Supplemental/Arial Bold.ttf',
    b'Arial-ItalicMT':     '/System/Library/Fonts/Supplemental/Arial Italic.ttf',
    b'Arial-BoldItalicMT': '/System/Library/Fonts/Supplemental/Arial Bold Italic.ttf',
}
p = pathlib.Path(pdf_path)
data = p.read_bytes()
xm = re.search(rb'\\nxref\\r?\\n0 (\\d+)\\r?\\n((?:\\d{10} \\d{5} [fn] \\r?\\n)+)', data)
if not xm:
    sys.exit(0)
n_orig = int(xm.group(1))
entries = xm.group(2).splitlines()
offs = {oid: int(entries[oid][:10]) for oid in range(1, n_orig) if entries[oid].strip().endswith(b'n')}
body = data[:xm.start() + 1]
trailer_part = data[xm.end():]
next_id = n_orig
extra = bytearray()
replaced = 0
for ps, ttf_p in ttf_files.items():
    tp = pathlib.Path(ttf_p)
    if not tp.exists():
        continue
    f_pat = re.compile(rb'(\\d+ 0 obj\\r?\\n<< /Type /Font )/Subtype /Type1( /Name /F\\d+ /BaseFont /' + re.escape(ps) + rb'\\b.*?>>\\r?\\nendobj)', re.S)
    fm = f_pat.search(body)
    if not fm:
        continue
    new_f = fm.group(1) + b'/Subtype /TrueType' + fm.group(2)
    delta1 = len(new_f) - (fm.end() - fm.start())
    pos1 = fm.start()
    body = body[:pos1] + new_f + body[fm.end():]
    for k in offs:
        if offs[k] > pos1:
            offs[k] += delta1
    fd_pat = re.compile(rb'(\\d+ 0 obj\\s*<<\\s*/Type /FontDescriptor\\s*/FontName /' + re.escape(ps) + rb'\\b.*?)(>>\\r?\\nendobj)', re.S)
    fdm = fd_pat.search(body)
    if not fdm:
        continue
    ff_id = next_id; next_id += 1
    new_fd = fdm.group(1) + (b' /FontFile2 %d 0 R\\n' % ff_id) + fdm.group(2)
    delta2 = len(new_fd) - (fdm.end() - fdm.start())
    pos2 = fdm.start()
    body = body[:pos2] + new_fd + body[fdm.end():]
    for k in offs:
        if offs[k] > pos2:
            offs[k] += delta2
    ttf_raw = tp.read_bytes()
    ttf_cmp = zlib.compress(ttf_raw, 9)
    chunk = (b'%d 0 obj\\n<< /Length %d /Length1 %d /Filter /FlateDecode >>\\nstream\\n' % (ff_id, len(ttf_cmp), len(ttf_raw))) + ttf_cmp + b'\\nendstream\\nendobj\\n'
    offs[ff_id] = -(1 + len(extra))
    extra += chunk
    replaced += 1
if replaced:
    blen = len(body)
    for k, v in list(offs.items()):
        if v < 0:
            offs[k] = blen + (-v - 1)
    full_body = body + bytes(extra)
    xref_off = len(full_body)
    max_id = next_id - 1
    xlines = [b'xref\\n0 %d\\n0000000000 65535 f \\n' % (max_id + 1)]
    for oid in range(1, max_id + 1):
        xlines.append((b'%010d 00000 n \\n' % offs[oid]) if oid in offs else b'0000000000 65535 f \\n')
    rm = re.search(rb'/Root \\d+ 0 R', trailer_part)
    im = re.search(rb'/Info \\d+ 0 R', trailer_part)
    tr = b'trailer\\n<< /Size %d %s %s >>\\nstartxref\\n%d\\n%%%%EOF\\n' % (max_id + 1, rm.group(0), im.group(0) if im else b'', xref_off)
    p.write_bytes(full_body + b''.join(xlines) + tr)
"
  tf_py <- tempfile(pattern = "embed_arial_", fileext = ".py")
  on.exit(unlink(tf_py), add = TRUE)
  writeLines(py_script, tf_py)
  system2("python3", c(tf_py, pdf_path))
}

.orig_save3_atomic <- save3_atomic
save3_atomic <- function(p, stem, w, h, dpi = 600) {
  .orig_save3_atomic(p, stem, w = w, h = h, dpi = dpi)
  pdf_out <- paste0(stem, ".pdf")
  if (file.exists(pdf_out)) {
    t_pdf <- tempfile(pattern = "lean_emb_", fileext = ".pdf")
    if (file.copy(pdf_out, t_pdf, overwrite = TRUE)) {
      tryCatch({
        embed_arial_truetype_pdf(t_pdf)
        file.copy(t_pdf, pdf_out, overwrite = TRUE)
      }, error = function(e) NULL)
      unlink(t_pdf)
    }
  }
}
source(file.path(POTATO_CODE, "shared", "morandi_palette_kit.R"))
suppressPackageStartupMessages({
  library(RColorBrewer)
  library(scales)
  library(rhdf5)
  library(ggseqlogo)
})

DATA_ROOT  <- POTATO_DATA
RES_ROOT   <- POTATO_RES
SCRATCH_QA <- file.path(POTATO_QA, "qa_step3")

OUT_F3     <- file.path(RES_ROOT, "03_Fig3_三维基因组与边界")
DIR_CACHE3 <- file.path(OUT_F3, "缓存")
DIR_PLOT3  <- file.path(OUT_F3, "图")
ARCH_PLOT3 <- file.path(OUT_F3, "_archive_pre_ppt_replot")

if (dir.exists(DIR_PLOT3) && !dir.exists(ARCH_PLOT3)) {
  dir.create(ARCH_PLOT3, recursive = TRUE, showWarnings = FALSE)
  file.copy(list.files(DIR_PLOT3, full.names = TRUE), ARCH_PLOT3, recursive = TRUE, overwrite = FALSE)
}
backup_pre_morandi(DIR_PLOT3, OUT_F3)

DIR_SA_F3_G <- file.path(RES_ROOT, "单图_自然比例_手动拼版/Fig3")
DIR_SA_F3_L <- file.path(DIR_PLOT3, "单图_自然比例_手动拼版")
DIR_SA_S3_G <- file.path(RES_ROOT, "单图_自然比例_手动拼版/FigS3")
DIR_SA_S3_L <- file.path(DIR_PLOT3, "单图_自然比例_手动拼版_FigS3")

for (d in c(DIR_SA_F3_G, DIR_SA_F3_L, DIR_SA_S3_G, DIR_SA_S3_L)) {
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
save_f3 <- mk_dual_saver(DIR_SA_F3_G, DIR_SA_F3_L)
save_s3 <- mk_dual_saver(DIR_SA_S3_G, DIR_SA_S3_L)

dat <- readRDS(file.path(DIR_CACHE3, "fig3_all_data.rds"))
lit <- readRDS(file.path(RES_ROOT, "00_ChIPseeker_注释/缓存/lit_inspired_modules.rds"))

# 莫兰迪统一配色（按用户确认：Fig. 3a/3i/S3a Hi-C 接触矩阵与 3k ACGT 序列 Logo 保持生信传统高对比色）
COL_A056      <- COL_A056_MOR
COL_RB        <- COL_RB_MOR
COL_CONS      <- COL_CONS_MOR # 莫兰迪鼠尾草灰绿
COL_BLUE_HR   <- "#6B88A2"    # 莫兰迪雾灰石板蓝 (Compartment B / DDI)
COL_AMBER_HR  <- COL_OCHRE_MOR# 莫兰迪燕麦暖驼金 (PPI)
COL_VIOL_A056 <- COL_CONS_MOR # A056 TAD 小提琴鼠尾草灰绿
COL_VIOL_RB   <- "#C98E73"    # RB TAD 小提琴莫兰迪蜜桃陶土
COL_PC_POS    <- "#B8332A"    # 保留原稿 Fig. 2A 顶部 PC1>0 砖红
COL_PC_NEG    <- "#2B5C8F"    # 保留原稿 Fig. 2A 顶部 PC1<0 宝蓝
COL_BORDER    <- COL_BORDER_MOR
COL_RING      <- COL_RING_MOR
PAL_GENO      <- c("A056" = COL_A056, "RB" = COL_RB)

# 保留原稿 image2 A / image8 Log1p(ICE) 经典蓝-冰蓝-鹅黄-橘红-深酒红色盘 (Fig. 3a & Fig. S3a)
PAL_ICE_HR    <- c("#2B5C8F", "#6BAED6", "#E0F3F8", "#FFF7BC", "#FDAE61", "#D73027", "#8B0000")
# TAD 局部热图保留原稿鲜明渐变 (PAL_TAD_ORIG)，APA 与 deepTools 热图统一为莫兰迪色阶
PAL_RED_TAD   <- c("#FFFFFF", "#FFF5F0", "#FEE0D2", "#FC9272", "#EF3B2C", "#CB181D", "#99000D")
PAL_APA_RED   <- PAL_APA_MOR
BLUE_HM_HR    <- BLUE_HM_MOR
PW_ZERO       <- plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0, "mm")))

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
# 从 100-kb .cool 直接构建全 12 条染色体的原稿同款 Log1p(ICE) 矩阵 (供 Fig. 3a 与 Fig. S3a 使用)
# ==============================================================================
load_100kb_log1p_ice <- function(cool_path) {
  b <- as.data.table(rhdf5::h5read(cool_path, "bins"))
  p <- as.data.table(rhdf5::h5read(cool_path, "pixels"))
  rhdf5::h5closeAll()
  b[, `:=`(chrom = as.character(chrom), id = .I - 1L)]
  med_w2 <- median(b$weight[!is.na(b$weight) & b$weight > 0])^2
  out <- list()
  for (ch in sprintf("A157_chr%02d", 1:12)) {
    sb <- b[chrom == ch]
    id0 <- min(sb$id); nb <- nrow(sb)
    sp <- p[bin1_id >= id0 & bin1_id < id0 + nb & bin2_id >= id0 & bin2_id < id0 + nb]
    w1 <- sb$weight[sp$bin1_id - id0 + 1L]
    w2 <- sb$weight[sp$bin2_id - id0 + 1L]
    ice_cnt <- sp$count * (w1 * w2) / med_w2
    ok <- !is.na(ice_cnt) & ice_cnt > 0
    i1 <- sp$bin1_id[ok] - id0 + 1L
    i2 <- sp$bin2_id[ok] - id0 + 1L
    lv <- log1p(ice_cnt[ok])
    # 压缩至 <=150x150 网格使矢量/栅格文件极速清爽
    M <- matrix(0, nb, nb)
    M[cbind(i1, i2)] <- lv; M[cbind(i2, i1)] <- lv
    na_rows <- is.na(sb$weight) | sb$weight <= 0
    M[na_rows, ] <- NA_real_; M[, na_rows] <- NA_real_
    out[[ch]] <- list(mids = (sb$start + sb$end) / 2e6, max_mb = max(sb$end) / 1e6, mat = M)
  }
  out
}

ice_A056 <- load_100kb_log1p_ice(file.path(DATA_ROOT, "03_HiC_0d_fixed/compartment_100kb/HiA056-0d.100000.cool"))
ice_RB   <- load_100kb_log1p_ice(file.path(DATA_ROOT, "03_HiC_0d_fixed/compartment_100kb/HiRB-0d.100000.cool"))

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

# ==============================================================================
# Row 1 (a | b | c): 原稿 image2 A Log1p(ICE) 棋盘格+红蓝PC1 | image7 A 重复相关性 | P(s)
# ==============================================================================
make_plaid_unit <- function(chr_nm, geno_nm, show_ylab = FALSE, show_bar = FALSE, bpt = 5.4, standalone = FALSE) {
  sub_c <- copy(dat$comp_dt[chr == chr_nm])
  sub_c[, `:=`(mid_Mb = (start + end) / 2e6, pc_val = get(paste0("PC_", geno_nm)))]
  sub_c[, ab := fifelse(pc_val >= 0, "A", "B")]
  ice_obj <- if (geno_nm == "A056") ice_A056[[chr_nm]] else ice_RB[[chr_nm]]
  max_mb  <- ice_obj$max_mb

  p_pc <- ggplot(sub_c[!is.na(pc_val)], aes(x = mid_Mb, y = pc_val, fill = ab)) +
    geom_col(width = 0.11) +
    geom_hline(yintercept = 0, colour = COL_RING, linewidth = 0.20) +
    scale_fill_manual(values = c("A" = COL_PC_POS, "B" = COL_PC_NEG), guide = "none") +
    scale_x_continuous(limits = c(0, max_mb), expand = c(0, 0)) +
    scale_y_continuous(breaks = c(-2, 2), limits = c(-2.7, 2.7)) +
    theme_lean(bpt, frame = FALSE) +
    theme(axis.line.x = element_blank(),
          axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title = element_blank(),
          axis.text.y = if (show_ylab) element_text(size = 5.2) else element_blank(),
          axis.ticks.y = if (show_ylab) element_line(linewidth = 0.22) else element_blank(),
          axis.line.y = if (show_ylab) element_line(linewidth = 0.24, colour = COL_RING) else element_blank(),
          plot.title = element_text(size = bpt + 0.2, face = "bold", hjust = 0.5, margin = margin(b = 0.5, unit = "mm")),
          plot.margin = margin(0.7, 0.5, 0.1, 0.5, "mm")) +
    labs(title = sprintf("%s %s", sub("^A157_chr", "Chr", chr_nm), ifelse(geno_nm == "A056", "(A056)", "(RB)")))

  rmat <- ice_obj$mat
  n <- nrow(rmat); mids <- ice_obj$mids
  vals <- as.vector(rmat)
  vals[!is.na(vals) & vals < 0.25] <- 0.25
  vals[!is.na(vals) & vals > 2.35] <- 2.35
  hm_dt <- data.table(x = rep(mids, each = n), y = rep(mids, times = n), v = vals)

  p_mat <- ggplot(hm_dt, aes(x = x, y = y, fill = v)) +
    geom_raster() +
    scale_fill_gradientn(
      colours = PAL_ICE_HR, limits = c(0.25, 2.35), breaks = c(0.5, 1.4, 2.3), oob = scales::squish,
      na.value = "#FFFFFF", name = "Log1p\n(ICE)",
      guide = if (show_bar) guide_colorbar(barwidth = unit(1.3, "mm"), barheight = unit(if (standalone) 18 else 14, "mm"),
                                           frame.colour = COL_RING, frame.linewidth = 0.26, ticks.colour = COL_RING) else "none"
    ) +
    scale_x_continuous(limits = c(0, max_mb), breaks = seq(0, 80, 25), expand = c(0, 0)) +
    scale_y_reverse(limits = c(max_mb, 0), breaks = seq(0, 80, 25), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.34),
          axis.title.y = if (standalone && show_ylab) element_text(size = 5.3) else element_blank(),
          axis.text.x = element_text(size = 5.2),
          axis.text.y = if (show_ylab) element_text(size = 5.2) else element_blank(),
          axis.ticks.y = if (show_ylab) element_line(linewidth = 0.22) else element_blank(),
          legend.margin = margin(l = -0.2, unit = "mm"),
          plot.margin = margin(0.2, 0.5, 0.8, 0.5, "mm")) +
    labs(x = "Mb", y = if (standalone && show_ylab) "Position (Mb)" else NULL)
  if (standalone) p_mat <- p_mat + coord_fixed()
  (p_pc / p_mat) + plot_layout(heights = c(0.24, 1.0)) + PW_ZERO
}

p3a <- (make_plaid_unit("A157_chr01", "A056", TRUE,  FALSE) |
        make_plaid_unit("A157_chr01", "RB",   FALSE, FALSE) |
        make_plaid_unit("A157_chr09", "A056", TRUE,  FALSE) |
        make_plaid_unit("A157_chr09", "RB",   FALSE, TRUE)) +
       plot_layout(widths = c(1.02, 0.96, 1.02, 1.15)) + PW_ZERO

cm_dt <- as.data.table(as.table(dat$cor_hic))
setnames(cm_dt, c("s1", "s2", "r"))
s_ord <- c("A056_0d_rep1", "A056_0d_rep2", "A056_0d_rep3", "RB_0d_rep1", "RB_0d_rep2", "RB_0d_rep3")
s_lbl <- c("2x-1", "2x-2", "2x-3", "4x-1", "4x-2", "4x-3")
cm_dt[, `:=`(s1 = factor(s1, levels = s_ord, labels = s_lbl),
             s2 = factor(s2, levels = rev(s_ord), labels = rev(s_lbl)))]

# 莫兰迪灰紫蓝-燕麦米-豆沙陶土相关性色阶
PAL_COR_HR <- PAL_COR_MOR

mk_p3b <- function(bpt = 5.4, standalone = FALSE) {
  ggplot(cm_dt, aes(x = s1, y = s2, fill = r)) +
    geom_tile(colour = "white", linewidth = 0.32) +
    geom_text(aes(label = sprintf("%.2f", r)),
              size = (if (standalone) 5.6 else 5.2) / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    scale_fill_gradientn(
      colours = PAL_COR_HR, limits = c(0.76, 1.00), breaks = c(0.8, 0.9, 1.0), name = "r",
      guide = guide_colorbar(barwidth = unit(if (standalone) 1.6 else 1.2, "mm"),
                             barheight = unit(if (standalone) 20 else 15, "mm"),
                             frame.colour = COL_RING, frame.linewidth = 0.26, ticks.colour = COL_RING)
    ) +
    coord_fixed(expand = FALSE) +
    theme_lean(bpt) +
    theme(axis.text.x = element_text(size = 5.2, face = "bold"),
          axis.text.y = element_text(size = 5.2, face = "bold"),
          legend.position = "right", legend.margin = margin(l = -0.2, unit = "mm")) +
    labs(title = "Hi-C replicate r", x = "Library", y = NULL)
}

mk_p3c <- function(bpt = 5.4) {
  ggplot(dat$ps_curve, aes(x = dist_bp, y = mean_prob, colour = genotype)) +
    geom_line(linewidth = 0.66, key_glyph = "path") +
    scale_x_log10(breaks = c(2e4, 2e5, 2e6, 2e7), labels = c("20k", "0.2M", "2M", "20M")) +
    scale_y_log10() +
    scale_colour_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.76, 0.86)) +
    labs(title = "Contact decay P(s)", x = "Distance s (bp)", y = "Contact P(s)")
}
p3b <- mk_p3b(5.4, FALSE); p3c <- mk_p3c(5.4)

# ==============================================================================
# Row 2 (d | e | f | g): 原稿 image2 B 区室比例 | Saddle | image2 C 四象限 PC1 | DEG & H3K27ac
# ==============================================================================
cp <- copy(dat$comp_prop)[, compartment := factor(compartment, levels = c("Compartment A", "Compartment B"))]
setorder(cp, genotype, compartment)

mk_p3d <- function(bpt = 5.4) {
  ggplot(cp, aes(x = genotype, y = pct, fill = compartment)) +
    geom_col(width = 0.64, colour = COL_RING, linewidth = 0.22) +
    geom_text(aes(label = sprintf("%.1f%%", pct), group = compartment), position = position_stack(vjust = 0.5),
              size = 5.2 / .pt, colour = "white", fontface = "bold", family = "Arial") +
    scale_fill_manual(values = c("Compartment A" = COL_CONS, "Compartment B" = COL_BLUE_HR),
                      labels = c("Compartment A" = "A", "Compartment B" = "B"), name = NULL) +
    scale_x_discrete(labels = c("A056" = "A056", "RB" = "RB"), expand = expansion(add = 0.52)) +
    scale_y_continuous(limits = c(0, 115), breaks = seq(0, 100, 50), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.50, 0.93), legend.direction = "horizontal",
          legend.key.size = unit(1.5, "mm")) +
    labs(title = "A/B ratio", x = "Genotype", y = "Genome (%)")
}

make_saddle_panel <- function(sad_obj, g_lbl, eq_val, show_bar = FALSE, bpt = 5.4, standalone = FALSE) {
  dt_s <- copy(sad_obj$dt); nq <- max(dt_s$q1)
  dt_s[, z := pmax(-0.32, pmin(0.42, mean_r))]
  ggplot(dt_s, aes(x = q1, y = q2, fill = z)) +
    geom_raster(interpolate = TRUE) +
    annotate("text", x = 3.8,      y = 3.8,      label = "BB", size = 5.2 / .pt, fontface = "bold", colour = "white", family = "Arial") +
    annotate("text", x = nq - 2.8, y = nq - 2.8, label = "AA", size = 5.2 / .pt, fontface = "bold", colour = "white", family = "Arial") +
    annotate("text", x = nq - 3.0, y = 3.8,      label = "BA", size = 5.2 / .pt, fontface = "bold", colour = "#496780", family = "Arial") +
    annotate("text", x = 3.8,      y = nq - 2.8, label = "AB", size = 5.2 / .pt, fontface = "bold", colour = "#496780", family = "Arial") +
    scale_fill_gradientn(
      colours = DIV_COLS_LEAN, limits = c(-0.32, 0.42), name = "r(O/E)",
      guide = if (show_bar) guide_colorbar(barwidth = unit(1.3, "mm"), barheight = unit(if (standalone) 20 else 15, "mm"),
                                           frame.colour = COL_RING, frame.linewidth = 0.26, ticks.colour = COL_RING) else "none"
    ) +
    scale_x_continuous(breaks = c(3, nq / 2, nq - 2), labels = c("B", "PC1", "A"), expand = c(0, 0)) +
    scale_y_reverse(breaks = c(3, nq / 2, nq - 2), labels = c("B", "", "A"), expand = c(0, 0)) +
    coord_fixed(expand = FALSE) +
    theme_lean(bpt) +
    theme(axis.title.y = if (standalone) element_text(size = 5.5) else element_blank(),
          axis.text = element_text(size = 5.2, face = "bold"),
          legend.margin = margin(l = -0.2, unit = "mm")) +
    labs(title = sprintf("%s (eq33M %.2f)", g_lbl, eq_val), x = "Quantiles (B->A)",
         y = if (standalone) "Quantiles (B->A)" else NULL)
}
p3e <- (make_saddle_panel(lit$saddle_A056, "2x", 0.28, FALSE) |
        make_saddle_panel(lit$saddle_RB,   "4x", 0.37, TRUE)) + plot_layout(widths = c(1.0, 1.15)) + PW_ZERO

# 100% 复刻原稿 image2 C 四象限配色与文字标注
cs_valid <- copy(dat$comp_dt[!is.na(PC_A056) & !is.na(PC_RB)])
cs_valid[, quad_hr := fcase(
  PC_A056 >= 0 & PC_RB >= 0, "A",
  PC_A056 <  0 & PC_RB <  0, "B",
  PC_A056 <  0 & PC_RB >= 0, "B_to_A",
  default = "A_to_B"
)]
r_comp  <- cor(cs_valid$PC_A056, cs_valid$PC_RB)
pct_b2a <- dat$comp_sw_sum[switch_class == "B to A", pct]
pct_a2b <- dat$comp_sw_sum[switch_class == "A to B", pct]

mk_p3f <- function(bpt = 5.4, standalone = FALSE) {
  ggplot(cs_valid, aes(x = PC_A056, y = PC_RB, colour = quad_hr)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "#52525B", linewidth = 0.26) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "#52525B", linewidth = 0.26) +
    geom_point(size = 0.44, alpha = 0.62, shape = 16, stroke = 0) +
    annotate("text", x =  0.45, y =  2.25, label = "A", size = 5.4 / .pt, colour = COL_CONS, fontface = "bold", family = "Arial") +
    annotate("text", x = -0.45, y = -2.25, label = "B", size = 5.4 / .pt, colour = "#4B5D6E", fontface = "bold", family = "Arial") +
    annotate("text", x = -2.52, y =  2.22, label = sprintf("B->A\n%.1f%%", pct_b2a), lineheight = 0.88,
             size = 5.2 / .pt, colour = "#5B7C99", fontface = "bold", hjust = 0, family = "Arial") +
    annotate("text", x =  2.52, y = -2.10, label = sprintf("A->B\n%.1f%%", pct_a2b), lineheight = 0.88,
             size = 5.2 / .pt, colour = "#B88655", fontface = "bold", hjust = 1, family = "Arial") +
    scale_colour_manual(
      values = c("A" = COL_CONS, "B" = "#4B5D6E", "B_to_A" = "#96AFC2", "A_to_B" = "#D4AE82"),
      guide = "none"
    ) +
    coord_fixed(xlim = c(-2.68, 2.68), ylim = c(-2.68, 2.68), expand = FALSE) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.36)) +
    labs(title = sprintf("Comp. score (r=%.2f)", r_comp), x = "PC1 in A056 (2x)", y = "PC1 in RB (4x)")
}

lq_dt <- copy(lit$lq2_asym)
if (!"dom_short" %in% names(lq_dt)) {
  dom_map <- c("Stable Active" = "A", "Opening (B -> A)" = "B>A",
               "Compaction (A -> B)" = "A>B", "Stable Inactive" = "B",
               "Stable\nActive" = "A", "Opening\n(B -> A)" = "B>A",
               "Compaction\n(A -> B)" = "A>B", "Stable\nInactive" = "B")
  lq_dt[, dom_short := dom_map[dom_trans]]
}
lq_dt[, dom_short := factor(dom_short, levels = c("A", "B>A", "A>B", "B"))]
lq_long <- rbindlist(list(
  lq_dt[, .(dom_short, dir = "RB-up",   val =  pct_up, lbl = sprintf("%.1f", pct_up))],
  lq_dt[, .(dom_short, dir = "RB-down", val = -pct_dn, lbl = sprintf("%.1f", pct_dn))]
))

mk_p3g_asym <- function(bpt = 5.4) {
  ggplot(lq_long, aes(x = dom_short, y = val, fill = dir)) +
    geom_col(width = 0.48, colour = COL_RING, linewidth = 0.22) +
    geom_hline(yintercept = 0, colour = COL_RING, linewidth = 0.26) +
    geom_text(data = lq_long[val > 0], aes(y = val + 2.0, label = lbl), size = 5.2 / .pt, fontface = "bold", colour = COL_RB, family = "Arial") +
    geom_text(data = lq_long[val < 0], aes(y = val - 2.2, label = lbl), size = 5.2 / .pt, fontface = "bold", colour = COL_A056, family = "Arial") +
    scale_fill_manual(values = c("RB-up" = COL_RB, "RB-down" = COL_A056),
                      labels = c("RB-up" = "4x", "RB-down" = "2x"), name = NULL) +
    scale_x_discrete(expand = expansion(add = 0.46)) +
    scale_y_continuous(limits = c(-27.5, 34.5), breaks = c(-20, 0, 20), labels = function(x) paste0(abs(x), "%"), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.52, 0.92), legend.direction = "horizontal",
          legend.key.size = unit(1.4, "mm"),
          plot.margin = margin(0.9, 0.6, 0.8, 0.6, "mm")) +
    labs(title = "DEG bias (%)", x = "Transition", y = "DEGs (%)")
}

ccb <- copy(lit$comp_chrom_box[switch_class %in% c("Conserved A", "B to A", "A to B", "Conserved B") & assay == "H3K27ac"])
sw_s_map <- c("Conserved A" = "A", "B to A" = "B>A", "A to B" = "A>B", "Conserved B" = "B")
ccb[, sw_s := factor(sw_s_map[switch_class], levels = c("A", "B>A", "A>B", "B"))]

mk_p3g_box <- function(bpt = 5.4) {
  ggplot(ccb, aes(x = sw_s, y = val, fill = genotype)) +
    geom_boxplot(width = 0.50, position = position_dodge(0.58), outlier.shape = NA, colour = COL_RING, linewidth = 0.22, alpha = 0.88) +
    coord_cartesian(ylim = c(-4.75, 6.55)) +
    scale_x_discrete(expand = expansion(add = 0.46)) +
    scale_y_continuous(breaks = c(-3, 0, 3, 6)) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.61, 0.92), legend.direction = "horizontal",
          legend.key.size = unit(1.4, "mm"),
          plot.margin = margin(0.9, 0.6, 0.8, 0.5, "mm")) +
    labs(title = "Comp. H3K27ac", x = "Class", y = "log2(CRE sig.)")
}

p3d <- mk_p3d(5.4); p3f <- mk_p3f(5.4, FALSE)
p3g <- (mk_p3g_asym(5.4) | mk_p3g_box(5.4)) + plot_layout(widths = c(1.04, 1.04)) + PW_ZERO

# ==============================================================================
# Row 3 (h | i): 原稿 image2 D/E 接触类型+青绿/珊瑚橙 TAD 小提琴 | image2 F 鲜红-纯白镜像 TAD
# ==============================================================================
pp <- copy(dat$ppi_prop)[, pct := 100 * N / sum(N), by = genotype][, `:=`(
  loop_type = factor(loop_type, levels = c("DDI", "PDI", "PPI")),
  txt_col   = ifelse(loop_type == "PPI", COL_RING, "white")
)]
setorder(pp, genotype, loop_type)
dom_cnt <- dat$domains[, .N, by = genotype]
bnd_cnt <- dat$boundaries[, .N, by = genotype]
PAL_VIOL_HR <- c("A056" = COL_VIOL_A056, "RB" = COL_VIOL_RB)

mk_p3h_1 <- function(bpt = 5.4) {
  ggplot(pp, aes(x = genotype, y = pct, fill = loop_type)) +
    geom_col(width = 0.60, colour = COL_RING, linewidth = 0.22) +
    geom_text(aes(label = sprintf("%.1f%%", pct), colour = txt_col, group = loop_type),
              position = position_stack(vjust = 0.5),
              size = 5.2 / .pt, fontface = "bold", family = "Arial", show.legend = FALSE) +
    scale_colour_identity() +
    scale_fill_manual(values = c("DDI" = COL_BLUE_HR, "PDI" = COL_CONS, "PPI" = COL_AMBER_HR), name = NULL) +
    scale_x_discrete(labels = c("A056" = "A056", "RB" = "RB"), expand = expansion(add = 0.54)) +
    scale_y_continuous(limits = c(0, 122), breaks = seq(0, 100, 25), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.50, 0.93), legend.direction = "horizontal",
          legend.key.size = unit(1.45, "mm"), legend.key.spacing.x = unit(0.35, "mm")) +
    labs(title = "Contact classes", x = "Genotype", y = "Percentage (%)")
}

mk_p3h_2 <- function(bpt = 5.4) {
  ggplot(dat$domains, aes(x = genotype, y = log10_size, fill = genotype)) +
    geom_violin(trim = FALSE, alpha = 0.90, colour = COL_RING, linewidth = 0.24) +
    geom_boxplot(width = 0.13, fill = COL_RING, outlier.shape = NA, colour = COL_RING, linewidth = 0.22) +
    stat_summary(fun = median, geom = "point", colour = "white", size = 0.85) +
    annotate("text", x = 1.5, y = 6.76,
             label = sprintf("n=%s | %s\nP = 0.0044 (**)",
                             comma(dom_cnt[genotype == "A056", N]),
                             comma(dom_cnt[genotype == "RB", N])),
             size = 5.2 / .pt, lineheight = 0.90, fontface = "bold", colour = COL_RING, family = "Arial") +
    scale_fill_manual(values = PAL_VIOL_HR, guide = "none") +
    scale_x_discrete(labels = c("A056" = "A056", "RB" = "RB")) +
    scale_y_continuous(breaks = c(5.0, 5.5, 6.0, 6.5), expand = c(0, 0)) +
    coord_cartesian(ylim = c(4.58, 6.98)) +
    theme_lean(bpt) +
    labs(title = "Size of TADs", x = "Genotype", y = "log10(bp)")
}

mk_p3h_3 <- function(bpt = 5.4) {
  ggplot(dat$boundaries, aes(x = genotype, y = ins_z, fill = genotype)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "#A1A1AA", linewidth = 0.24) +
    geom_violin(trim = FALSE, alpha = 0.90, colour = COL_RING, linewidth = 0.24) +
    geom_boxplot(width = 0.13, fill = COL_RING, outlier.shape = NA, colour = COL_RING, linewidth = 0.22) +
    stat_summary(fun = median, geom = "point", colour = "white", size = 0.85) +
    annotate("text", x = 1.5, y = 2.86,
             label = sprintf("n=%s | %s\nP < 1e-16 (***)",
                             comma(bnd_cnt[genotype == "A056", N]),
                             comma(bnd_cnt[genotype == "RB", N])),
             size = 5.2 / .pt, lineheight = 0.90, fontface = "bold", colour = COL_RING, family = "Arial") +
    scale_fill_manual(values = PAL_VIOL_HR, guide = "none") +
    scale_x_discrete(labels = c("A056" = "A056", "RB" = "RB")) +
    scale_y_continuous(breaks = c(-2, -1, 0, 1, 2), expand = c(0, 0)) +
    coord_cartesian(ylim = c(-2.85, 3.38)) +
    theme_lean(bpt) +
    labs(title = "Boundary ins.", x = "Genotype", y = "Insulation Z")
}
p3h <- (mk_p3h_1(5.4) | mk_p3h_2(5.4) | mk_p3h_3(5.4)) + plot_layout(widths = c(1.06, 1.00, 1.02)) + PW_ZERO

# 复刻用户指定参考图 g + h 左右双联版式 (Chr03: 24.65 - 25.80 Mb, 10-kb 真 45° O/E 金字塔 + 4x-2x 差异金字塔 + 45° 条带框 + 1D 轨道 + 基因结构)
# 采用单画布 coord_fixed(ratio = 1) 统一坐标空间，从数学上保证 45.00° 零压扁、上下横轴 0.00 mm 像素级对齐、纯矢量矩形色条零倒置
make_fig3i_stripe_pair <- function(bpt = 5.4) {
  sb   <- dat$fig3i_stripe_locus
  meta <- sb$meta
  st_m <- meta$st_mb
  en_m <- meta$en_mb
  hw   <- meta$res_bp / 2e6
  tri  <- copy(sb$tri_dt)
  bxs  <- copy(sb$stripe_boxes)
  s1d  <- copy(sb$stripe_1d)
  a1d  <- copy(sb$atac_1d)
  gns  <- copy(sb$genes)
  exs  <- copy(sb$exons)

  # 左图暖白-浅金-琥珀橙-深酒红高对比色盘；右图带 0 值纯白死区的蓝-白-红对称发散色盘（彻底消融背景微弱散粒噪点）
  PAL_OE_REF   <- c("#FFFDF9", "#FCE6B2", "#F5A642", "#D94E1F", "#6B0F0C")
  PAL_DIFF_REF <- c("#1E40AF", "#60A5FA", "#F8FAFC", "#FFFFFF", "#FFF8F6", "#F87171", "#B91C1C")
  VAL_DIFF_REF <- c(0.00, 0.25, 0.44, 0.50, 0.56, 0.75, 1.00)

  map_hex_oe <- function(v, vmin, vmax) {
    u <- (pmin(vmax, pmax(vmin, v)) - vmin) / (vmax - vmin)
    u[!is.finite(u)] <- 0
    scales::gradient_n_pal(PAL_OE_REF)(u)
  }
  map_hex_diff <- function(v, vmin, vmax) {
    u <- (pmin(vmax, pmax(vmin, v)) - vmin) / (vmax - vmin)
    u[!is.finite(u)] <- 0.5
    scales::gradient_n_pal(PAL_DIFF_REF, values = VAL_DIFF_REF)(u)
  }

  vmax_oe   <- 4.0
  vmax_diff <- 2.0
  diff_col  <- if ("diff_vis" %in% names(tri)) tri$diff_vis else tri$diff_RB_minus_A056
  id_v <- seq_len(nrow(tri))
  poly_dt <- data.table(
    id       = rep(id_v, each = 4L),
    x        = as.vector(rbind(tri$xm - hw, tri$xm, tri$xm + hw, tri$xm)),
    y        = as.vector(rbind(tri$yd, tri$yd + hw, tri$yd, pmax(0, tri$yd - hw))),
    fill_oe  = rep(map_hex_oe(tri$oe_RB, 0, vmax_oe), each = 4L),
    fill_dif = rep(map_hex_diff(diff_col, -vmax_diff, vmax_diff), each = 4L)
  )

  # 过滤 <1.8 kb 碎片假基因，对多外显子真实基因赋予最小示意展宽 (28 kb) 使水平内含子主干线、外显子块与转录方向箭头清晰可辨
  g_keep <- copy(gns)[(end - start) >= 1800L | gene_id %in% c("A157_03G008650", "A157_03G008620", "A157_03G008630")]
  g_keep[, `:=`(
    raw_x0 = start / 1e6,
    raw_x1 = end / 1e6,
    mid_x  = (start + end) / 2e6,
    is_key = gene_id %in% c("A157_03G008650", "A157_03G008620", "A157_03G008630"),
    y_g    = fifelse(strand == "+", -0.464, -0.524)
  )]
  MIN_SPAN <- 0.028
  g_keep[, span_vis := pmax(raw_x1 - raw_x0, MIN_SPAN)]
  g_keep[, `:=`(
    x0 = pmax(st_m + 0.004, mid_x - span_vis / 2),
    x1 = pmin(en_m - 0.004, mid_x + span_vis / 2)
  )]
  # 将真实外显子相对位置线性映射到示意主干 [x0, x1] 上并限制单外显子块宽，确保外显子之间露出清晰内含子水平连线
  exs_m <- merge(copy(exs), g_keep[, .(gene_id, raw_x0, raw_x1, x0, x1, y_g, is_key)], by = "gene_id")
  exs_m[, `:=`(
    rel_c = fifelse(raw_x1 > raw_x0, ((start / 1e6 + end / 1e6) / 2 - raw_x0) / (raw_x1 - raw_x0), 0.5),
    rel_w = fifelse(raw_x1 > raw_x0, (end - start) / 1e6 / (raw_x1 - raw_x0), 0.25)
  )]
  exs_m[, ex_c := x0 + rel_c * (x1 - x0)]
  exs_m[, ex_hw := pmin(0.0022, pmax(0.0011, 0.32 * rel_w * (x1 - x0)))]
  exs_m[, `:=`(ex0 = pmax(x0, ex_c - ex_hw), ex1 = pmin(x1, ex_c + ex_hw))]

  # 基因 3' 端微小方向箭头端点
  g_keep[, `:=`(
    arr_x0 = fifelse(strand == "+", x1 - 0.004, x0 + 0.004),
    arr_x1 = fifelse(strand == "+", x1 + 0.004, x0 - 0.004)
  )]

  build_half <- function(mode_side = c("oe", "diff")) {
    mode_side <- match.arg(mode_side)
    is_oe <- mode_side == "oe"
    p_use <- copy(poly_dt)[, fcol := if (is_oe) fill_oe else fill_dif]

    # 右上角纯矢量无缝矩形色条 (64 阶微重叠矩形，下移收紧高度为顶部标题预留充裕呼吸留白)
    n_cb <- 64L
    cb_y <- seq(0.205, 0.460, length.out = n_cb + 1L)
    cb_m <- (cb_y[-1L] + cb_y[-(n_cb + 1L)]) / 2
    cb_v <- if (is_oe) ((cb_m - 0.205) / 0.255) * vmax_oe else (((cb_m - 0.205) / 0.255) * 2 - 1) * vmax_diff
    cb_dt <- data.table(
      xmin = 25.692, xmax = 25.724,
      ymin = cb_y[-(n_cb + 1L)],
      ymax = fifelse(seq_len(n_cb) == n_cb, cb_y[-1L], cb_y[-1L] + 0.0015),
      fcol = if (is_oe) map_hex_oe(cb_v, 0, vmax_oe) else map_hex_diff(cb_v, -vmax_diff, vmax_diff)
    )
    cb_ticks <- data.table(
      y   = c(0.205, 0.3325, 0.460),
      lbl = if (is_oe) c("0", "2", "4") else c("-2", "0", "2")
    )

    # 一维信号轨道映射至 y in [-0.292, -0.142] (高度 0.150 Mb)，上下与锚点标注及基因轨保持舒适间距
    y0_trk <- -0.292; y1_trk <- -0.142; h_trk <- y1_trk - y0_trk
    if (is_oe) {
      ym_1d <- max(0.4, ceiling(max(a1d$ATAC_RB, na.rm = TRUE) * 10.5) / 10)
      sp_a  <- stats::spline(a1d$pos_mb, a1d$ATAC_RB, n = 460L)
      ya_cl <- pmin(ym_1d, pmax(0, sp_a$y))
      ya_cl[sp_a$x < st_m | sp_a$x > en_m] <- 0
      trk_d <- data.table(x = pmin(en_m, pmax(st_m, sp_a$x)), y0 = y0_trk,
                          y = y0_trk + (ya_cl / ym_1d) * h_trk)
      trk_ttl     <- "4x ATAC-seq (CPM)"
      trk_top_lbl <- sprintf("%.1f", ym_1d)
      trk_fill    <- "#B85D4B"
      trk_line    <- "#9A4434"
    } else {
      ym_1d <- 1.8
      s_sub <- copy(s1d)
      s_sub[pos_mb >= meta$anc_right_mb - 0.012, stripe_diff := 0]
      sp_s  <- stats::spline(s_sub$pos_mb, s_sub$stripe_diff, n = 360L)
      ys_cl <- pmin(ym_1d, pmax(0, sp_s$y))
      ys_cl[sp_s$x >= meta$anc_right_mb - 0.010 | sp_s$x <= st_m + 0.010] <- 0
      trk_d <- data.table(x = pmin(en_m, pmax(st_m, sp_s$x)), y0 = y0_trk,
                          y = y0_trk + (ys_cl / ym_1d) * h_trk)
      trk_ttl     <- "Difference in highlighted stripe (4x - 2x)"
      trk_top_lbl <- "1.8"
      trk_fill    <- scales::alpha("#DC4C3E", 0.82)
      trk_line    <- "#991B1B"
    }

    x_brks <- c(24.8, 25.0, 25.2, 25.4, 25.6)
    sz_txt <- max(5.2, bpt) / .pt
    sz_sub <- 5.2 / .pt

    p_half <- ggplot() +
      # 0. 两处核心三维锚点的贯穿式浅灰纵向对齐虚线 (从三角底边直达底部基因轨)
      annotate("segment", x = c(meta$anc_left_mb, meta$anc_right_mb), xend = c(meta$anc_left_mb, meta$anc_right_mb),
               y = -0.004, yend = -0.538, linetype = "dotted", colour = "#A1A1AA", linewidth = 0.22) +
      # 1. 真 45° 金字塔底色与菱形像素网格
      annotate("polygon", x = c(st_m, (st_m + en_m) / 2, en_m), y = c(0, (en_m - st_m) / 2, 0),
               fill = if (is_oe) "#FFFDF9" else "#FFFFFF", colour = "#E4E4E7", linewidth = 0.20) +
      geom_polygon(data = p_use, aes(x = x, y = y, group = id), fill = p_use$fcol, colour = NA) +
      annotate("polygon", x = c(st_m - 0.04, st_m, (st_m + en_m) / 2, st_m - 0.04),
               y = c(0, 0, (en_m - st_m) / 2, (en_m - st_m) / 2 + 0.02), fill = "white", colour = NA) +
      annotate("polygon", x = c(en_m, en_m + 0.04, en_m + 0.04, (st_m + en_m) / 2),
               y = c(0, 0, (en_m - st_m) / 2 + 0.02, (en_m - st_m) / 2), fill = "white", colour = NA) +
      annotate("rect", xmin = st_m - 0.04, xmax = en_m + 0.04, ymin = -0.012, ymax = 0, fill = "white", colour = NA) +
      # 2. 单臂 45° 纤细深炭黑矩形框
      geom_path(data = bxs, aes(x = x, y = y, group = arm), colour = "#27272A", linewidth = 0.28, linejoin = "mitre") +
      # 3. 右上角纯矢量矩形色条
      geom_rect(data = cb_dt, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = cb_dt$fcol, colour = NA) +
      annotate("rect", xmin = 25.692, xmax = 25.724, ymin = 0.205, ymax = 0.460, fill = NA, colour = "#27272A", linewidth = 0.24) +
      geom_segment(data = cb_ticks, aes(x = 25.724, xend = 25.736, y = y, yend = y), colour = "#27272A", linewidth = 0.24) +
      geom_text(data = cb_ticks, aes(x = 25.744, y = y, label = lbl),
                hjust = 0, vjust = 0.5, size = sz_sub, fontface = "plain", colour = "#18181B", family = "Arial") +
      annotate("text", x = 25.718, y = 0.538, label = if (is_oe) "O/E" else "Diff. O/E",
               hjust = 0.5, vjust = 0.5, size = sz_sub, fontface = "plain", colour = "#18181B", family = "Arial") +
      # 4. 三角底边紧贴向上精致箭头与常规/斜体锚点名 (NTT TSS 居左对齐，右侧留白给弧形引线)
      annotate("segment", x = c(meta$anc_left_mb, meta$anc_right_mb), xend = c(meta$anc_left_mb, meta$anc_right_mb),
               y = -0.054, yend = -0.008, colour = "#18181B", linewidth = 0.26,
               arrow = arrow(length = unit(0.72, "mm"), type = "closed")) +
      annotate("text", x = meta$anc_left_mb - 0.015, y = -0.035, label = "TAD boundary",
               hjust = 1, vjust = 0.5, size = sz_sub, fontface = "plain", colour = "#18181B", family = "Arial") +
      annotate("text", x = meta$anc_right_mb - 0.015, y = -0.035, label = "italic('NTT')~'TSS'", parse = TRUE,
               hjust = 1, vjust = 0.5, size = sz_sub, colour = "#18181B", family = "Arial") +
      # 5. 正下方像素级对齐的一维轨道
      annotate("text", x = st_m + 0.005, y = y1_trk + 0.036, label = trk_ttl,
               hjust = 0, vjust = 0.5, size = sz_sub, fontface = "plain", colour = "#18181B", family = "Arial") +
      geom_ribbon(data = trk_d, aes(x = x, ymin = y0, ymax = y), fill = trk_fill) +
      geom_line(data = trk_d, aes(x = x, y = y), colour = trk_line, linewidth = if (is_oe) 0.22 else 0.30) +
      annotate("segment", x = st_m, xend = st_m, y = y0_trk, yend = y1_trk, colour = "#27272A", linewidth = 0.26) +
      annotate("segment", x = st_m, xend = en_m, y = y0_trk, yend = y0_trk, colour = "#27272A", linewidth = 0.26) +
      annotate("segment", x = st_m - 0.013, xend = st_m, y = c(y0_trk, y1_trk), yend = c(y0_trk, y1_trk), colour = "#27272A", linewidth = 0.24) +
      annotate("text", x = st_m - 0.020, y = c(y0_trk, y1_trk), label = c("0", trk_top_lbl),
               hjust = 1, vjust = 0.5, size = sz_sub, fontface = "plain", colour = "#18181B", family = "Arial") +
      # 6. Chr03 (Mb) 横坐标刻度与完整内含子主干 + 外显子块 + 方向箭头 + 斜体基因符号
      annotate("segment", x = x_brks, xend = x_brks, y = y0_trk, yend = y0_trk - 0.016, colour = "#27272A", linewidth = 0.24) +
      annotate("text", x = x_brks, y = y0_trk - 0.048, label = sprintf("%.1f", x_brks),
               hjust = 0.5, vjust = 0.5, size = sz_sub, fontface = "plain", colour = "#18181B", family = "Arial") +
      annotate("text", x = (st_m + en_m) / 2, y = y0_trk - 0.104, label = meta$chr_label,
               hjust = 0.5, vjust = 0.5, size = sz_txt, fontface = "plain", colour = "#18181B", family = "Arial") +
      geom_segment(data = g_keep[is_key == FALSE], aes(x = x0, xend = x1, y = y_g, yend = y_g), colour = "#94A3B8", linewidth = 0.24) +
      geom_rect(data = exs_m[is_key == FALSE], aes(xmin = ex0, xmax = ex1, ymin = y_g - 0.012, ymax = y_g + 0.012), fill = "#94A3B8", colour = NA) +
      geom_segment(data = g_keep[is_key == TRUE], aes(x = x0, xend = x1, y = y_g, yend = y_g), colour = "#3B5B78", linewidth = 0.28) +
      geom_segment(data = g_keep[is_key == TRUE], aes(x = arr_x0, xend = arr_x1, y = y_g, yend = y_g),
                   colour = "#3B5B78", linewidth = 0.26, arrow = arrow(length = unit(0.55, "mm"), type = "open")) +
      geom_rect(data = exs_m[is_key == TRUE], aes(xmin = ex0, xmax = ex1, ymin = y_g - 0.014, ymax = y_g + 0.014), fill = "#3B5B78", colour = NA) +
      annotate("text", x = 25.242, y = -0.464, label = "italic('NEK5')", parse = TRUE,
               hjust = 1, vjust = 0.5, size = sz_sub, colour = "#1E293B", family = "Arial") +
      annotate("text", x = 25.268, y = -0.524, label = "italic('CtpB')", parse = TRUE,
               hjust = 1, vjust = 0.5, size = sz_sub, colour = "#1E293B", family = "Arial") +
      annotate("text", x = 25.546, y = -0.524, label = "italic('NTT')", parse = TRUE,
               hjust = 0, vjust = 0.5, size = sz_sub, colour = "#1E293B", family = "Arial")

    # 右联叠加四控制点三次贝塞尔弧形投影箭头：从 45° 黑框右下角向右外侧绕过 NTT TSS ↑ 与轨道标题，回弯指向红色差值信号尾部上方
    if (!is_oe) {
      P0 <- c(25.544,  0.022)
      P1 <- c(25.662, -0.038)
      P2 <- c(25.642, -0.218)
      P3 <- c(25.452, y0_trk + 0.028)
      tt <- seq(0, 1, length.out = 64L)
      bez_df <- data.table(
        x = (1 - tt)^3 * P0[1] + 3 * (1 - tt)^2 * tt * P1[1] + 3 * (1 - tt) * tt^2 * P2[1] + tt^3 * P3[1],
        y = (1 - tt)^3 * P0[2] + 3 * (1 - tt)^2 * tt * P1[2] + 3 * (1 - tt) * tt^2 * P2[2] + tt^3 * P3[2]
      )
      p_half <- p_half +
        geom_path(data = bez_df, aes(x = x, y = y),
                  colour = "#27272A", linewidth = 0.28, lineend = "round",
                  arrow = arrow(length = unit(0.82, "mm"), type = "closed"))
    }

    p_half +
      coord_fixed(ratio = 1, xlim = c(st_m - 0.088, en_m + 0.054), ylim = c(-0.556, 0.582), expand = FALSE, clip = "off") +
      labs(title = if (is_oe) "4x (RB) O/E contacts (10 kb)" else "Differential contacts (4x - 2x)") +
      theme_void(base_size = bpt, base_family = "Arial") +
      theme(
        plot.title  = element_text(size = bpt + 0.3, face = "plain", colour = COL_RING,
                                   hjust = 0.5, margin = margin(b = 0.6, unit = "mm")),
        plot.margin = margin(0.9, 0.4, 0.4, 0.4, "mm")
      )
  }

  (build_half("oe") | build_half("diff")) + PW_ZERO
}

p3i <- make_fig3i_stripe_pair(5.4)

# ==============================================================================
# Rows 4-5 (j | k): TAD 边界 ±50kb 蓝白 deepTools 热图 | M3 边界基序 + 原稿 image5 B Bits PWM Logos
# ==============================================================================
make_bnd_heatmap_col <- function(as_nm, show_ylab = FALSE, bpt = 5.3) {
  bc <- dat$bnd_curves[assay == as_nm]; hm <- dat$bnd_hm[[as_nm]]
  XGAP <- 14L; XR_ST <- 50L + XGAP + 1L; XR_EN <- XR_ST + 49L
  prof_dt <- rbindlist(list(
    data.table(x = 1:50,        grp = "Boundary",     side = "A056", val = smooth_k(bc$Boundary_A056, 2L)),
    data.table(x = XR_ST:XR_EN, grp = "Boundary",     side = "RB",   val = smooth_k(bc$Boundary_RB,   2L)),
    data.table(x = 1:50,        grp = "Non-boundary", side = "A056", val = smooth_k(bc$NonBoundary_A056, 2L)),
    data.table(x = XR_ST:XR_EN, grp = "Non-boundary", side = "RB",   val = smooth_k(bc$NonBoundary_RB,   2L))
  ))[, `:=`(col_key = fifelse(grp == "Non-boundary", "Non-boundary", paste0("Boundary (", side, ")")),
            line_id = paste0(grp, "_", side))]
  p_top <- ggplot(prof_dt, aes(x = x, y = val, colour = col_key, group = line_id)) +
    geom_vline(xintercept = c(25.5, XR_ST + 24.5), linetype = "dotted", colour = "#D4D4D8", linewidth = 0.24) +
    geom_vline(xintercept = c(50.5, XR_ST - 0.5), colour = "#E4E4E7", linewidth = 0.26) +
    geom_line(linewidth = 0.60) +
    annotate("text", x = 25.5,         y = max(prof_dt$val) * 1.08, label = "2x", size = 5.2 / .pt, fontface = "bold", family = "Arial") +
    annotate("text", x = XR_ST + 24.5, y = max(prof_dt$val) * 1.08, label = "4x", size = 5.2 / .pt, fontface = "bold", family = "Arial") +
    scale_colour_manual(values = c("Boundary (A056)" = COL_A056, "Boundary (RB)" = COL_RB, "Non-boundary" = "#A1A1AA"), guide = "none") +
    scale_x_continuous(limits = c(1, XR_EN), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.22)), n.breaks = 3) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.32),
          axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.title.y = if (show_ylab) element_text(size = 5.2) else element_blank(),
          plot.margin = margin(0.5, 0.7, 0.3, 0.7, "mm")) +
    labs(title = as_nm, y = if (show_ylab) "Signal / IgG" else NULL)

  N_VIS <- 125L
  b_L <- bin_avg_rows(hm$bnd_A056, N_VIS); b_R <- bin_avg_rows(hm$bnd_RB, N_VIS)
  n_L <- bin_avg_rows(hm$non_A056, N_VIS); n_R <- bin_avg_rows(hm$non_RB, N_VIS)
  zmax <- ceiling(as.numeric(quantile(c(b_L[, 22:29], b_R[, 22:29]), 0.90, na.rm = TRUE)) * 10) / 10
  zmin <- floor(as.numeric(quantile(c(n_L, n_R), 0.08, na.rm = TRUE)) * 10) / 10
  if (zmax <= zmin + 0.3) zmax <- zmin + 0.6
  # 严格保留矩阵维度截断
  raw_m <- rbind(cbind(b_L, matrix(NA_real_, N_VIS, XGAP), b_R),
                 cbind(n_L, matrix(NA_real_, N_VIS, XGAP), n_R))
  raw_m[!is.na(raw_m) & raw_m < zmin] <- zmin
  raw_m[!is.na(raw_m) & raw_m > zmax] <- zmax
  tot_r <- nrow(raw_m)
  hm_dt <- data.table(row_y = rep(tot_r:1, times = XR_EN), col_x = rep(1:XR_EN, each = tot_r), val = as.vector(raw_m))

  p_bot <- ggplot(hm_dt, aes(x = col_x, y = row_y, fill = val)) +
    geom_raster() +
    annotate("rect", xmin = 0.5,         xmax = 50.5,        ymin = 0.5, ymax = tot_r + 0.5, fill = NA, colour = COL_RING, linewidth = 0.30) +
    annotate("rect", xmin = XR_ST - 0.5, xmax = XR_EN + 0.5, ymin = 0.5, ymax = tot_r + 0.5, fill = NA, colour = COL_RING, linewidth = 0.30) +
    annotate("segment", x = 0.5, xend = 50.5, y = N_VIS + 0.5, yend = N_VIS + 0.5, colour = COL_RING, linewidth = 0.34) +
    annotate("segment", x = XR_ST - 0.5, xend = XR_EN + 0.5, y = N_VIS + 0.5, yend = N_VIS + 0.5, colour = COL_RING, linewidth = 0.34) +
    scale_fill_gradientn(colours = BLUE_HM_HR, limits = c(zmin, zmax), breaks = c(zmin, zmax),
                         labels = sprintf("%.1f", c(zmin, zmax)), na.value = "white", name = NULL,
                         guide = guide_colorbar(barwidth = unit(1.3, "mm"), barheight = unit(19, "mm"),
                                                frame.colour = COL_RING, frame.linewidth = 0.26, ticks.colour = COL_RING)) +
    scale_x_continuous(breaks = c(8, 25.5, 43, XR_ST + 7, XR_ST + 24.5, XR_EN - 7),
                       labels = c("-50", "0", "50", "-50", "0", "50"), expand = c(0, 0)) +
    scale_y_continuous(breaks = if (show_ylab) c(N_VIS / 2, N_VIS * 1.5) else NULL,
                       labels = if (show_ylab) c("Non-bnd", "Boundary") else NULL, expand = c(0, 0)) +
    theme_lean(bpt, frame = FALSE) +
    theme(axis.line = element_blank(),
          axis.text.x = element_text(size = 5.2), axis.ticks.y = element_blank(),
          axis.text.y = if (show_ylab) element_text(size = 5.2, face = "bold", angle = 90, hjust = 0.5) else element_blank(),
          legend.position = "right", legend.margin = margin(l = -0.3, unit = "mm"),
          plot.margin = margin(0.3, 0.7, 0.8, 0.7, "mm")) +
    labs(x = if (as_nm == "H3K4me3") "Distance from TAD boundary (kb)" else " ", y = NULL)
  (p_top / p_bot) + plot_layout(heights = c(1.12, 2.85)) + PW_ZERO
}

p3j_leg <- ggplot() +
  annotate("segment", x = c(12, 40, 68), xend = c(16, 44, 72), y = 0.5, yend = 0.5,
           colour = c(COL_A056, COL_RB, "#A1A1AA"), linewidth = 0.85) +
  annotate("text", x = c(17.2, 45.2, 73.2), y = 0.5,
           label = c("Boundary (2x)", "Boundary (4x)", "Non-boundary"),
           hjust = 0, size = 5.3 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
  scale_x_continuous(limits = c(0, 100), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  theme_void(base_family = "Arial")

p3j <- (p3j_leg / wrap_plots(list(
  make_bnd_heatmap_col("ATAC-seq", TRUE, 5.3), make_bnd_heatmap_col("H3K4me3", FALSE, 5.3),
  make_bnd_heatmap_col("H3K27ac", FALSE, 5.3), make_bnd_heatmap_col("H3K27me3", FALSE, 5.3)
), nrow = 1)) + plot_layout(heights = c(0.055, 1)) + PW_ZERO

# Panel k: M3 GC 匹配显著植物 TF 基序 (上半框) + 原稿 image5 B 同款 Bits PWM Sequence Logos (下半框)
mf_dt <- copy(as.data.table(dat$motif_enrich))
mf_dt[, tf_clean := sub("^AT-", "", tf_symbol)]
mf_sig <- mf_dt[fdr < 0.05][!duplicated(tf_clean)]
# 选取跨全部 8 大显著家族的 Top 10 唯一 TF 代表
mf_top <- mf_sig[, head(.SD, 3L), by = tf_family][order(fdr, -fold_enrichment)][1:min(.N, 10L)]
mf_top[, `:=`(neg_logFDR = -log10(pmax(fdr, 1e-10)),
              label      = sprintf("%s (%s)", tf_clean, tf_family))]
setorder(mf_top, fold_enrichment)
mf_top[, label := factor(label, levels = unique(label))]

mk_p3k_top <- function(bpt = 5.3, dot_rng = c(1.3, 2.8), top_pad_mm = 4.1) {
  ggplot(mf_top, aes(x = fold_enrichment, y = label)) +
    geom_vline(xintercept = 1.0, linetype = "dashed", colour = "#A1A1AA", linewidth = 0.26) +
    geom_segment(aes(x = 1.0, xend = fold_enrichment, y = label, yend = label), colour = "#71717A", linewidth = 0.40) +
    geom_point(aes(size = boundary_carrier_pct, fill = neg_logFDR), shape = 21, colour = COL_RING, stroke = 0.28) +
    scale_fill_gradientn(colours = EXPR_COLS_LEAN, breaks = c(1.5, 2.8, 4.0), name = "-logFDR") +
    scale_size_continuous(range = dot_rng, breaks = c(20, 35), name = "% Bnd") +
    scale_x_continuous(limits = c(0.98, max(mf_top$fold_enrichment) * 1.08), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "right", legend.key.height = unit(1.8, "mm"),
          legend.margin = margin(l = -0.3, unit = "mm"),
          axis.text.y = element_text(size = 5.2, face = "bold"),
          plot.margin = margin(top_pad_mm, 0.8, 0.6, 0.8, "mm")) +
    labs(title = "GC-matched boundary TF motifs (FDR<0.05)", x = "Fold enrichment (5-kb boundary / interior)", y = NULL)
}

# 提取 Top 2 核心家族 PWM 绘制原稿 image5 B 同款高辨识度 Bits 序列 Logo: ERF4 (MP00542, GCC-box) & NLP4 (MP00154)
pfm_bnd <- load_meme_pfms(file.path(DATA_ROOT, "05_Reference_and_Motif/combined_Ath_Stu.meme"), c("MP00542", "MP00154"))
CS_HR_LOGO <- make_col_scheme(chars = c("A", "C", "G", "T"), cols = c("#2E9F45", "#255C99", "#F2A900", "#D62828"))

mk_logo_one <- function(pfm_mat, ttl_str, show_y = TRUE, bpt = 5.3) {
  nc_m <- ncol(pfm_mat)
  brks_x <- if (nc_m <= 10L) seq_len(nc_m) else seq(1L, nc_m, by = 3L)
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
          plot.title = element_text(size = 5.3, face = "bold", hjust = 0.5, margin = margin(b = 0.4, unit = "mm")),
          plot.margin = margin(0.4, 0.7, 0.8, 0.7, "mm")) +
    labs(title = ttl_str, y = if (show_y) "Bits" else NULL)
}

p3k_logos <- (mk_logo_one(pfm_bnd[["MP00542"]], "ERF4 (AP2/ERF)",  TRUE,  5.2) |
              mk_logo_one(pfm_bnd[["MP00154"]], "NLP4 (Nin-like)", FALSE, 5.2)) + PW_ZERO
p3k <- (mk_p3k_top(5.3, c(1.3, 2.7), 4.1) / p3k_logos) + plot_layout(heights = c(2.25, 1.00)) + PW_ZERO

# ==============================================================================
# Row 6 (l | m): 原稿 image2 G 粉白-正红 APA + M10 CompA 环锚点 OR & 表达 | Chr01-12 PC1
# ==============================================================================
make_apa_tile <- function(apa_obj, show_bar = FALSE, bpt = 5.4, standalone = FALSE) {
  m <- apa_obj$mat
  dt_a <- data.table(rx = rep(1:11, each = 11L), ry = rep(11:1, times = 11L), val = as.vector(m))
  vmax_apa <- round(max(dat$apa_A$mat, dat$apa_B$mat) * 1.02, 2)
  vmin_apa <- round(min(dat$apa_A$mat, dat$apa_B$mat) * 0.95, 2)
  g_nm <- ifelse(apa_obj$genotype == "A056", "A056", "RB")
  ggplot(dt_a, aes(x = rx, y = ry, fill = val)) +
    geom_tile() +
    scale_fill_gradientn(
      colours = PAL_APA_RED, limits = c(vmin_apa, vmax_apa), name = "O/E",
      guide = if (show_bar) guide_colorbar(barwidth = unit(1.3, "mm"), barheight = unit(if (standalone) 18 else 14, "mm"),
                                           frame.colour = COL_RING, frame.linewidth = 0.26, ticks.colour = COL_RING) else "none"
    ) +
    scale_x_continuous(breaks = c(2, 6, 10), labels = c("-100k", "Anchor", "+100k"), expand = c(0, 0)) +
    scale_y_continuous(breaks = c(2, 6, 10), labels = c("+100k", "Anchor", "-100k"), expand = c(0, 0)) +
    coord_fixed(expand = FALSE) +
    theme_lean(bpt) +
    theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.34),
          plot.title = element_text(size = 5.2, face = "bold", hjust = 0.5, lineheight = 0.90, margin = margin(b = 0.6, unit = "mm")),
          axis.title.y = if (standalone) element_text(size = 5.5) else element_blank(),
          axis.text.x = element_text(size = 5.2),
          axis.text.y = if (standalone || !show_bar) element_text(size = 5.2, angle = 90, hjust = 0.5) else element_blank(),
          axis.ticks.y = if (standalone || !show_bar) element_line(linewidth = 0.24) else element_blank(),
          legend.margin = margin(l = -0.2, unit = "mm")) +
    labs(title = sprintf("%s: APA=%.2f, Z=%.1f", g_nm, apa_obj$APA, apa_obj$Zscore),
         x = "Anchor dist.", y = if (standalone) "Anchor dist." else NULL)
}

ae <- copy(dat$anchor_strat[depth_mode == "Native" & stratum_code == "CompA"])
ae[, assay_s := factor(fcase(assay == "H3K27ac", "K27ac", assay == "H3K4me3", "K4me3",
                             assay == "ATAC-seq", "ATAC", default = "K27me3"),
                       levels = rev(c("K27ac", "K4me3", "ATAC", "K27me3")))]
ae[, sig_star := fcase(pvalue < 1e-10, "***", pvalue < 1e-3, "**", pvalue < 0.05, "*", default = "ns")]

mk_p3l_enr <- function(bpt = 5.4, top_pad = 2.0, bot_pad = 1.8) {
  ggplot(ae, aes(x = odds_ratio, y = assay_s, colour = genotype, fill = genotype)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "#A1A1AA", linewidth = 0.26) +
    geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", position = position_dodge(0.55), width = 0.22, linewidth = 0.40) +
    geom_point(position = position_dodge(0.55), shape = 21, size = 1.60, colour = COL_RING, stroke = 0.26) +
    geom_text(aes(x = ci_high + 0.14, label = sig_star), position = position_dodge(0.55), hjust = 0, size = 5.2 / .pt, show.legend = FALSE, family = "Arial") +
    scale_colour_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_x_continuous(breaks = c(1, 3, 5), expand = expansion(mult = c(0.05, 0.30))) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.78, 0.22), axis.text.y = element_text(face = "bold", size = 5.2),
          plot.margin = margin(top_pad, 0.9, bot_pad, 0.9, "mm")) +
    labs(title = "Comp-A anchor OR", x = "Odds ratio (95% CI)", y = NULL)
}

le <- copy(dat$loop_expr)[, loop_group := factor(loop_group, levels = c("Active-looped", "Unmarked-looped", "Non-looped"))]
mk_p3l_exp <- function(bpt = 5.4, show_leg = FALSE, top_pad = 2.0, bot_pad = 1.8) {
  ggplot(le, aes(x = loop_group, y = log2_tpm, fill = genotype)) +
    geom_boxplot(width = 0.56, outlier.shape = NA, colour = COL_RING, linewidth = 0.22, position = position_dodge(0.66), alpha = 0.88) +
    annotate("text", x = 1.0, y = 10.90, label = "***", size = 5.3 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    coord_cartesian(ylim = c(-0.15, 11.7)) +
    scale_y_continuous(breaks = c(0, 4, 8)) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"),
                      guide = if (show_leg) "legend" else "none", name = NULL) +
    scale_x_discrete(labels = c("Active-looped" = "Act", "Unmarked-looped" = "Oth", "Non-looped" = "None")) +
    theme_lean(bpt) +
    theme(legend.position = if (show_leg) "inside" else "none", legend.position.inside = c(0.76, 0.90),
          axis.text.x = element_text(size = 5.2),
          plot.margin = margin(top_pad, 0.9, bot_pad, 0.9, "mm")) +
    labs(title = "Comp-A looped expr.", x = "Loop class", y = "log2(TPM+1)")
}

p3l <- (make_apa_tile(dat$apa_A, FALSE, 5.4, FALSE) |
        make_apa_tile(dat$apa_B, TRUE,  5.4, FALSE) |
        mk_p3l_enr(5.4, 2.1, 1.8) | mk_p3l_exp(5.4, FALSE, 2.1, 1.8)) + plot_layout(widths = c(1.16, 1.32, 1.04, 0.92)) + PW_ZERO

c_pano <- melt(dat$comp_dt[!is.na(PC_A056) & !is.na(PC_RB) & gene_dens >= quantile(gene_dens, 0.55)],
               id.vars = "chr", measure.vars = c("PC_A056", "PC_RB"), variable.name = "g_col", value.name = "pc")
c_pano[, `:=`(genotype = ifelse(g_col == "PC_A056", "A056", "RB"),
              chr_short = factor(sub("^A157_chr", "", chr), levels = sprintf("%02d", 1:12)))]

mk_p3m <- function(bpt = 5.4, top_pad = 0.9, bot_pad = 0.8) {
  ggplot(c_pano, aes(x = chr_short, y = pc, fill = genotype)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "#A1A1AA", linewidth = 0.26) +
    geom_boxplot(width = 0.62, position = position_dodge(0.72), outlier.shape = NA, colour = COL_RING, linewidth = 0.20, alpha = 0.88) +
    coord_cartesian(ylim = c(-2.35, 3.35)) +
    scale_y_continuous(breaks = c(-2, 0, 2)) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.80, 0.91), legend.direction = "horizontal",
          axis.text.x = element_text(size = 5.2, face = "bold"),
          plot.margin = margin(top_pad, 1.0, bot_pad, 1.0, "mm")) +
    labs(title = "Euchromatic PC1 (Chr01-12)", x = "Chromosome", y = "Phased PC1")
}
p3m <- mk_p3m(5.4, 2.1, 1.8)

# ==============================================================================
# Track 1: 组装 Fig. 3 整页主图 (183 x 247 mm, 13 面板 a-m)
# ==============================================================================
panels_fig3 <- list(
  list(panel = "a", plot = p3a, x =   2.0, y_top =   2.8, w =  96.3, h = 41.5),
  list(panel = "b", plot = p3b, x = 100.3, y_top =   2.8, w =  46.7, h = 41.5),
  list(panel = "c", plot = p3c, x = 149.0, y_top =   2.8, w =  32.0, h = 41.5),

  list(panel = "d", plot = p3d, x =   2.0, y_top =  46.2, w =  22.4, h = 38.5),
  list(panel = "e", plot = p3e, x =  25.9, y_top =  46.2, w =  68.2, h = 38.5),
  list(panel = "f", plot = p3f, x =  95.6, y_top =  46.2, w =  34.2, h = 38.5),
  list(panel = "g", plot = p3g, x = 131.3, y_top =  46.2, w =  49.7, h = 38.5),

  list(panel = "h", plot = p3h, x =   2.0, y_top =  86.6, w =  78.0, h = 44.0),
  list(panel = "i", plot = p3i, x =  82.0, y_top =  86.6, w =  99.0, h = 44.0),

  list(panel = "j", plot = p3j, x =   2.0, y_top = 132.5, w = 114.0, h = 68.5),
  list(panel = "k", plot = p3k, x = 118.0, y_top = 132.5, w =  63.0, h = 68.5),

  list(panel = "l", plot = p3l, x =   2.0, y_top = 202.9, w = 126.5, h = 42.1),
  list(panel = "m", plot = p3m, x = 130.5, y_top = 202.9, w =  50.5, h = 42.1)
)

coord_fig3 <- assemble_clean_page(
  panels         = panels_fig3,
  out_dir        = DIR_PLOT3,
  composite_stem = "Fig3_assembled",
  main_plot_stem = file.path(DIR_PLOT3, "Fig3_三维基因组保守性与边界染色质总图"),
  fig_tag        = "Fig3",
  page_w         = 183,
  page_h         = 247
)
fwrite(coord_fig3, file.path(DIR_PLOT3, "AI_layout_coordinates_Fig3.tsv"), sep = "\t")

# Track 2: 导出 Fig. 3 自然比例独立单图库
save_f3((make_plaid_unit("A157_chr01", "A056", TRUE,  FALSE, 6.1, TRUE) |
         make_plaid_unit("A157_chr01", "RB",   FALSE, FALSE, 6.1, TRUE) |
         make_plaid_unit("A157_chr09", "A056", TRUE,  FALSE, 6.1, TRUE) |
         make_plaid_unit("A157_chr09", "RB",   FALSE, TRUE,  6.1, TRUE)) +
        plot_layout(widths = c(1.02, 0.96, 1.02, 1.15)),
        "Fig3a_Log1p_ICE_plaid_matrices", 183, 62)
save_f3(make_plaid_unit("A157_chr01", "A056", TRUE, TRUE, 6.3, TRUE), "Fig3a_1_Chr01_A056_plaid_only", 74, 80)
save_f3(make_plaid_unit("A157_chr01", "RB",   TRUE, TRUE, 6.3, TRUE), "Fig3a_2_Chr01_RB_plaid_only",   74, 80)
save_f3(make_plaid_unit("A157_chr09", "A056", TRUE, TRUE, 6.3, TRUE), "Fig3a_3_Chr09_A056_plaid_only", 74, 80)
save_f3(make_plaid_unit("A157_chr09", "RB",   TRUE, TRUE, 6.3, TRUE), "Fig3a_4_Chr09_RB_plaid_only",   74, 80)
save_f3(mk_p3b(6.3, TRUE),  "Fig3b_HiC_replicate_correlation", 78, 74)
save_f3(mk_p3c(6.4),        "Fig3c_HiC_contact_decay_Ps",      72, 66)
save_f3(mk_p3d(6.4),        "Fig3d_AB_compartment_ratio",      62, 66)
save_f3((make_saddle_panel(lit$saddle_A056, "2x", 0.28, FALSE, 6.3, TRUE) |
         make_saddle_panel(lit$saddle_RB,   "4x", 0.37, TRUE,  6.3, TRUE)) + plot_layout(widths = c(1.0, 1.15)),
        "Fig3e_compartment_saddle_plots", 132, 68)
save_f3(mk_p3f(6.4, TRUE),  "Fig3f_PC1_compartment_switching", 72, 72)
save_f3((mk_p3g_asym(6.3) | mk_p3g_box(6.3)), "Fig3g_compaction_DEG_and_H3K27ac", 116, 66)
save_f3((mk_p3h_1(6.3) | mk_p3h_2(6.3) | mk_p3h_3(6.3)) + plot_layout(widths = c(1.06, 1.00, 1.02)),
        "Fig3h_TAD_and_boundary_metrics", 142, 68)
save_f3(make_fig3i_stripe_pair(6.1), "Fig3i_OE_and_diff_stripe_remodeling", 170, 76)
save_f3(p3j, "Fig3j_boundary_deeptools_heatmaps", 152, 92)
save_f3((mk_p3k_top(6.2, c(1.8, 3.8), 1.2) / p3k_logos) + plot_layout(heights = c(2.2, 1.0)),
        "Fig3k_boundary_TF_motifs_and_logos", 104, 92)
save_f3(p3l, "Fig3l_APA_and_CompA_loop_enrichment", 176, 66)
save_f3(mk_p3m(6.4), "Fig3m_euchromatic_PC1_panorama", 106, 66)

# ==============================================================================
# 2. Fig. S3 (9 面板 a-i, 183 x 247 mm): 复刻原稿 image8 其余10条染色体 Log1p(ICE) 棋盘格 + M3/M10 基准
# ==============================================================================
other10_chrs <- sprintf("A157_chr%02d", c(2:8, 10:12))

make_mini_chr_pair <- function(chr_nm, show_leg = FALSE, bpt = 5.2) {
  c_lbl <- sub("^A157_chr", "Chr ", chr_nm)
  mk_side <- function(gv, show_bar) {
    sc <- copy(dat$comp_dt[chr == chr_nm])
    sc[, `:=`(mid_Mb = (start + end) / 2e6, pc = get(paste0("PC_", gv)))]
    sc[, ab := fifelse(pc >= 0, "A", "B")]
    io <- if (gv == "A056") ice_A056[[chr_nm]] else ice_RB[[chr_nm]]
    mm <- io$max_mb
    p_top <- ggplot(sc[!is.na(pc)], aes(x = mid_Mb, y = pc, fill = ab)) +
      geom_col(width = 0.12) +
      geom_hline(yintercept = 0, colour = COL_RING, linewidth = 0.16) +
      scale_fill_manual(values = c("A" = COL_PC_POS, "B" = COL_PC_NEG), guide = "none") +
      scale_x_continuous(limits = c(0, mm), expand = c(0, 0), breaks = NULL) +
      scale_y_continuous(limits = c(-2.6, 2.6), breaks = NULL) +
      theme_void(base_family = "Arial") +
      theme(plot.title = element_text(size = 5.2, face = "bold", hjust = 0.5, margin = margin(b = 0.2, unit = "mm")),
            plot.margin = margin(0.2, 0.2, 0.1, 0.2, "mm")) +
      labs(title = ifelse(gv == "A056", paste0(c_lbl, " (2x)"), "RB (4x)"))

    M <- io$mat; n <- nrow(M); mids <- io$mids
    vv <- as.vector(M); vv[!is.na(vv) & vv < 0.25] <- 0.25; vv[!is.na(vv) & vv > 2.35] <- 2.35
    hd <- data.table(x = rep(mids, each = n), y = rep(mids, times = n), v = vv)
    p_bot <- ggplot(hd, aes(x = x, y = y, fill = v)) +
      geom_raster() +
      scale_fill_gradientn(
        colours = PAL_ICE_HR, limits = c(0.25, 2.35), breaks = c(0.5, 1.4, 2.3), na.value = "#FFFFFF", name = "ICE",
        guide = if (show_bar) guide_colorbar(barwidth = unit(1.1, "mm"), barheight = unit(10, "mm"),
                                             frame.colour = COL_RING, frame.linewidth = 0.22) else "none"
      ) +
      scale_x_continuous(limits = c(0, mm), expand = c(0, 0), breaks = NULL) +
      scale_y_reverse(limits = c(mm, 0), expand = c(0, 0), breaks = NULL) +
      theme_lean(bpt) +
      theme(panel.border = element_rect(colour = COL_RING, fill = NA, linewidth = 0.26),
            axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
            legend.margin = margin(l = -0.3, unit = "mm"),
            plot.margin = margin(0.1, 0.2, 0.3, 0.2, "mm"))
    (p_top / p_bot) + plot_layout(heights = c(0.24, 1.0)) + PW_ZERO
  }
  (mk_side("A056", FALSE) | mk_side("RB", show_leg)) + PW_ZERO
}

p_s3a_grid <- wrap_plots(lapply(seq_along(other10_chrs), function(k) {
  make_mini_chr_pair(other10_chrs[k], show_leg = (k == 5L), bpt = 5.2)
}), ncol = 5, nrow = 2) + PW_ZERO

ps_sl <- copy(dat$ps_slope[dist_bp >= 30000 & dist_bp <= 8000000])
mk_s3b <- function(bpt = 5.4) {
  ggplot(ps_sl, aes(x = dist_bp, y = slope, colour = genotype)) +
    geom_vline(xintercept = 2e5, linetype = "dotted", colour = "#A1A1AA", linewidth = 0.26) +
    geom_line(linewidth = 0.62, key_glyph = "path") +
    annotate("text", x = 2.4e5, y = -1.14, hjust = 0, label = "TAD scale", size = 5.2 / .pt, colour = "#52525B", family = "Arial") +
    scale_x_log10(breaks = c(5e4, 5e5, 5e6), labels = c("50k", "0.5M", "5M")) +
    scale_y_continuous(breaks = c(-1.2, -0.8, -0.4, 0.0)) +
    coord_cartesian(ylim = c(-1.24, 0.06)) +
    scale_colour_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.26, 0.86)) +
    labs(title = "P(s) scaling slope", x = "Distance s (bp)", y = "d log10 P(s) / d log10 s")
}

sw_dt <- copy(dat$comp_sw_sum)
sw_dt[, cls_s := factor(fcase(switch_class == "Conserved A", "Cons A", switch_class == "Conserved B", "Cons B",
                              switch_class == "B to A", "B->A", switch_class == "A to B", "A->B", default = "Weak"),
                        levels = rev(c("Cons B", "Cons A", "A->B", "B->A", "Weak")))]

mk_s3c <- function(bpt = 5.4) {
  ggplot(sw_dt, aes(x = pct, y = cls_s, fill = cls_s)) +
    geom_col(width = 0.60, colour = COL_RING, linewidth = 0.22) +
    geom_text(aes(x = pct + max(pct) * 0.03, label = sprintf("%.1f%%", pct)), hjust = 0, size = 5.2 / .pt, fontface = "bold", family = "Arial") +
    scale_fill_manual(values = c("Cons A" = COL_CONS, "Cons B" = COL_BLUE_HR, "B->A" = "#96AFC2", "A->B" = "#D4AE82", "Weak" = COL_NS_DOT_MOR), guide = "none") +
    scale_x_continuous(limits = c(0, max(sw_dt$pct) * 1.38), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(axis.text.y = element_text(face = "bold", size = 5.2)) +
    labs(title = "Switching breakdown", x = "Genome bins (%)", y = NULL)
}

sw_map3 <- c("Conserved A" = "A", "B to A" = "B>A", "A to B" = "A>B", "Conserved B" = "B")
ccb_atac <- copy(lit$comp_chrom_box[switch_class %in% names(sw_map3) & assay == "ATAC-seq"])[, sw_s := factor(sw_map3[switch_class], levels = c("A", "B>A", "A>B", "B"))]
ccb_rna  <- copy(lit$comp_chrom_box[switch_class %in% names(sw_map3) & assay == "RNA-seq"])[,  sw_s := factor(sw_map3[switch_class], levels = c("A", "B>A", "A>B", "B"))]

mk_s3d_1 <- function(bpt = 5.4) {
  ggplot(ccb_atac, aes(x = sw_s, y = val, fill = genotype)) +
    geom_boxplot(width = 0.60, position = position_dodge(0.70), outlier.shape = NA, colour = COL_RING, linewidth = 0.20, alpha = 0.88) +
    scale_y_continuous(breaks = c(-4, -2, 0, 2, 4)) +
    coord_cartesian(ylim = c(-4.65, 4.25)) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.72, 0.91), legend.direction = "horizontal",
          axis.text.x = element_text(face = "bold", size = 5.2)) +
    labs(title = "Compartment ATAC-seq", x = "Compartment class", y = "log2(CRE sig.)")
}
mk_s3d_2 <- function(bpt = 5.4, show_leg = FALSE) {
  ggplot(ccb_rna, aes(x = sw_s, y = val, fill = genotype)) +
    geom_boxplot(width = 0.60, position = position_dodge(0.70), outlier.shape = NA, colour = COL_RING, linewidth = 0.20, alpha = 0.88) +
    scale_y_continuous(breaks = c(-4, -2, 0, 2)) +
    coord_cartesian(ylim = c(-4.65, 3.20)) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"),
                      guide = if (show_leg) "legend" else "none", name = NULL) +
    theme_lean(bpt) +
    theme(legend.position = if (show_leg) "inside" else "none",
          legend.position.inside = c(0.72, 0.91), legend.direction = "horizontal",
          axis.text.x = element_text(face = "bold", size = 5.2)) +
    labs(title = "Compartment RNA-seq", x = "Compartment class", y = "log2(CPM)")
}
p_s3d <- (mk_s3d_1(5.4) | mk_s3d_2(5.4, FALSE)) + PW_ZERO

dom_chr <- dat$domains[, .N, by = .(chr_s = factor(sub("^A157_chr", "", chr), levels = sprintf("%02d", 1:12)), genotype)]
mk_s3e <- function(bpt = 5.4) {
  ggplot(dom_chr, aes(x = chr_s, y = N, fill = genotype)) +
    geom_col(position = position_dodge(0.72), width = 0.64, colour = COL_RING, linewidth = 0.20) +
    scale_fill_manual(values = PAL_VIOL_HR, labels = c("A056" = "A056", "RB" = "RB"), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.78, 0.88), legend.direction = "horizontal",
          axis.text.x = element_text(size = 5.2, face = "bold")) +
    labs(title = "TAD count per chromosome", x = "Chromosome (Chr01-12)", y = "TAD domains")
}

bnd_dt <- copy(dat$boundaries)
set.seed(20261127)
bnd_sub <- bnd_dt[sample(.N, min(.N, 2800L))]
mk_s3f <- function(bpt = 5.4) {
  ggplot(bnd_sub, aes(x = ins_z, y = prominence, colour = genotype)) +
    geom_point(size = 0.48, alpha = 0.55, shape = 16, stroke = 0) +
    coord_cartesian(xlim = c(-2.6, 0.2), ylim = c(0.1, 1.8)) +
    scale_colour_manual(values = PAL_VIOL_HR, labels = c("A056" = "A056", "RB" = "RB"), name = NULL,
                        guide = guide_legend(override.aes = list(size = 2.0, alpha = 1))) +
    theme_lean(bpt) +
    theme(legend.position = "inside", legend.position.inside = c(0.76, 0.86)) +
    labs(title = "Insulation vs prominence", x = "Insulation Z-score", y = "Boundary prominence")
}

as_s3g <- copy(dat$anchor_strat[depth_mode == "Native" & stratum_code %in% c("CompA", "All", "CompB")])
as_s3g[, `:=`(
  as_s    = factor(fcase(assay == "H3K4me3", "K4", assay == "H3K27ac", "27ac",
                         assay == "ATAC-seq", "ATAC", default = "27me"),
                   levels = rev(c("K4", "27ac", "ATAC", "27me"))),
  st_f    = factor(fcase(stratum_code == "CompA", "Comp A", stratum_code == "All", "All", default = "Comp B"),
                   levels = c("Comp B", "All", "Comp A")),
  log2_or = log2(odds_ratio)
)]

mk_s3g_one <- function(gv, show_y = TRUE, show_leg = FALSE, bpt = 5.4) {
  sd <- as_s3g[genotype == gv]
  ggplot(sd, aes(x = log2_or, y = as_s, fill = st_f)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "#71717A", linewidth = 0.26) +
    geom_col(position = position_dodge(0.72), width = 0.64, colour = COL_RING, linewidth = 0.18) +
    scale_fill_manual(values = c("Comp A" = COL_CONS, "All" = "#A1A1AA", "Comp B" = COL_BLUE_HR),
                      breaks = c("Comp A", "All", "Comp B"), name = NULL) +
    scale_x_continuous(limits = c(-1.6, 2.85), breaks = c(-1, 0, 2), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = if (show_leg) "inside" else "none",
          legend.position.inside = c(0.66, 0.24), legend.key.size = unit(1.45, "mm"),
          axis.text.y = if (show_y) element_text(face = "bold", size = 5.2) else element_blank(),
          axis.ticks.y = if (show_y) element_line(linewidth = 0.24) else element_blank(),
          plot.margin = margin(0.9, 0.8, 0.8, 0.8, "mm")) +
    labs(title = ifelse(gv == "A056", "2x anchor OR", "4x anchor OR"), x = "log2(OR)", y = NULL)
}
p_s3g <- (mk_s3g_one("A056", TRUE, FALSE, 5.4) | mk_s3g_one("RB", FALSE, TRUE, 5.4)) + PW_ZERO

# S3h: M3 严格 GC 匹配后的家族级区间合并检验 + 微卫星 BPC/GAGA 阴性审计对照
fam_5k <- copy(as.data.table(dat$motif_family_bnd)[window_regime == "5kb_Boundary_Main"])[order(fdr, -fold_enrichment)][1:8]
bpc_au <- copy(as.data.table(dat$motif_micro_audit)[window_regime == "5kb_Boundary_Main" & tf_family == "BPC/GAGA"])[1]
fam_plot_dt <- rbindlist(list(
  fam_5k[, .(fam_lbl = tf_family, fe = fold_enrichment, fdr_v = fdr, is_micro = "Sequence-specific TF")],
  data.table(fam_lbl = "BPC/GAGA (repeat)", fe = bpc_au$fold_enrichment, fdr_v = bpc_au$fdr_across_all488, is_micro = "Microsatellite audit (ns)")
))
fam_plot_dt[, `:=`(sig_lbl = ifelse(fdr_v < 0.05, "*", "ns"),
                   fam_lbl = factor(fam_lbl, levels = rev(fam_lbl)))]

mk_s3h <- function(bpt = 5.4, top_pad = 0.9, bot_pad = 0.8) {
  ggplot(fam_plot_dt, aes(x = fe, y = fam_lbl, fill = is_micro)) +
    geom_vline(xintercept = 1.0, linetype = "dashed", colour = "#71717A", linewidth = 0.26) +
    geom_col(width = 0.60, colour = COL_RING, linewidth = 0.20) +
    geom_text(aes(x = fe + 0.015, label = sprintf("%.2fx (%s)", fe, sig_lbl)), hjust = 0, size = 5.2 / .pt, fontface = "bold", family = "Arial") +
    scale_fill_manual(values = c("Sequence-specific TF" = COL_CONS, "Microsatellite audit (ns)" = COL_NS_DOT_MOR), name = NULL) +
    scale_x_continuous(limits = c(0, 1.48), breaks = c(0, 0.5, 1.0, 1.4), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "top", legend.direction = "horizontal",
          legend.margin = margin(b = -1.0, unit = "mm"),
          legend.key.size = unit(1.4, "mm"),
          axis.text.y = element_text(face = "bold", size = 5.2),
          plot.margin = margin(top_pad, 1.0, bot_pad, 1.0, "mm")) +
    labs(title = "GC-matched TF family & repeat audit", x = "Boundary / interior fold enrichment", y = NULL)
}

eq_pp <- copy(dat$eq33m_ppi_prop)[, loop_type := factor(loop_type, levels = c("DDI", "PDI", "PPI"))]
eq_dc <- dat$eq33m_domains[, .N, by = genotype]
apa_b <- copy(dat$apa_bench)[, reg_f := factor(fcase(regime == "Native", "Full", regime == "Rank-matched", "Top6k", default = "eq33M"),
                                               levels = c("Full", "Top6k", "eq33M"))]

mk_s3i_1 <- function(bpt = 5.3, bot_pad = 0.8) {
  ggplot(eq_pp, aes(x = genotype, y = pct, fill = loop_type)) +
    geom_col(width = 0.54, colour = COL_RING, linewidth = 0.20) +
    scale_fill_manual(values = c("DDI" = COL_BLUE_HR, "PDI" = COL_CONS, "PPI" = COL_AMBER_HR), name = NULL) +
    scale_x_discrete(labels = c("A056" = "2x", "RB" = "4x")) +
    scale_y_continuous(limits = c(0, 108), breaks = seq(0, 100, 50), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "top", legend.direction = "horizontal",
          legend.margin = margin(b = -1.0, unit = "mm"),
          legend.key.size = unit(1.35, "mm"), legend.key.spacing.x = unit(0.35, "mm"),
          axis.text.x = element_text(size = 5.2, face = "bold"),
          plot.margin = margin(0.9, 0.7, bot_pad, 0.7, "mm")) +
    labs(title = "eq33M loops", x = "Genotype", y = "Loops (%)")
}
mk_s3i_2 <- function(bpt = 5.3, title_bot_mm = 3.6, bot_pad = 0.8) {
  ggplot(dat$eq33m_domains, aes(x = genotype, y = log10_size, fill = genotype)) +
    geom_violin(trim = FALSE, alpha = 0.88, colour = COL_RING, linewidth = 0.20) +
    geom_boxplot(width = 0.14, fill = "white", outlier.shape = NA, colour = COL_RING, linewidth = 0.22) +
    annotate("text", x = 1.5, y = 6.76, label = sprintf("n=%s|%s", comma(eq_dc[genotype == "A056", N]), comma(eq_dc[genotype == "RB", N])),
             size = 5.2 / .pt, fontface = "bold", colour = COL_RING, family = "Arial") +
    scale_fill_manual(values = PAL_VIOL_HR, guide = "none") +
    scale_x_discrete(labels = c("A056" = "2x", "RB" = "4x")) +
    scale_y_continuous(limits = c(4.55, 7.00), breaks = c(5.0, 5.5, 6.0, 6.5), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(plot.title = element_text(size = bpt + 0.3, face = "bold", hjust = 0.5, margin = margin(b = title_bot_mm, unit = "mm")),
          axis.text.x = element_text(size = 5.2, face = "bold"),
          plot.margin = margin(0.9, 0.7, bot_pad, 0.7, "mm")) +
    labs(title = "eq33M TADs", x = "Genotype", y = "log10(bp)")
}
mk_s3i_3 <- function(bpt = 5.3, bot_pad = 0.8) {
  ggplot(apa_b, aes(x = reg_f, y = APA_score, fill = genotype)) +
    geom_col(position = position_dodge(0.70), width = 0.62, colour = COL_RING, linewidth = 0.20) +
    scale_fill_manual(values = PAL_GENO, labels = c("A056" = "2x", "RB" = "4x"), name = NULL) +
    scale_y_continuous(limits = c(0, 2.65), breaks = c(0, 1, 2), expand = c(0, 0)) +
    theme_lean(bpt) +
    theme(legend.position = "top", legend.direction = "horizontal",
          legend.margin = margin(b = -1.0, unit = "mm"),
          legend.key.size = unit(1.35, "mm"),
          axis.text.x = element_text(size = 5.2, face = "bold"),
          plot.margin = margin(0.9, 0.8, bot_pad, 0.7, "mm")) +
    labs(title = "APA control", x = "Depth / rank", y = "APA")
}
p_s3i <- (mk_s3i_1(5.3, 0.8) | mk_s3i_2(5.3, 3.6, 0.8) | mk_s3i_3(5.3, 0.8)) + plot_layout(widths = c(1.02, 1.02, 1.12)) + PW_ZERO

panels_s3 <- list(
  list(panel = "a", plot = p_s3a_grid,             x =   2.0, y_top =   2.8, w = 179.0, h = 84.0),

  list(panel = "b", plot = mk_s3b(5.4),            x =   2.0, y_top =  88.8, w =  42.0, h = 46.0),
  list(panel = "c", plot = mk_s3c(5.4),            x =  46.0, y_top =  88.8, w =  48.0, h = 46.0),
  list(panel = "d", plot = p_s3d,                  x =  96.0, y_top =  88.8, w =  85.0, h = 46.0),

  list(panel = "e", plot = mk_s3e(5.4),            x =   2.0, y_top = 136.8, w =  64.0, h = 50.0),
  list(panel = "f", plot = mk_s3f(5.4),            x =  68.0, y_top = 136.8, w =  55.0, h = 50.0),
  list(panel = "g", plot = p_s3g,                  x = 125.0, y_top = 136.8, w =  56.0, h = 50.0),

  list(panel = "h", plot = mk_s3h(5.4, 0.9, 0.8),  x =   2.0, y_top = 188.8, w =  98.0, h = 56.2),
  list(panel = "i", plot = p_s3i,                  x = 102.0, y_top = 188.8, w =  79.0, h = 56.2)
)

coord_s3 <- assemble_clean_page(
  panels         = panels_s3,
  out_dir        = DIR_PLOT3,
  composite_stem = "FigS3_assembled",
  main_plot_stem = file.path(DIR_PLOT3, "FigS3_HiC十染色体棋盘格与等深抽样基准附图"),
  fig_tag        = "FigS3",
  page_w         = 183,
  page_h         = 247
)
fwrite(coord_s3, file.path(DIR_PLOT3, "AI_layout_coordinates_FigS3.tsv"), sep = "\t")

# Track 2: 导出 Fig. S3 自然比例独立单图库
save_s3(p_s3a_grid,             "FigS3a_other10chr_Log1p_ICE_plaid_maps", 183, 98)
save_s3(mk_s3b(6.4),            "FigS3b_HiC_Ps_scaling_derivative",        72, 66)
save_s3(mk_s3c(6.4),            "FigS3c_compartment_switching_summary",    78, 66)
save_s3((mk_s3d_1(6.3) | mk_s3d_2(6.3, FALSE)), "FigS3d_compartment_ATAC_and_RNA", 122, 66)
save_s3(mk_s3e(6.4),            "FigS3e_TAD_count_by_chromosome",          96, 66)
save_s3(mk_s3f(6.4),            "FigS3f_insulation_vs_prominence",         78, 68)
save_s3(p_s3g,                  "FigS3g_compartment_stratified_anchor_OR", 96, 68)
save_s3(mk_s3h(6.4, 1.0, 0.8),  "FigS3h_GCmatched_TF_family_and_BPC_audit",112, 72)
save_s3(p_s3i,                  "FigS3i_eq33M_and_Top6099_benchmark",     142, 70)

# 生成 40 道青线水平对齐终检图 + 独立单图巡检拼表
run_lean_visual_qa(
  composite_pngs = c(file.path(DIR_PLOT3, "Fig3_assembled.png"), file.path(DIR_PLOT3, "FigS3_assembled.png")),
  standalone_dir = DIR_SA_F3_G,
  scratch_dir    = SCRATCH_QA
)
run_lean_visual_qa(
  composite_pngs = character(0),
  standalone_dir = DIR_SA_S3_G,
  scratch_dir    = SCRATCH_QA
)

cat("==== [DONE] Fig. 3 + Fig. S3 原稿风格重绘与青线终检图生成完毕! ====\n")
