# ==============================================================================
# config/paths.R — 全套 R 分析与绘图脚本共用的路径配置（各脚本开头自动加载）
# 用法：按本机或服务器的实际位置设置同名环境变量（推荐），或直接修改下方默认值
# ==============================================================================
.potato_path <- function(var, default) {
  v <- Sys.getenv(var, unset = "")
  if (nzchar(v)) v else default
}

POTATO_CODE <- normalizePath(.potato_path("POTATO_CODE", "."), mustWork = FALSE)
POTATO_DATA <- .potato_path("POTATO_DATA", file.path(POTATO_CODE, "data"))
POTATO_RES  <- .potato_path("POTATO_RES",  file.path(POTATO_CODE, "results"))
POTATO_ANNO <- .potato_path("POTATO_ANNO", file.path(POTATO_DATA, "05_Reference_and_Motif"))
POTATO_FRAG <- .potato_path("POTATO_FRAG", file.path(POTATO_DATA, "02_ATAC_560", "ATAC_fragment_length_dist.tsv"))
POTATO_QA   <- .potato_path("POTATO_QA",   file.path(POTATO_RES, "_qa_preview"))
