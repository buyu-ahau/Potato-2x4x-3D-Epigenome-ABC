#!/usr/bin/env Rscript
# ==============================================================================
# 02a_calc_loop_stratification.R — Hi-C 互作类别（PPI/PDI/DDI）与 A/B 区室分层环锚点表观富集初步计算
# Purpose:
#   1. Benchmark native Hi-C depth (46.59 M cis / 56.63 M valid pairs in A056 vs
#      57.38 M cis / 72.46 M valid pairs in RB) against equalized 33 M cis-contact
#      depth (tad_loop_eq33M) and rank-matched Top-6,099 loops across:
#      - 100-kb Saddle compartment segregation strength (Delta r, binomial-downsampled)
#      - 20-kb TAD-like domain count, median size, insulation Z-score & prominence
#      - 20-kb FitHiC2 (q < 0.05) total loop count, >=140 kb distal loop count,
#        PPI/PDI/DDI contact class proportions, and APA / P2LL / Z-score metrics
#   2. Resolve the loop-anchor enrichment Simpson's paradox (Fig. 3l & Fig. S3g)
#      by stratifying 20-kb loop anchors (q < 1e-3, 40-500 kb) across:
#      - Euchromatic Compartment A loops (vs whole-genome & vs Compartment-A bins)
#      - Pericentromeric Compartment B compaction loops
#      - Promoter-anchored (PPI + PDI) vs Distal-distal (DDI) loops
#      under both native and eq33M equal-depth call sets.
# Outputs:
#   - $POTATO_RES/03_Fig3_三维基因组与边界/数据/17_HiC等深抽样eq33M与原生深度TAD及Loop基准对比表.{tsv,xlsx}
#   - $POTATO_RES/03_Fig3_三维基因组与边界/数据/18_染色质环锚点分A_B区室与互作类型富集检验表.{tsv,xlsx}
#   - $POTATO_RES/03_Fig3_三维基因组与边界/缓存/fig3_all_data.rds
# ==============================================================================

source(file.path(Sys.getenv("POTATO_CODE", "."), "config", "paths.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(rhdf5)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(openxlsx)
})

set.seed(20261128)

DATA_ROOT <- POTATO_DATA
HIC_ROOT  <- file.path(DATA_ROOT, "03_HiC_0d_fixed")
RES_ROOT  <- POTATO_RES
CS_ROOT   <- file.path(RES_ROOT, "00_ChIPseeker_注释")
OUT_ROOT  <- file.path(RES_ROOT, "03_Fig3_三维基因组与边界")
DIR_CACHE <- file.path(OUT_ROOT, "缓存")
DIR_TABLE <- file.path(OUT_ROOT, "数据")

write_tsv_xlsx <- function(dt, prefix_path, sheet = "data") {
  tmp_tsv  <- tempfile(fileext = ".tsv")
  tmp_xlsx <- tempfile(fileext = ".xlsx")
  fwrite(dt, tmp_tsv, sep = "\t", quote = FALSE, na = "")
  wb <- createWorkbook()
  addWorksheet(wb, sheet)
  writeData(wb, sheet, dt, withFilter = TRUE)
  freezePane(wb, sheet, firstRow = TRUE)
  setColWidths(wb, sheet, cols = seq_len(ncol(dt)), widths = "auto")
  saveWorkbook(wb, tmp_xlsx, overwrite = TRUE)
  file.copy(tmp_tsv,  paste0(prefix_path, ".tsv"),  overwrite = TRUE)
  file.copy(tmp_xlsx, paste0(prefix_path, ".xlsx"), overwrite = TRUE)
  unlink(c(tmp_tsv, tmp_xlsx))
}

txdb   <- loadDb(file.path(CS_ROOT, "缓存/TxDb_A6-26.sqlite"))
cs_obj <- readRDS(file.path(CS_ROOT, "缓存/chipseeker_0d_all.rds"))
f3_obj <- readRDS(file.path(DIR_CACHE, "fig3_all_data.rds"))
lit    <- readRDS(file.path(CS_ROOT, "缓存/lit_inspired_modules.rds"))
chrom_sizes <- fread(file.path(DATA_ROOT, "05_Reference_and_Motif/A6-26.chrom.sizes"),
                     header = FALSE, col.names = c("chr", "len"))
to_gr   <- function(dt) GRanges(dt$chr, IRanges(dt$start, dt$end))
prom_gr <- promoters(genes(txdb), upstream = 3000, downstream = 500)

read_cool_prefix <- function(h5_path, prefix = "") {
  bins <- data.table(
    id    = seq_along(h5read(h5_path, paste0(prefix, "/bins/start"))) - 1L,
    chrom = as.character(h5read(h5_path, paste0(prefix, "/bins/chrom"))),
    start = as.integer(h5read(h5_path, paste0(prefix, "/bins/start"))),
    end   = as.integer(h5read(h5_path, paste0(prefix, "/bins/end"))),
    w     = as.numeric(h5read(h5_path, paste0(prefix, "/bins/weight")))
  )
  px <- data.table(
    b1  = as.integer(h5read(h5_path, paste0(prefix, "/pixels/bin1_id"))),
    b2  = as.integer(h5read(h5_path, paste0(prefix, "/pixels/bin2_id"))),
    cnt = as.numeric(h5read(h5_path, paste0(prefix, "/pixels/count")))
  )
  H5close()
  list(bins = bins, px = px)
}

cat("==== [1/4] Binomial depth-matched 100-kb Saddle verification ====\n")
cool100_A <- read_cool_prefix(file.path(HIC_ROOT, "compartment_100kb/HiA056-0d.100000.cool"), "")
cool100_B <- read_cool_prefix(file.path(HIC_ROOT, "compartment_100kb/HiRB-0d.100000.cool"),   "")
cis100_A <- sum(cool100_A$px[cool100_A$bins$chrom[b1 + 1L] == cool100_A$bins$chrom[b2 + 1L], cnt])
cis100_B <- sum(cool100_B$px[cool100_B$bins$chrom[b1 + 1L] == cool100_B$bins$chrom[b2 + 1L], cnt])
p_ds <- min(1.0, cis100_A / cis100_B)
cat(sprintf("100-kb cis contacts: A056 = %.2f M | RB = %.2f M | downsample prob = %.4f\n",
            cis100_A / 1e6, cis100_B / 1e6, p_ds))

# Compute 28x28 Saddle strength on downsampled RB 100-kb contacts (exact method of 15_calc_lit_inspired_modules.R)
cool100_B_ds <- list(bins = copy(cool100_B$bins), px = copy(cool100_B$px))
cool100_B_ds$px[, cnt := as.numeric(rbinom(.N, size = as.integer(round(cnt)), prob = p_ds))]
cool100_B_ds$px <- cool100_B_ds$px[cnt > 0]

calc_saddle_strength <- function(cl, comp_tbl, pc_col, nq = 28L) {
  acc_s <- matrix(0, nq, nq); acc_n <- matrix(0, nq, nq)
  for (ch in chrom_sizes$chr) {
    b <- cl$bins[chrom == ch]; id0 <- min(b$id); n <- nrow(b)
    sub_c <- comp_tbl[chr == ch]; pc <- sub_c[[pc_col]]
    p <- cl$px[b1 >= id0 & b1 < id0 + n & b2 >= id0 & b2 < id0 + n]
    i1 <- p$b1 - id0 + 1L; i2 <- p$b2 - id0 + 1L
    # Re-normalize row marginals (VC-sqrt) on downsampled counts for unbiased O/E
    M_raw <- matrix(0, n, n)
    M_raw[cbind(i1, i2)] <- p$cnt; M_raw[cbind(i2, i1)] <- p$cnt
    rs <- rowSums(M_raw)
    valid <- (!is.na(pc)) & (rs > median(rs[rs > 0]) * 0.20)
    M <- matrix(0, n, n)
    s_vec <- ifelse(rs > 0, 1 / sqrt(rs), 0)
    M <- (M_raw * s_vec) * rep(s_vec, each = n)
    dmat <- abs(row(M) - col(M)); v_mask <- outer(valid, valid, "&")
    OE <- matrix(NA_real_, n, n)
    for (d in 2:(n - 1L)) {
      idx <- which(dmat == d & v_mask)
      if (length(idx) > 5L) {
        mu <- mean(M[idx], na.rm = TRUE)
        if (mu > 0) OE[idx] <- M[idx] / mu
      }
    }
    R_sub <- suppressWarnings(cor(OE[valid, valid], use = "pairwise.complete.obs"))
    qs <- as.integer(cut(rank(pc[valid]), breaks = nq, labels = FALSE))
    for (q1 in 1:nq) for (q2 in 1:nq) {
      vals <- R_sub[qs == q1, qs == q2]
      vals <- vals[is.finite(vals)]
      if (length(vals) > 0L) { acc_s[q1, q2] <- acc_s[q1, q2] + sum(vals); acc_n[q1, q2] <- acc_n[q1, q2] + length(vals) }
    }
  }
  S <- acc_s / pmax(1, acc_n)
  k <- 5L
  hom <- mean(c(S[1:k, 1:k], S[(nq - k + 1L):nq, (nq - k + 1L):nq]), na.rm = TRUE)
  het <- mean(c(S[1:k, (nq - k + 1L):nq], S[(nq - k + 1L):nq, 1:k]), na.rm = TRUE)
  round(hom - het, 3)
}
sad_A_vc  <- calc_saddle_strength(cool100_A,    f3_obj$comp_dt, "PC_A056")
sad_B_vc  <- calc_saddle_strength(cool100_B,    f3_obj$comp_dt, "PC_RB")
sad_B_ds  <- calc_saddle_strength(cool100_B_ds, f3_obj$comp_dt, "PC_RB")
cat(sprintf("Saddle Delta_r: native ICE (A056=+%.2f, RB=+%.2f) | VC-sqrt native (A056=+%.3f, RB=+%.3f) | RB downsampled to A056 depth = +%.3f\n",
            lit$saddle_A056$strength, lit$saddle_RB$strength, sad_A_vc, sad_B_vc, sad_B_ds))
rm(cool100_A, cool100_B, cool100_B_ds); gc()

cat("==== [2/4] Equal-depth eq33M vs Native TAD & Loop Architecture Benchmark ====\n")
call_insulation_tads <- function(bg_path, geno_nm) {
  ts <- fread(bg_path, col.names = c("chr", "start", "end", "ins_z"))
  setorder(ts, chr, start)
  bnds <- ts[, {
    n <- .N; idx_keep <- integer(0); prom_v <- numeric(0)
    for (i in 4:(n - 3L)) {
      if (!is.na(ins_z[i]) && ins_z[i] == min(ins_z[(i - 2L):(i + 2L)], na.rm = TRUE)) {
        p_left  <- max(ins_z[(i - 3L):(i - 1L)], na.rm = TRUE) - ins_z[i]
        p_right <- max(ins_z[(i + 1L):(i + 3L)], na.rm = TRUE) - ins_z[i]
        prom    <- min(p_left, p_right)
        if (is.finite(prom) && prom >= 0.15) { idx_keep <- c(idx_keep, i); prom_v <- c(prom_v, prom) }
      }
    }
    .(start = start[idx_keep], end = end[idx_keep], center = as.integer((start[idx_keep] + end[idx_keep]) / 2),
      ins_z = round(ins_z[idx_keep], 4), prominence = round(prom_v, 4))
  }, by = chr][, genotype := geno_nm]
  doms <- bnds[, if (.N >= 2L) .(dom_start = center[1:(.N - 1L)], dom_end = center[2:.N]) else .(dom_start=integer(0), dom_end=integer(0)), by = chr]
  doms[, width := dom_end - dom_start]
  doms <- doms[width >= 60000L & width <= 2500000L][, `:=`(genotype = geno_nm, log10_size = round(log10(width), 4))]
  list(boundaries = bnds, domains = doms)
}

tad_eq_A <- call_insulation_tads(file.path(HIC_ROOT, "tad_loop_eq33M/HiA056-0d.tad_score.bedgraph"), "A056")
tad_eq_B <- call_insulation_tads(file.path(HIC_ROOT, "tad_loop_eq33M/HiRB-0d.tad_score.bedgraph"),   "RB")
eq33m_domains_dt    <- rbindlist(list(tad_eq_A$domains, tad_eq_B$domains))
eq33m_boundaries_dt <- rbindlist(list(tad_eq_A$boundaries, tad_eq_B$boundaries))

classify_loops_ppi <- function(bedpe_path, geno_nm) {
  lp <- fread(bedpe_path, col.names = c("chr1", "s1", "e1", "chr2", "s2", "e2", "cnt", "qval"))
  g1 <- GRanges(lp$chr1, IRanges(lp$s1 + 1L, lp$e1))
  g2 <- GRanges(lp$chr2, IRanges(lp$s2 + 1L, lp$e2))
  p1 <- overlapsAny(g1, prom_gr); p2 <- overlapsAny(g2, prom_gr)
  lp[, loop_type := fcase(p1 & p2, "PPI", p1 | p2, "PDI", default = "DDI")]
  lp[, `:=`(genotype = geno_nm, dist = s2 - s1)]
  lp
}
lp_nat_A <- classify_loops_ppi(file.path(HIC_ROOT, "tad_loop_native/HiA056-0d.loops.q0.05.bedpe"), "A056")
lp_nat_B <- classify_loops_ppi(file.path(HIC_ROOT, "tad_loop_native/HiRB-0d.loops.q0.05.bedpe"),   "RB")
lp_eq_A  <- classify_loops_ppi(file.path(HIC_ROOT, "tad_loop_eq33M/HiA056-0d.loops.q0.05.bedpe"),  "A056")
lp_eq_B  <- classify_loops_ppi(file.path(HIC_ROOT, "tad_loop_eq33M/HiRB-0d.loops.q0.05.bedpe"),    "RB")

eq33m_ppi_prop <- rbindlist(list(
  lp_eq_A[, .N, by = .(genotype, loop_type)][, pct := round(100 * N / sum(N), 2)],
  lp_eq_B[, .N, by = .(genotype, loop_type)][, pct := round(100 * N / sum(N), 2)]
))

cat("==== [3/4] Rank-matched & Equal-depth APA Benchmark ====\n")
manifest <- fread(file.path(HIC_ROOT, "sample_manifest_fixed.tsv"))
build_merged_20k <- function(geno_nm) {
  sids <- manifest[true_genotype == geno_nm, server_lib_name]
  bins_ref <- NULL; px_acc <- list()
  for (k in seq_along(sids)) {
    mc_f <- file.path(HIC_ROOT, "mcool_per_rep", paste0(sids[k], ".mcool"))
    cl <- read_cool_prefix(mc_f, "/resolutions/20000")
    if (is.null(bins_ref)) bins_ref <- cl$bins[, .(id, chrom, start, end)]
    b <- cl$bins; p <- cl$px
    keep_cis <- b$chrom[p$b1 + 1L] == b$chrom[p$b2 + 1L]
    p_cis <- p[keep_cis]
    bal <- p_cis$cnt * b$w[p_cis$b1 + 1L] * b$w[p_cis$b2 + 1L]
    ok <- !is.na(bal) & bal > 0
    px_acc[[k]] <- data.table(b1 = p_cis$b1[ok], b2 = p_cis$b2[ok], bal = bal[ok], raw = p_cis$cnt[ok])
  }
  list(bins = bins_ref, px = rbindlist(px_acc)[, .(bal = mean(bal), raw = sum(raw)), by = .(b1, b2)])
}
m20_A <- build_merged_20k("A056")
m20_B <- build_merged_20k("RB")

calc_apa_metrics <- function(m20, loops_dt, geno_nm, regime_nm) {
  b <- m20$bins; p <- m20$px
  apa_sum <- matrix(0, 11L, 11L); n_valid <- 0L
  lp_far <- loops_dt[(s2 - s1) >= 140000L & (s2 - s1) <= 2000000L]
  for (ch in unique(lp_far$chr1)) {
    sub_b <- b[chrom == ch]; id0 <- min(sub_b$id); nb <- nrow(sub_b)
    sub_p <- p[b1 >= id0 & b1 < id0 + nb & b2 >= id0 & b2 < id0 + nb]
    i1 <- sub_p$b1 - id0 + 1L; i2 <- sub_p$b2 - id0 + 1L; d_v <- i2 - i1
    max_d <- min(nb - 1L, 120L); mu_d <- numeric(max_d + 1L)
    sub_d_dt <- data.table(d = d_v, bal = sub_p$bal)[d <= max_d, .(s = sum(bal)), by = d]
    mu_d[sub_d_dt$d + 1L] <- sub_d_dt$s / (nb - sub_d_dt$d)
    M_oe <- matrix(0, nb, nb)
    keep_d <- d_v <= max_d & mu_d[pmin(d_v, max_d) + 1L] > 0
    oe_vals <- sub_p$bal[keep_d] / mu_d[d_v[keep_d] + 1L]
    M_oe[cbind(i1[keep_d], i2[keep_d])] <- oe_vals; M_oe[cbind(i2[keep_d], i1[keep_d])] <- oe_vals
    sub_lp <- lp_far[chr1 == ch]
    b1_idx <- as.integer(sub_lp$s1 / 20000L) + 1L; b2_idx <- as.integer(sub_lp$s2 / 20000L) + 1L
    ok_lp <- b1_idx >= 6L & b1_idx <= nb - 5L & b2_idx >= 6L & b2_idx <= nb - 5L
    for (li in which(ok_lp)) {
      r_c <- b1_idx[li]; c_c <- b2_idx[li]
      patch <- M_oe[(r_c - 5L):(r_c + 5L), (c_c - 5L):(c_c + 5L)]
      if (sum(patch > 0) >= 20L) { apa_sum <- apa_sum + patch; n_valid <- n_valid + 1L }
    }
  }
  apa_mean <- apa_sum / max(1L, n_valid)
  ctr <- apa_mean[6, 6]; ll <- as.vector(apa_mean[9:11, 1:3])
  bg_c <- c(as.vector(apa_mean[1:3, 1:3]), as.vector(apa_mean[1:3, 9:11]),
            as.vector(apa_mean[9:11, 1:3]), as.vector(apa_mean[9:11, 9:11]))
  data.table(
    regime   = regime_nm,
    genotype = geno_nm,
    distal_loops_tested = n_valid,
    APA_score = round(ctr / mean(bg_c), 2),
    P2LL      = round(ctr / mean(ll), 2),
    Z_score   = round((ctr - mean(ll)) / max(sd(ll), 1e-4), 2)
  )
}

lp_nat_B_top <- lp_nat_B[(s2 - s1) >= 140000L & (s2 - s1) <= 2000000L][order(qval, -cnt)][1:nrow(lp_nat_A[(s2 - s1) >= 140000L & (s2 - s1) <= 2000000L])]
apa_bench_dt <- rbindlist(list(
  calc_apa_metrics(m20_A, lp_nat_A,     "A056", "Native"),
  calc_apa_metrics(m20_B, lp_nat_B,     "RB",   "Native"),
  calc_apa_metrics(m20_A, lp_nat_A,     "A056", "Rank-matched"),
  calc_apa_metrics(m20_B, lp_nat_B_top, "RB",   "Rank-matched"),
  calc_apa_metrics(m20_A, lp_eq_A,      "A056", "eq33M"),
  calc_apa_metrics(m20_B, lp_eq_B,      "RB",   "eq33M")
))
rm(m20_A, m20_B); gc()

depth_bench_dt <- rbindlist(list(
  data.table(
    regime = "Native (full depth)", genotype = "A056", valid_pairs_M = 56.63, cis_contacts_M = 46.59,
    saddle_Delta_r = lit$saddle_A056$strength,
    n_TADs = nrow(f3_obj$domains[genotype == "A056"]), median_TAD_kb = median(f3_obj$domains[genotype == "A056", width]) / 1e3,
    median_ins_Z = median(f3_obj$boundaries[genotype == "A056", ins_z]), median_prominence = median(f3_obj$boundaries[genotype == "A056", prominence]),
    total_loops_q05 = nrow(lp_nat_A), distal_loops_ge140kb = apa_bench_dt[regime == "Native" & genotype == "A056", distal_loops_tested],
    DDI_pct = f3_obj$ppi_prop[genotype == "A056" & loop_type == "DDI", pct],
    PDI_pct = f3_obj$ppi_prop[genotype == "A056" & loop_type == "PDI", pct],
    PPI_pct = f3_obj$ppi_prop[genotype == "A056" & loop_type == "PPI", pct],
    APA_score = apa_bench_dt[regime == "Native" & genotype == "A056", APA_score],
    P2LL      = apa_bench_dt[regime == "Native" & genotype == "A056", P2LL],
    APA_Z     = apa_bench_dt[regime == "Native" & genotype == "A056", Z_score]
  ),
  data.table(
    regime = "Native (full depth)", genotype = "RB", valid_pairs_M = 72.46, cis_contacts_M = 57.38,
    saddle_Delta_r = lit$saddle_RB$strength,
    n_TADs = nrow(f3_obj$domains[genotype == "RB"]), median_TAD_kb = median(f3_obj$domains[genotype == "RB", width]) / 1e3,
    median_ins_Z = median(f3_obj$boundaries[genotype == "RB", ins_z]), median_prominence = median(f3_obj$boundaries[genotype == "RB", prominence]),
    total_loops_q05 = nrow(lp_nat_B), distal_loops_ge140kb = apa_bench_dt[regime == "Native" & genotype == "RB", distal_loops_tested],
    DDI_pct = f3_obj$ppi_prop[genotype == "RB" & loop_type == "DDI", pct],
    PDI_pct = f3_obj$ppi_prop[genotype == "RB" & loop_type == "PDI", pct],
    PPI_pct = f3_obj$ppi_prop[genotype == "RB" & loop_type == "PPI", pct],
    APA_score = apa_bench_dt[regime == "Native" & genotype == "RB", APA_score],
    P2LL      = apa_bench_dt[regime == "Native" & genotype == "RB", P2LL],
    APA_Z     = apa_bench_dt[regime == "Native" & genotype == "RB", Z_score]
  ),
  data.table(
    regime = "Rank-matched Top-6,099 distal", genotype = "RB", valid_pairs_M = 72.46, cis_contacts_M = 57.38,
    saddle_Delta_r = lit$saddle_RB$strength,
    n_TADs = nrow(f3_obj$domains[genotype == "RB"]), median_TAD_kb = median(f3_obj$domains[genotype == "RB", width]) / 1e3,
    median_ins_Z = median(f3_obj$boundaries[genotype == "RB", ins_z]), median_prominence = median(f3_obj$boundaries[genotype == "RB", prominence]),
    total_loops_q05 = nrow(lp_nat_B_top), distal_loops_ge140kb = apa_bench_dt[regime == "Rank-matched" & genotype == "RB", distal_loops_tested],
    DDI_pct = round(100 * mean(lp_nat_B_top$loop_type == "DDI"), 2),
    PDI_pct = round(100 * mean(lp_nat_B_top$loop_type == "PDI"), 2),
    PPI_pct = round(100 * mean(lp_nat_B_top$loop_type == "PPI"), 2),
    APA_score = apa_bench_dt[regime == "Rank-matched" & genotype == "RB", APA_score],
    P2LL      = apa_bench_dt[regime == "Rank-matched" & genotype == "RB", P2LL],
    APA_Z     = apa_bench_dt[regime == "Rank-matched" & genotype == "RB", Z_score]
  ),
  data.table(
    regime = "Equalized 33M cis (eq33M)", genotype = "A056", valid_pairs_M = 33.00, cis_contacts_M = 33.00,
    saddle_Delta_r = sad_A_vc,
    n_TADs = nrow(tad_eq_A$domains), median_TAD_kb = median(tad_eq_A$domains$width) / 1e3,
    median_ins_Z = median(tad_eq_A$boundaries$ins_z), median_prominence = median(tad_eq_A$boundaries$prominence),
    total_loops_q05 = nrow(lp_eq_A), distal_loops_ge140kb = apa_bench_dt[regime == "eq33M" & genotype == "A056", distal_loops_tested],
    DDI_pct = eq33m_ppi_prop[genotype == "A056" & loop_type == "DDI", pct],
    PDI_pct = eq33m_ppi_prop[genotype == "A056" & loop_type == "PDI", pct],
    PPI_pct = eq33m_ppi_prop[genotype == "A056" & loop_type == "PPI", pct],
    APA_score = apa_bench_dt[regime == "eq33M" & genotype == "A056", APA_score],
    P2LL      = apa_bench_dt[regime == "eq33M" & genotype == "A056", P2LL],
    APA_Z     = apa_bench_dt[regime == "eq33M" & genotype == "A056", Z_score]
  ),
  data.table(
    regime = "Equalized 33M cis (eq33M)", genotype = "RB", valid_pairs_M = 33.00, cis_contacts_M = 33.00,
    saddle_Delta_r = sad_B_ds,
    n_TADs = nrow(tad_eq_B$domains), median_TAD_kb = median(tad_eq_B$domains$width) / 1e3,
    median_ins_Z = median(tad_eq_B$boundaries$ins_z), median_prominence = median(tad_eq_B$boundaries$prominence),
    total_loops_q05 = nrow(lp_eq_B), distal_loops_ge140kb = apa_bench_dt[regime == "eq33M" & genotype == "RB", distal_loops_tested],
    DDI_pct = eq33m_ppi_prop[genotype == "RB" & loop_type == "DDI", pct],
    PDI_pct = eq33m_ppi_prop[genotype == "RB" & loop_type == "PDI", pct],
    PPI_pct = eq33m_ppi_prop[genotype == "RB" & loop_type == "PPI", pct],
    APA_score = apa_bench_dt[regime == "eq33M" & genotype == "RB", APA_score],
    P2LL      = apa_bench_dt[regime == "eq33M" & genotype == "RB", P2LL],
    APA_Z     = apa_bench_dt[regime == "eq33M" & genotype == "RB", Z_score]
  )
))

cat("==== [4/4] Compartment & Interaction-Class Stratified Anchor Enrichment ====\n")
si20 <- Seqinfo(seqnames = chrom_sizes$chr, seqlengths = chrom_sizes$len)
bins20_all <- tileGenome(si20, tilewidth = 20000L, cut.last.tile.in.chrom = TRUE)
comp_valid <- f3_obj$comp_dt[!is.na(PC_A056) & !is.na(PC_RB)]
bins20_gr  <- bins20_all[overlapsAny(bins20_all, GRanges(comp_valid$chr, IRanges(comp_valid$start + 1L, comp_valid$end)))]

eval_anchor_strata <- function(lp_raw, gv, mode_lbl) {
  lp <- lp_raw[qval < 1e-3 & (s2 - s1) >= 40000L & (s2 - s1) <= 500000L]
  cA_dt <- if (gv == "A056") comp_valid[PC_A056 > 0] else comp_valid[PC_RB > 0]
  cB_dt <- if (gv == "A056") comp_valid[PC_A056 < 0] else comp_valid[PC_RB < 0]
  cA_gr <- GRanges(cA_dt$chr, IRanges(cA_dt$start + 1L, cA_dt$end))
  cB_gr <- GRanges(cB_dt$chr, IRanges(cB_dt$start + 1L, cB_dt$end))
  binsA_gr <- bins20_gr[overlapsAny(bins20_gr, cA_gr)]

  g1 <- GRanges(lp$chr1, IRanges(lp$s1 + 1L, lp$e1))
  g2 <- GRanges(lp$chr2, IRanges(lp$s2 + 1L, lp$e2))
  inA1 <- overlapsAny(g1, cA_gr); inA2 <- overlapsAny(g2, cA_gr)
  inB1 <- overlapsAny(g1, cB_gr); inB2 <- overlapsAny(g2, cB_gr)
  p1 <- overlapsAny(g1, prom_gr); p2 <- overlapsAny(g2, prom_gr)

  strata <- list(
    list(code = "All",        label = "All loops (vs genome)",       sub = lp,              bg = bins20_gr),
    list(code = "CompA",      label = "Compartment A (vs genome)",   sub = lp[inA1 & inA2], bg = bins20_gr),
    list(code = "CompA_inBg", label = "Compartment A (vs Comp-A bg)",sub = lp[inA1 & inA2], bg = binsA_gr),
    list(code = "CompB",      label = "Compartment B (vs genome)",   sub = lp[inB1 & inB2], bg = bins20_gr),
    list(code = "Promoter",   label = "Promoter PPI+PDI (vs genome)",sub = lp[p1 | p2],     bg = bins20_gr),
    list(code = "Distal_DDI", label = "Distal DDI (vs genome)",      sub = lp[!p1 & !p2],   bg = bins20_gr)
  )
  rows <- list()
  for (st in strata) {
    sl <- st$sub; bg <- st$bg
    anc <- unique(c(GRanges(sl$chr1, IRanges(sl$s1 + 1L, sl$e1)), GRanges(sl$chr2, IRanges(sl$s2 + 1L, sl$e2))))
    is_anc <- overlapsAny(bg, anc)
    for (mk in c("H3K4me3", "H3K27ac", "ATAC", "H3K27me3")) {
      pk <- to_gr(cs_obj$final_anno[[paste0(gv, "_", mk)]])
      has_pk <- overlapsAny(bg, pk)
      ft <- fisher.test(table(factor(is_anc, levels = c(TRUE, FALSE)), factor(has_pk, levels = c(TRUE, FALSE))))
      rows[[length(rows) + 1L]] <- data.table(
        depth_mode  = mode_lbl,
        genotype    = gv,
        stratum_code= st$code,
        stratum     = st$label,
        n_loops     = nrow(sl),
        anchor_bins = sum(is_anc),
        bg_bins     = length(bg),
        assay       = ifelse(mk == "ATAC", "ATAC-seq", mk),
        anchor_overlap_pct = round(100 * mean(has_pk[is_anc]), 2),
        bg_overlap_pct     = round(100 * mean(has_pk[!is_anc]), 2),
        odds_ratio  = round(as.numeric(ft$estimate), 3),
        ci_low      = round(ft$conf.int[1], 3),
        ci_high     = round(ft$conf.int[2], 3),
        pvalue      = ft$p.value
      )
    }
  }
  rbindlist(rows)
}

anchor_strat_dt <- rbindlist(list(
  eval_anchor_strata(lp_nat_A, "A056", "Native"),
  eval_anchor_strata(lp_nat_B, "RB",   "Native"),
  eval_anchor_strata(lp_eq_A,  "A056", "eq33M"),
  eval_anchor_strata(lp_eq_B,  "RB",   "eq33M")
))

write_tsv_xlsx(depth_bench_dt,  file.path(DIR_TABLE, "17_HiC等深抽样eq33M与原生深度TAD及Loop基准对比表"), "HiC_depth_benchmark")
write_tsv_xlsx(anchor_strat_dt, file.path(DIR_TABLE, "18_染色质环锚点分A_B区室与互作类型富集检验表"),    "Anchor_stratified_OR")

f3_obj$depth_bench    <- depth_bench_dt
f3_obj$apa_bench      <- apa_bench_dt
f3_obj$eq33m_ppi_prop <- eq33m_ppi_prop
f3_obj$eq33m_domains  <- eq33m_domains_dt
f3_obj$eq33m_bounds   <- eq33m_boundaries_dt
f3_obj$anchor_strat   <- anchor_strat_dt

tmp_rds <- tempfile(fileext = ".rds")
saveRDS(f3_obj, tmp_rds)
file.copy(tmp_rds, file.path(DIR_CACHE, "fig3_all_data.rds"), overwrite = TRUE)
unlink(tmp_rds)

cat("\n=== Hi-C Depth & Rank-Matched Benchmark Summary ===\n")
print(depth_bench_dt)
cat("\n=== Stratified Anchor OR (Native) ===\n")
print(anchor_strat_dt[depth_mode == "Native" & stratum_code %in% c("All", "CompA", "CompA_inBg", "CompB")], nrows = 40)
cat("==== Major Comment 4 calculation & cache update complete! ====\n")
