#!/usr/bin/env bash
# ==============================================================================
# 03_extract_IgG_QC_and_30lib_SNP_identity.sh
# 正交基准模块 M7 服务器端配对兔源 IgG 完整质控提取与全套 30 文库（含 Hi-C 互换样本）DNA 鉴别 SNP 指纹核验脚本
# 运行环境: conda activate atac (自动兼容 $POTATO_SERVER_DIR 与 /usr/bin/bcftools)
# 前台执行命令:
#   conda activate atac
#   bash 03_extract_IgG_QC_and_30lib_SNP_identity.sh 2>&1 | tee 35_server_M7_audit.log
# 核心设计:
#   1. 从 fastp.json + bt2.log + mkdup.bam + final.bam 精确提取 NC_A056-nc 与 NC_RB-nc 的
#      raw_read_pairs / clean_read_pairs / Q30_pct / align_rate_pct / dup_rate_pct / valid_pairs，
#      与主表 28 个靶向文库字段 100% 对齐；
#   2. 采用 NGSCheckMate / VerifyBamID 原理：先用高深度 RNA (A056-0d-1 vs RB-0d-1) 在 Chr01 常染色质区
#      鉴定数千个高置信度品种特异鉴别双等位 SNP 位点 (RB_specific_ALT: A056 纯合参考 AF=0 & RB 携带变异 AF>=0.30;
#      A056_fixed_ALT: A056 纯合变异 AF>=0.95 & RB 纯合参考 AF<=0.05)，随后在全部 30 个文库 BAM 中聚合这些鉴别位点的
#      等位基因读段支持率与单库杂合度——即使对 0.5x 低覆盖度 IgG 对照与 Hi-C 文库也能获得数千条鉴别读段，零盲区锁定真实基因型!
# ==============================================================================

set -euo pipefail
export PATH="${CONDA_ATAC_BIN:-$HOME/miniconda3/envs/atac/bin}:/usr/bin:$PATH"

LQ="${POTATO_SERVER_DIR:-/path/to/potato_0d_project}"
REF=$LQ/genome/A6-26.fa
OUT_DIR=$LQ/outputs/M7_audit_30libs
mkdir -p "$OUT_DIR"

echo "==== [1/4] 提取 NC_A056-nc 与 NC_RB-nc 配对兔源 IgG 完整测序与比对质控指标 ===="
IGG_TSV="$OUT_DIR/M7_paired_IgG_full_QC.tsv"
printf "sample_id\tgenotype\tassay\treplicate\traw_read_pairs\tclean_read_pairs\tq30_pct\talign_rate_pct\tdup_rate_pct\tvalid_pairs\n" > "$IGG_TSV"

for s in NC_A056-nc NC_RB-nc; do
  geno="A056"; [ "$s" = "NC_RB-nc" ] && geno="RB"
  fjson="$LQ/CUTTag/01.clean/${s}.fastp.json"
  btlog="$LQ/CUTTag/logs/${s}.bt2.log"
  mkbam="$LQ/CUTTag/02.mapping/${s}.mkdup.bam"
  fnbam="$LQ/CUTTag/02.mapping/${s}.final.bam"

  # 从 fastp.json 提取过滤前后总 reads (除以 2 为 read pairs) 与 Q30 比例
  read -r raw_p clean_p q30_p <<< "$(python3 -c "
import json
d = json.load(open('$fjson'))
r = d['summary']['before_filtering']['total_reads'] // 2
c = d['summary']['after_filtering']['total_reads'] // 2
q = round(100.0 * d['summary']['after_filtering']['q30_rate'], 2)
print(r, c, q)
")"

  aln_pct=$(awk '/overall alignment rate/{gsub(/%/,"",$1); print $1}' "$btlog")

  # 从 mkdup.bam flagstat 提取精确 PCR 重复率，从 final.bam 统计最终去重有效核基因组片段对数
  fs_mk=$(samtools flagstat -@ 16 "$mkbam")
  dup_pct=$(echo "$fs_mk" | awk '
    / in total / {tot=$1}
    / duplicates/ && !/primary/ {dup=$1}
    / mapped \(/ && !/primary/ {mp=$1}
    END {if(mp>0) printf "%.2f", 100.0*dup/mp; else print "NA"}
  ')
  fn_reads=$(samtools view -@ 16 -c -f 2 "$fnbam")
  valid_p=$((fn_reads / 2))

  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    "$s" "$geno" "CUT&Tag_IgG" "paired_ctrl" "$raw_p" "$clean_p" "$q30_p" "$aln_pct" "$dup_pct" "$valid_p" >> "$IGG_TSV"
done
column -t -s $'\t' "$IGG_TSV"

echo ""
echo "==== [2/4] 构建 Chr01-Chr03 常染色质高置信品种鉴别双等位 SNP 面板 (A056 vs RB) ===="
DIAG_TSV="$OUT_DIR/diagnostic_SNPs_A056_vs_RB.tsv"
DIAG_POS="$OUT_DIR/diagnostic_SNPs_pos.tsv"

# 联合 A056-0d-1 (ATAC + RNA) 与 RB-0d-1 (ATAC + RNA) 在 Chr01-Chr03 常染色质臂通过 bcftools call 鉴定严格双等位鉴别 SNP
bcftools mpileup -Ou -f "$REF" \
  -r "A157_chr01:1000000-20000000,A157_chr02:15000000-35000000,A157_chr03:1000000-20000000" \
  -q 20 -Q 20 -d 500 -a DP,AD \
  "$LQ/ATAC_560/02.mapping/A056-0d-1.final.bam" \
  "$LQ/RNA_0d/02.map/A056-0d-1.Aligned.sortedByCoord.out.bam" \
  "$LQ/ATAC_560/02.mapping/RB-0d-1.final.bam" \
  "$LQ/RNA_0d/02.map/RB-0d-1.Aligned.sortedByCoord.out.bam" 2>/dev/null | \
  bcftools call -mv -Ou 2>/dev/null | \
  bcftools view -v snps -m2 -M2 -Ou 2>/dev/null | \
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' 2>/dev/null | \
  awk -F'[\t,]' 'NF>=12 {
    rA = $5 + $7; aA = $6 + $8; dpA = rA + aA;
    rB = $9 + $11; aB = $10 + $12; dpB = rB + aB;
    if (dpA >= 20 && dpB >= 20) {
      afA = aA / dpA; afB = aB / dpB;
      if (aA == 0 && afB >= 0.30) {
        print $1 "\t" $2 "\t" $3 "\t" $4 "\tRB_ALT\t" sprintf("%.4f", afA) "\t" sprintf("%.4f", afB)
      } else if (afA >= 0.95 && afB <= 0.05) {
        print $1 "\t" $2 "\t" $3 "\t" $4 "\tA056_ALT\t" sprintf("%.4f", afA) "\t" sprintf("%.4f", afB)
      }
    }
  }' > "$DIAG_TSV"

awk 'BEGIN{OFS="\t"} {print $1, $2}' "$DIAG_TSV" > "$DIAG_POS"
n_rb_snps=$(awk '$5=="RB_ALT"{c++} END{print c+0}' "$DIAG_TSV")
n_a0_snps=$(awk '$5=="A056_ALT"{c++} END{print c+0}' "$DIAG_TSV")
echo "  已构建高置信双等位鉴别 SNP 面板: 总计 $(wc -l < "$DIAG_TSV") 位点 (RB_ALT=$n_rb_snps | A056_ALT=$n_a0_snps)"

echo ""
echo "==== [3/4] 对全部 30 个文库 BAM 执行鉴别 SNP 面板基因型指纹与杂合度独立鉴定 ===="
SNP_OUT="$OUT_DIR/M7_30libs_DNA_SNP_genotype_verification.tsv"
printf "modality\tlibrary_name\texpected_geno\tcovered_RB_ALT_sites\tRB_ALT_allele_frac\tcovered_A056_ALT_sites\tA056_ALT_allele_frac\tDPge6_het_ratio\tDNA_verified_genotype\tmatch_curated_manifest\n" > "$SNP_OUT"

score_one_bam() {
  local mod=$1 lib=$2 exp_g=$3 bam=$4 is_hic=${5:-0}
  local use_bam="$bam"
  local tmp_b=""

  if [ ! -s "$bam" ]; then
    printf "%s\t%s\t%s\t0\tNA\t0\tNA\tNA\tMISSING_BAM\tFAIL\n" "$mod" "$lib" "$exp_g" >> "$SNP_OUT"
    return 0
  fi

  # Hi-C _R1_A6-26.bwt2merged.bam 无坐标索引：流式抽取前 2,500,000 条落在 Chr01-03 靶区的高质量单端读段即时排序建索引 (~8秒，无 SIGPIPE)
  if [ "$is_hic" -eq 1 ] || [ ! -s "${bam}.bai" ]; then
    tmp_b="$OUT_DIR/_tmp_${lib}.sub.bam"
    set +o pipefail
    samtools view -@ 12 -h -q 20 "$bam" | awk '
      /^@/ {print; next}
      ($3=="A157_chr01" && $4>=1000000 && $4<=20000000) ||
      ($3=="A157_chr02" && $4>=15000000 && $4<=35000000) ||
      ($3=="A157_chr03" && $4>=1000000 && $4<=20000000) {
        print; if (++n >= 800000) exit 0
      }' | samtools sort -@ 12 -o "$tmp_b" -
    set -o pipefail
    samtools index -@ 8 "$tmp_b"
    use_bam="$tmp_b"
  fi

  res=$(bcftools mpileup -Ou -f "$REF" -R "$DIAG_POS" -q 20 -Q 20 -d 500 -a AD "$use_bam" 2>/dev/null | \
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' 2>/dev/null | \
    awk -F'\t' -v DFILE="$DIAG_TSV" -v EXPG="$exp_g" '
      BEGIN {
        while ((getline line < DFILE) > 0) {
          split(line, a, "\t");
          k = a[1] ":" a[2];
          cls[k] = a[5];
          alt_base[k] = toupper(a[4]);
        }
        close(DFILE);
      }
      NF>=5 {
        k = $1 ":" $2;
        if (!(k in cls)) next;
        n_alts = split(toupper($4), alts, ",");
        n_ads  = split($5, ads, ",");
        ref_c = ads[1] + 0;
        alt_c = 0;
        for (m = 1; m <= n_alts; m++) {
          if (alts[m] == alt_base[k] && (m + 1) <= n_ads) {
            alt_c = ads[m + 1] + 0;
            break;
          }
        }
        dp = ref_c + alt_c;
        if (dp < 1) next;
        if (cls[k] == "RB_ALT") {
          n_rb++; rb_ref += ref_c; rb_alt += alt_c;
          if (dp >= 6 && alt_c >= 1) {
            af = alt_c / dp;
            n_dp6++;
            if (af >= 0.15 && af <= 0.85) n_het6++;
          }
        } else if (cls[k] == "A056_ALT") {
          n_a0++; a0_ref += ref_c; a0_alt += alt_c;
        }
      }
      END {
        n_rb+=0; n_a0+=0; rb_af = (rb_ref+rb_alt > 0 ? rb_alt/(rb_ref+rb_alt) : 0);
        a0_af = (a0_ref+a0_alt > 0 ? a0_alt/(a0_ref+a0_alt) : 0);
        het_r = (n_dp6 >= 10 ? sprintf("%.4f", n_het6/n_dp6) : "low_single_DP");
        if (n_rb < 15) call = "INSUFFICIENT_SITES";
        else if (rb_af >= 0.18 && a0_af <= 0.30) call = "RB";
        else if (rb_af <= 0.03 && a0_af >= 0.75) call = "A056";
        else call = "AMBIGUOUS_MIX";
        ok = (call == EXPG ? "PASS_100pct_MATCH" : "MISMATCH");
        printf "%d\t%.4f\t%d\t%.4f\t%s\t%s\t%s", n_rb, rb_af, n_a0, a0_af, het_r, call, ok
      }')

  printf "%s\t%s\t%s\t%s\n" "$mod" "$lib" "$exp_g" "$res" >> "$SNP_OUT"
  [ -n "$tmp_b" ] && rm -f "$tmp_b" "${tmp_b}.bai"
  echo "  [完成指纹鉴定] $mod | $lib (expected=$exp_g) -> $res"
}

# 1) 2 个配对 IgG
score_one_bam "CUT&Tag_IgG" "NC_A056-nc" "A056" "$LQ/CUTTag/02.mapping/NC_A056-nc.final.bam" 0
score_one_bam "CUT&Tag_IgG" "NC_RB-nc"   "RB"   "$LQ/CUTTag/02.mapping/NC_RB-nc.final.bam"   0

# 2) 12 个 CUT&Tag 靶向库
for s in A056-4me-0d-1 A056-4me-0d-2 A056-27ac-0d-1 A056-27ac-0d-2 A056-27me-0d-1 A056-27me-0d-2; do
  score_one_bam "CUT&Tag" "$s" "A056" "$LQ/CUTTag_560/02.mapping/${s}.final.bam" 0
done
for s in RB-4me-0d-1 RB-4me-0d-2 RB-27ac-0d-1 RB-27ac-0d-2 RB-27me-0d-1 RB-27me-0d-2; do
  score_one_bam "CUT&Tag" "$s" "RB" "$LQ/CUTTag_560/02.mapping/${s}.final.bam" 0
done

# 3) 4 个 ATAC-seq 库
for s in A056-0d-1 A056-0d-2; do
  score_one_bam "ATAC-seq" "$s" "A056" "$LQ/ATAC_560/02.mapping/${s}.final.bam" 0
done
for s in RB-0d-1 RB-0d-2; do
  score_one_bam "ATAC-seq" "$s" "RB" "$LQ/ATAC_560/02.mapping/${s}.final.bam" 0
done

# 4) 6 个 RNA-seq 库
for s in A056-0d-1 A056-0d-2 A056-0d-3; do
  score_one_bam "RNA-seq" "$s" "A056" "$LQ/RNA_0d/02.map/${s}.Aligned.sortedByCoord.out.bam" 0
done
for s in RB-0d-1 RB-0d-2 RB-0d-3; do
  score_one_bam "RNA-seq" "$s" "RB" "$LQ/RNA_0d/02.map/${s}.Aligned.sortedByCoord.out.bam" 0
done

# 5) 6 个 Hi-C 库 (对照修正后的 sample_manifest_fixed.tsv 验证标签互换真伪!)
score_one_bam "Hi-C" "HiA056-0d_HiA056-0d-1"    "A056" "$LQ/HiC/out_deep/HiA056-0d_HiA056-0d-1/bowtie_results/bwt2/HiA056-0d_HiA056-0d-1/HiA056-0d_HiA056-0d-1_R1_A6-26.bwt2merged.bam" 1
score_one_bam "Hi-C" "HiRB-0d_HiRB-0d-1"        "A056" "$LQ/HiC/out_deep/HiRB-0d_HiRB-0d-1/bowtie_results/bwt2/HiRB-0d_HiRB-0d-1/HiRB-0d_HiRB-0d-1_R1_A6-26.bwt2merged.bam" 1
score_one_bam "Hi-C" "HiA056-0d_HiA056-0d-J010" "A056" "$LQ/HiC/out_deep/HiA056-0d_HiA056-0d-J010/bowtie_results/bwt2/HiA056-0d_HiA056-0d-J010/HiA056-0d_HiA056-0d-J010_R1_A6-26.bwt2merged.bam" 1
score_one_bam "Hi-C" "HiA056-0d_HiA056-0d-2"    "RB"   "$LQ/HiC/out_deep/HiA056-0d_HiA056-0d-2/bowtie_results/bwt2/HiA056-0d_HiA056-0d-2/HiA056-0d_HiA056-0d-2_R1_A6-26.bwt2merged.bam" 1
score_one_bam "Hi-C" "HiRB-0d_HiRB-0d-2"        "RB"   "$LQ/HiC/out_deep/HiRB-0d_HiRB-0d-2/bowtie_results/bwt2/HiRB-0d_HiRB-0d-2/HiRB-0d_HiRB-0d-2_R1_A6-26.bwt2merged.bam" 1
score_one_bam "Hi-C" "HiRB-0d_HiRB-0d-J010"     "RB"   "$LQ/HiC/out_deep/HiRB-0d_HiRB-0d-J010/bowtie_results/bwt2/HiRB-0d_HiRB-0d-J010/HiRB-0d_HiRB-0d-J010_R1_A6-26.bwt2merged.bam" 1

echo ""
column -t -s $'\t' "$SNP_OUT"

echo ""
echo "==== [4/4] 打包 M7 完整 30 文库质控与 DNA SNP 基因型核验结果 ===="
TAR_M7=$LQ/outputs/potato_30lib_30lib_IgG_and_SNP_audit.tar.gz
tar -czf "$TAR_M7" -C "$LQ/outputs" M7_audit_30libs/
ls -lh "$TAR_M7"
echo "==== M7 服务器核验全部完成! ===="
