#!/usr/bin/env bash
# ==============================================================================
# 02_rerun_RNAseq_STAR_mm10_benchmark.sh
# 正交基准模块 M4 服务器端 STAR 宽松错配阈值敏感性重比对脚本 (前台顺序运行规范版)
# 运行环境: conda activate rna
# 前台执行命令:
#   conda activate rna
#   bash 02_rerun_RNAseq_STAR_mm10_benchmark.sh 2>&1 | tee 34_server_M4_RNA0d_mm10.log
# 用途:
#   复用 $POTATO_SERVER_DIR 下已质控的 6 个 0d clean FASTQ，
#   将原脚本严苛的 --outFilterMismatchNmax 2 放宽为标准异质四倍体容错参数:
#     --outFilterMismatchNmax 10 --outFilterMismatchNoverReadLmax 0.04
#   独立输出至 $POTATO_SERVER_DIR (绝不覆盖原 RNA_0d/ 目录)，
#   生成新的计数矩阵、TPM 矩阵与未比对率对比汇总表，并打包轻量归档 (<5 MB) 供拉回本地核验。
# ==============================================================================

set -euo pipefail
ulimit -n 65536 2>/dev/null || ulimit -n "$(ulimit -Hn)" 2>/dev/null || true
export PATH="${CONDA_RNA_BIN:-$HOME/miniconda3/envs/rna/bin}:${CONDA_ATAC_BIN:-$HOME/miniconda3/envs/atac/bin}:/usr/bin:$PATH"

LQ="${POTATO_SERVER_DIR:-/path/to/potato_0d_project}"
GTF="${POTATO_GTF:-$LQ/genome/A6-26.anno.gtf}"
OLD_ROOT=$LQ/RNA_0d
NEW_ROOT=$LQ/RNA_0d_mm10
OUT_TAR=$LQ/outputs/potato_mm10_RNA0d_mm10_tables.tar.gz
THREADS=48

mkdir -p "$NEW_ROOT"/{02.map,03.count,logs} "$LQ/outputs"

IDX=""
for d in "$LQ/STAR_A6-26" "$LQ/genome/index" "$LQ/genome/GenomeDir"; do
  if [ -s "$d/SA" ] && [ -s "$d/genomeParameters.txt" ]; then
    IDX="$d"
    break
  fi
done
if [ -z "$IDX" ]; then
  echo "[错误] 未找到 STAR 索引目录"
  exit 1
fi
echo "==== [1/3] STAR 宽松错配重比对 (--outFilterMismatchNmax 10 --outFilterMismatchNoverReadLmax 0.04) ===="
echo "  索引: $IDX | GTF: $GTF | 线程: $THREADS"

SAMPLES="A056-0d-1 A056-0d-2 A056-0d-3 RB-0d-1 RB-0d-2 RB-0d-3"

for s in $SAMPLES; do
  fq1="$OLD_ROOT/01.clean/${s}_1.clean.fq.gz"
  fq2="$OLD_ROOT/01.clean/${s}_2.clean.fq.gz"
  if [ ! -s "$fq1" ] || [ ! -s "$fq2" ]; then
    echo "[错误] 缺少 clean FASTQ: $fq1"
    exit 1
  fi
  if grep -q 'Uniquely mapped reads %' "$NEW_ROOT/02.map/${s}.Log.final.out" 2>/dev/null; then
    echo "  [跳过已完成] $s"
    continue
  fi
  echo "  [开始比对 $(date +%T)] $s"
  rm -rf "$NEW_ROOT/02.map/${s}._STARtmp"
  STAR --runThreadN "$THREADS" --twopassMode Basic --quantMode GeneCounts \
    --genomeDir "$IDX" --alignIntronMin 20 --alignIntronMax 50000 \
    --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 12 --limitBAMsortRAM 30000000000 \
    --sjdbOverhang 149 \
    --outFilterMismatchNmax 10 --outFilterMismatchNoverReadLmax 0.04 \
    --outSJfilterReads Unique --outSAMmultNmax 1 --outSAMmapqUnique 60 \
    --readFilesCommand pigz -dc --readFilesIn "$fq1" "$fq2" \
    --outFileNamePrefix "$NEW_ROOT/02.map/${s}." > "$NEW_ROOT/logs/${s}.star.log" 2>&1
  samtools index -@ 16 "$NEW_ROOT/02.map/${s}.Aligned.sortedByCoord.out.bam"
  echo "  [完成 $(date +%T)] $s | $(grep 'Uniquely mapped reads %' "$NEW_ROOT/02.map/${s}.Log.final.out" | tr -s ' \t' ' ')"
done

echo "==== [2/3] 保持完全一致链特异性参数运行 featureCounts 并计算 TPM ===="
STRAND_S=$(awk 'NR>4{f+=$3; r+=$4} END{if(f>3*r) print 1; else if(r>3*f) print 2; else print 0}' "$NEW_ROOT/02.map/A056-0d-1.ReadsPerGene.out.tab")
echo "  链特异性参数 -s $STRAND_S"

BAMS=""
for s in $SAMPLES; do
  BAMS="$BAMS $NEW_ROOT/02.map/${s}.Aligned.sortedByCoord.out.bam"
done

featureCounts -T "$THREADS" -p --countReadPairs -t exon -g gene_id -s "$STRAND_S" \
  -a "$GTF" -o "$NEW_ROOT/03.count/counts_raw_mm10.txt" $BAMS > "$NEW_ROOT/logs/featureCounts_mm10.log" 2>&1

{
  printf "Gene_ID"
  for s in $SAMPLES; do printf "\t%s" "$s"; done
  printf "\n"
  awk 'NR>2{printf "%s", $1; for(i=7;i<=NF;i++) printf "\t%s", $i; print ""}' "$NEW_ROOT/03.count/counts_raw_mm10.txt"
} > "$NEW_ROOT/03.count/RNA_0d_mm10_count_matrix.tsv"

awk -v SS="$SAMPLES" 'BEGIN{n=split(SS,S," ")}
  NR>2{g[++m]=$1; L[m]=$6; for(i=1;i<=n;i++) C[m,i]=$(6+i)}
  END{
    for(i=1;i<=n;i++) for(j=1;j<=m;j++){rpk[j,i]=(L[j]>0 ? C[j,i]/(L[j]/1000) : 0); tot[i]+=rpk[j,i]}
    printf "Gene_ID"; for(i=1;i<=n;i++) printf "\t%s", S[i]; print ""
    for(j=1;j<=m;j++){printf "%s", g[j]; for(i=1;i<=n;i++) printf "\t%.4f", (tot[i]>0 ? rpk[j,i]/tot[i]*1e6 : 0); print ""}
  }' "$NEW_ROOT/03.count/counts_raw_mm10.txt" > "$NEW_ROOT/03.count/RNA_0d_mm10_TPM_matrix.tsv"

OUTQ="$NEW_ROOT/QC_summary_RNA0d_mm10_vs_mm2.tsv"
printf "sample\tinput_pairs\tmm2_unique_pct\tmm10_unique_pct\tmm10_multi_pct\tmm10_too_short_pct\tmm10_mismatch_rate\tmm10_fc_assigned_pairs\n" > "$OUTQ"
col=2
for s in $SAMPLES; do
  lf_old="$OLD_ROOT/02.map/${s}.Log.final.out"
  lf_new="$NEW_ROOT/02.map/${s}.Log.final.out"
  inp=$(awk -F'|' '/Number of input reads/{gsub(/[ \t]/,"",$2); print $2}' "$lf_new")
  uq_old=$(awk -F'|' '/Uniquely mapped reads %/{gsub(/[ \t]/,"",$2); print $2}' "$lf_old")
  uq_new=$(awk -F'|' '/Uniquely mapped reads %/{gsub(/[ \t]/,"",$2); print $2}' "$lf_new")
  mu_new=$(awk -F'|' '/% of reads mapped to multiple loci/{gsub(/[ \t]/,"",$2); print $2}' "$lf_new")
  ts_new=$(awk -F'|' '/% of reads unmapped: too short/{gsub(/[ \t]/,"",$2); print $2}' "$lf_new")
  mr_new=$(awk -F'|' '/Mismatch rate per base/{gsub(/[ \t]/,"",$2); print $2}' "$lf_new")
  as_new=$(awk -v c=$col -F'\t' '$1=="Assigned"{print $c}' "$NEW_ROOT/03.count/counts_raw_mm10.txt.summary")
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$s" "$inp" "$uq_old" "$uq_new" "$mu_new" "$ts_new" "$mr_new" "$as_new" >> "$OUTQ"
  col=$((col + 1))
done
column -t -s $'\t' "$OUTQ"

echo "==== [3/3] 打包轻量结果表供拉回 Mac ===="
tar -czf "$OUT_TAR" \
  -C "$NEW_ROOT" \
  QC_summary_RNA0d_mm10_vs_mm2.tsv \
  03.count/RNA_0d_mm10_count_matrix.tsv \
  03.count/RNA_0d_mm10_TPM_matrix.tsv \
  03.count/counts_raw_mm10.txt.summary \
  02.map/A056-0d-1.Log.final.out 02.map/A056-0d-2.Log.final.out 02.map/A056-0d-3.Log.final.out \
  02.map/RB-0d-1.Log.final.out   02.map/RB-0d-2.Log.final.out   02.map/RB-0d-3.Log.final.out
ls -lh "$OUT_TAR"
echo "==== 完成! 请将 $OUT_TAR 拉回本地交回重跑 DESeq2 敏感性对账 ===="
