#!/usr/bin/env bash
# 01_run_RNAseq_STAR_TPM_bigwig.sh — 在我方路径下重跑 6 个 0d RNA-seq 库 (fastp → STAR → featureCounts/TPM → CPM bw) 并打包全套 0d 数据
# 输入原始数据: $POTATO_SERVER_DIR
# 输出运行目录: $POTATO_SERVER_DIR
# 最终打包产物: $POTATO_SERVER_DIR

set -uo pipefail
shopt -s nullglob
source "$(conda info --base)/etc/profile.d/conda.sh"
ulimit -n 65536 2>/dev/null || ulimit -n "$(ulimit -Hn)" 2>/dev/null || true

LQ="${POTATO_SERVER_DIR:-/path/to/potato_0d_project}"
RAW="${POTATO_RAW_RNA_DIR:-$LQ/raw_fastq/RNA_0d}"
GTF="${POTATO_GTF:-$LQ/genome/A6-26.anno.gtf}"
BAMCOV="${BAMCOVERAGE_BIN:-bamCoverage}"
ROOT=$LQ/RNA_0d
STAGE=$LQ/outputs/potato_0d_data
TAR_OUT=$LQ/outputs/potato_0d_data.tar.gz
NP=3; T=32; FC_T=64

mkdir -p "$ROOT"/{00.rawlink,01.clean,02.map,03.count,04.bw,logs}
mkdir -p "$STAGE/04_RNA_0d"/{bw,counts_tpm,star_logs,ref_featurecounts}

IDX=""
for d in "$LQ/STAR_A6-26" "$LQ/genome/index" "$LQ/genome/GenomeDir"; do
  if [ -s "$d/SA" ] && [ -s "$d/genomeParameters.txt" ]; then IDX="$d"; break; fi
done
[ -n "$IDX" ] || { echo "[FAIL] 未找到完整 STAR 索引"; exit 1; }
echo "==== [0] STAR 索引: $IDX | GTF: $GTF ===="

PAIRS=("A056-0drep_1:A056-0d-1" "A056-0drep_2:A056-0d-2" "A056-0drep_3:A056-0d-3"
       "Rb-0drep_1:RB-0d-1"     "Rb-0drep_2:RB-0d-2"     "Rb-0drep_3:RB-0d-3")
SAMPLES=""
for p in "${PAIRS[@]}"; do
  raw=${p%:*}; s=${p#*:}; SAMPLES="$SAMPLES $s"
  r1=("$RAW/$raw"/*_R1.f*q.gz "$RAW/$raw"/*_1.f*q.gz)
  r2=("$RAW/$raw"/*_R2.f*q.gz "$RAW/$raw"/*_2.f*q.gz)
  [ ${#r1[@]} -eq 1 ] && [ ${#r2[@]} -eq 1 ] || { echo "[FAIL] $raw FASTQ 异常"; exit 1; }
  ln -sfn "${r1[0]}" "$ROOT/00.rawlink/${s}_R1.fq.gz"
  ln -sfn "${r2[0]}" "$ROOT/00.rawlink/${s}_R2.fq.gz"
done
SAMPLES=${SAMPLES# }

set +u; conda activate rna; set -u

map_one() {
  local s=$1 C=$ROOT/01.clean M=$ROOT/02.map B=$ROOT/04.bw L=$ROOT/logs
  if grep -q 'Uniquely mapped reads %' "$M/${s}.Log.final.out" 2>/dev/null && [ -s "$B/${s}.cpm.bw" ]; then
    echo "[skip 已完成] $s"; return 0
  fi
  echo "[start $(date +%T)] $s"
  [ -s "$C/$s.fastp.json" ] || fastp -i "$ROOT/00.rawlink/${s}_R1.fq.gz" -I "$ROOT/00.rawlink/${s}_R2.fq.gz" \
    -o "$C/${s}_1.clean.fq.gz" -O "$C/${s}_2.clean.fq.gz" -j "$C/$s.fastp.json" -h "$C/$s.fastp.html" -w 16 \
    2> "$L/$s.fastp.log" || { echo "[FAIL fastp] $s"; return 1; }
  if ! grep -q 'Uniquely mapped reads %' "$M/${s}.Log.final.out" 2>/dev/null; then
    rm -rf "$M/${s}._STARtmp"
    STAR --runThreadN "$T" --twopassMode Basic --quantMode GeneCounts \
      --genomeDir "$IDX" --alignIntronMin 20 --alignIntronMax 50000 \
      --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM 25000000000 \
      --sjdbOverhang 149 --outFilterMismatchNmax 2 --outSJfilterReads Unique --outSAMmultNmax 1 --outSAMmapqUnique 60 \
      --readFilesCommand pigz -dc --readFilesIn "$C/${s}_1.clean.fq.gz" "$C/${s}_2.clean.fq.gz" \
      --outFileNamePrefix "$M/${s}." > "$L/$s.star.log" 2>&1 || { echo "[FAIL STAR] $s"; return 1; }
    samtools index -@ 16 "$M/${s}.Aligned.sortedByCoord.out.bam"
  fi
  [ -s "$B/${s}.cpm.bw" ] || "$BAMCOV" -b "$M/${s}.Aligned.sortedByCoord.out.bam" \
    -o "$B/${s}.cpm.bw" --binSize 10 --normalizeUsing CPM -p 16 > "$L/$s.bw.log" 2>&1 || { echo "[FAIL bw] $s"; return 1; }
  echo "[done $(date +%T)] $s $(grep 'Uniquely mapped reads %' "$M/${s}.Log.final.out" | tr -s ' \t' ' ')"
}

echo "==== [1/4] fastp + STAR + CPM bigWig (6样本, 3并行×32核) ===="
i=0
for s in $SAMPLES; do
  map_one "$s" &
  i=$((i + 1)); [ $((i % NP)) -eq 0 ] && wait
done
wait
n_ok=$(ls "$ROOT"/04.bw/*.cpm.bw 2>/dev/null | wc -l)
[ "$n_ok" -eq 6 ] || { echo "[FAIL] 完成 $n_ok/6, 请检查 $ROOT/logs/"; exit 1; }

echo "==== [2/4] 链特异性判定 + featureCounts + TPM + QC汇总 ===="
S=$(awk 'NR>4{f+=$3; r+=$4} END{if(f>3*r) print 1; else if(r>3*f) print 2; else print 0}' "$ROOT/02.map/A056-0d-1.ReadsPerGene.out.tab")
echo "  链特异性参数 -s $S"
bams=""; for s in $SAMPLES; do bams="$bams $ROOT/02.map/${s}.Aligned.sortedByCoord.out.bam"; done
featureCounts -T "$FC_T" -p --countReadPairs -t exon -g gene_id -s "$S" \
  -a "$GTF" -o "$ROOT/03.count/counts_raw.txt" $bams > "$ROOT/logs/featureCounts.log" 2>&1

{ printf "Gene_ID"; for s in $SAMPLES; do printf "\t%s" "$s"; done; printf "\n"
  awk 'NR>2{printf "%s", $1; for(i=7;i<=NF;i++) printf "\t%s", $i; print ""}' "$ROOT/03.count/counts_raw.txt"; } > "$ROOT/03.count/RNA_0d_count_matrix.tsv"

awk -v SS="$SAMPLES" 'BEGIN{n=split(SS,S," ")}
  NR>2{g[++m]=$1; L[m]=$6; for(i=1;i<=n;i++) C[m,i]=$(6+i)}
  END{for(i=1;i<=n;i++) for(j=1;j<=m;j++){rpk[j,i]=(L[j]>0 ? C[j,i]/(L[j]/1000) : 0); tot[i]+=rpk[j,i]}
      printf "Gene_ID"; for(i=1;i<=n;i++) printf "\t%s", S[i]; print ""
      for(j=1;j<=m;j++){printf "%s", g[j]; for(i=1;i<=n;i++) printf "\t%.4f", (tot[i]>0 ? rpk[j,i]/tot[i]*1e6 : 0); print ""}}' \
  "$ROOT/03.count/counts_raw.txt" > "$ROOT/03.count/RNA_0d_TPM_matrix.tsv"

OUTQ="$ROOT/QC_summary_RNA0d.tsv"
printf "sample\tinput_pairs\tunique_pct\tmulti_pct\tfc_assigned_pairs\tfc_assigned_pct\n" > "$OUTQ"
col=2
for s in $SAMPLES; do
  lf="$ROOT/02.map/${s}.Log.final.out"
  inp=$(awk -F'|' '/Number of input reads/{gsub(/[ \t]/,"",$2); print $2}' "$lf")
  uq=$(awk -F'|' '/Uniquely mapped reads %/{gsub(/[ \t]/,"",$2); print $2}' "$lf")
  mu=$(awk -F'|' '/% of reads mapped to multiple loci/{gsub(/[ \t]/,"",$2); print $2}' "$lf")
  as=$(awk -v c=$col -F'\t' '$1=="Assigned"{print $c}' "$ROOT/03.count/counts_raw.txt.summary")
  tot=$(awk -v c=$col -F'\t' 'NR>1{t+=$c} END{print t}' "$ROOT/03.count/counts_raw.txt.summary")
  pct=$(awk -v a="$as" -v t="$tot" 'BEGIN{if(t>0) printf "%.1f%%", 100*a/t}')
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$s" "$inp" "$uq" "$mu" "$as" "$pct" >> "$OUTQ"
  col=$((col + 1))
done
column -t -s $'\t' "$OUTQ"

echo "==== [3/4] 归拢 RNA_0d 到待打包目录 ===="
cp -f "$ROOT"/04.bw/*.cpm.bw "$STAGE/04_RNA_0d/bw/"
cp -f "$ROOT/03.count/RNA_0d_count_matrix.tsv" "$ROOT/03.count/RNA_0d_TPM_matrix.tsv" "$ROOT/03.count/counts_raw.txt.summary" "$OUTQ" "$STAGE/04_RNA_0d/counts_tpm/"
cp -f "$ROOT"/02.map/*.Log.final.out "$STAGE/04_RNA_0d/star_logs/"
cp -f $POTATO_SERVER_DIR "$STAGE/04_RNA_0d/ref_featurecounts/" 2>/dev/null || true

echo "==== [4/4] 多线程 pigz 打包全套 0d 下游数据 ===="
du -sh "$STAGE"/*
cd "$LQ/outputs"
tar --format=pax -cf - potato_0d_data/ | pigz -p 32 > "$TAR_OUT"
ls -lh "$TAR_OUT"
echo "==== 全部完成! 请将 $TAR_OUT 拉回 Mac ===="
