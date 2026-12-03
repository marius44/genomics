#!/usr/bin/env bash
# Illumina paired-end coverage, one assembly per sample.
set -uo pipefail
export LC_ALL=C
DIR=${DIR:-.}
OUTDIR=${OUTDIR:-coverage_results_illumina}
THREADS=${THREADS:-$(nproc)}
RAM_PERCENT=${RAM_PERCENT:-50}
for p in minimap2 samtools awk find sort sed; do command -v "$p" >/dev/null || { echo "Missing: $p" >&2; exit 1; }; done
[[ $THREADS =~ ^[1-9][0-9]*$ && $RAM_PERCENT =~ ^[1-9][0-9]*$ ]] && ((RAM_PERCENT <= 85)) || exit 1
mkdir -p "$OUTDIR"/{bam,logs,tmp} || exit 1
CSV="$OUTDIR/coverage_NCBI.csv"
# Keep original columns, append paired-end metrics.
echo 'sample,fasta,fastq_files,contigs,assembly_bp,total_reads,primary_mapped_reads,mapped_percent,total_read_bases,raw_coverage_x,mean_depth_x,covered_bases_percent,ncbi_coverage,status,total_pairs,properly_paired_reads,properly_paired_percent,mean_depth_read_x' > "$CSV"
SORT_THREADS=$(( THREADS / 4 )); MAP_THREADS=$(( THREADS - SORT_THREADS - 2 )); (( MAP_THREADS >= 1 )) || MAP_THREADS=1
MEM_MB=$(awk '/^MemAvailable:/ {print int($2/1024)}' /proc/meminfo)
SORT_MEM=$(( MEM_MB * RAM_PERCENT / 100 / (SORT_THREADS+1) )); ((SORT_MEM > 2048)) && SORT_MEM=2048
((SORT_MEM >= 16)) || { echo 'Insufficient RAM' >&2; exit 1; }
echo "CPU: $THREADS; minimap2: $MAP_THREADS; sort extra threads: $SORT_THREADS; sort RAM/thread: ${SORT_MEM}M"
# CSV escape (including embedded double quotes).
quote(){ local x=${1//\"/\"\"}; printf '"%s"' "$x"; }
row_prefix(){ printf '%s,%s,%s,%s,%s' "$(quote "$sample")" "$(quote "$name")" "$(quote "$fqnames")" "$contigs" "$bp"; }
fail(){ printf '%s,NA,NA,NA,NA,NA,NA,NA,NA,%s,NA,NA,NA,NA\n' "$(row_prefix)" "$1" >> "$CSV"; echo "$sample: $1 (log: $log)" >&2; failed=$((failed+1)); }
pct(){ awk -v a="$1" -v b="$2" 'BEGIN{printf "%.2f", b>0?100*a/b:0}'; }
# Accept _R1/_R2 (including Illumina lane/chunk suffixes) or terminal _1/_2.
# Match sample exactly or followed by an underscore, preventing sample1/sample10 collisions.
shopt -s nullglob nocasematch
n=0; ok=0; failed=0
mapfile -d "" -t assemblies < <(find -L "$DIR" -maxdepth 1 -type f \( -iname "*.fasta" -o -iname "*.fa" -o -iname "*.fna" \) -print0 | sort -z)
while IFS= read -r -d '' fasta; do
  n=$((n+1)); name=${fasta##*/}; sample=${name%.*}; sample=$(printf '%s' "$sample" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')
  safe=$(printf '%s' "$sample" | sed 's/[^A-Za-z0-9._-]/_/g'); safe="${safe}_${n}"
  log="$OUTDIR/logs/$safe.log"; bam="$OUTDIR/bam/$safe.sorted.bam"; : > "$log"
  read -r contigs bp < <(awk '/^>/{n++;next}{gsub(/[[:space:]]/,"");b+=length($0)}END{print n+0,b+0}' "$fasta")
  fqnames=''; r1=(); r2=(); parts=(); bad=0; unset mates1 mates2; declare -A mates1=() mates2=()
  while IFS= read -r -d '' fq; do
    base=${fq##*/}; stem=${base%.gz}; stem=${stem%.*}
    [[ $stem == "${sample}"_* ]] || continue
    # Exclude files assigned to another, longer assembly name.
    other=0
    for af in "${assemblies[@]}"; do
      an=${af##*/}; an=${an%.*}; an=$(printf '%s' "$an" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')
      if (( ${#an} > ${#sample} )) && [[ $stem == "${an}"_* ]]; then other=1; break; fi
    done
    ((other)) && continue
    tail=${stem:${#sample}}
    if [[ $tail =~ ^(.*)_R([12])(_[0-9]+)?$ || $tail =~ ^(.*)_([12])$ ]]; then
      key="${BASH_REMATCH[1]}|${BASH_REMATCH[3]:-}"; mate=${BASH_REMATCH[2]}
      if [[ $mate == 1 ]]; then
        [[ -z ${mates1[$key]+x} ]] || bad=1; mates1[$key]=$fq
      else
        [[ -z ${mates2[$key]+x} ]] || bad=1; mates2[$key]=$fq
      fi
      fqnames+="${fqnames:+;}$base"
    fi
  done < <(find -L "$DIR" -maxdepth 1 -type f \( -iname '*.fastq' -o -iname '*.fq' -o -iname '*.fastq.gz' -o -iname '*.fq.gz' \) -print0 | sort -z)
  ((bp>0)) || { fail EMPTY_ASSEMBLY; continue; }
  (( ${#mates1[@]} + ${#mates2[@]} > 0 )) || { fail NO_FASTQ; continue; }
  for key in "${!mates1[@]}"; do [[ -n ${mates2[$key]+x} ]] || bad=1; done
  for key in "${!mates2[@]}"; do [[ -n ${mates1[$key]+x} ]] || bad=1; done
  ((bad==0)) || { fail PAIR_ERROR; continue; }
  echo "Sample: $sample; file pairs: ${#mates1[@]}"
  i=0
  while IFS= read -r key; do
    i=$((i+1)); part="$OUTDIR/tmp/$safe.$i.bam"; parts+=("$part")
    echo "R1: ${mates1[$key]} ; R2: ${mates2[$key]}" >> "$log"
    if ! minimap2 -ax sr -t "$MAP_THREADS" -R "@RG\tID:${safe}.${i}\tSM:${safe}" "$fasta" "${mates1[$key]}" "${mates2[$key]}" 2>>"$log" | samtools sort -@ "$SORT_THREADS" -m "${SORT_MEM}M" -T "$OUTDIR/tmp/$safe.$i.sort" -o "$part" - 2>>"$log"; then bad=1; break; fi
  done < <(printf '%s\n' "${!mates1[@]}" | sort)
  if ((bad)); then rm -f "${parts[@]}"; fail MAPPING_ERROR; continue; fi
  if ((${#parts[@]}==1)); then mv -f "${parts[0]}" "$bam" || bad=1; else
    samtools merge -f -@ "$SORT_THREADS" "$bam" "${parts[@]}" 2>>"$log" || bad=1
    rm -f "${parts[@]}"
  fi
  if ((bad)) || ! samtools quickcheck "$bam" 2>>"$log" || ! samtools index -@ "$SORT_THREADS" "$bam" 2>>"$log"; then fail BAM_ERROR; continue; fi
  if ! stats=$(samtools view -F 0x900 "$bam" 2>>"$log" | awk '{n++; if($10!="*")b+=length($10)} END{printf "%d %.0f\n",n,b}'); then fail STATS_ERROR; continue; fi
  read -r total bases <<< "$stats"
  if ! mapped=$(samtools view -c -F 0x904 "$bam") || ! paired=$(samtools view -c -f 0x41 -F 0x900 "$bam") || ! second=$(samtools view -c -f 0x81 -F 0x900 "$bam") || ! proper=$(samtools view -c -f 0x3 -F 0x90c "$bam"); then fail STATS_ERROR; continue; fi
  if ((total==0 || paired!=second || paired+second!=total)); then fail PAIR_COUNT_ERROR; continue; fi
  raw=$(awk -v b="$bases" -v g="$bp" 'BEGIN{printf "%.2f",b/g}')
  # Explicit mask: UNMAP, SECONDARY, QCFAIL, DUP, SUPPLEMENTARY.
  if ! depth=$(samtools depth -aa -s -G 0xF04 "$bam" 2>>"$log" | awk -v g="$bp" '{s+=$3;n++;if($3>0)c++} END{if(n!=g)exit 1;printf "%.2f %.2f\n",s/g,100*c/g}'); then fail DEPTH_ERROR; continue; fi
  read -r mean breadth <<< "$depth"
  if ! readdepth=$(samtools depth -aa -G 0xF04 "$bam" 2>>"$log" | awk -v g="$bp" '{s+=$3;n++}END{if(n!=g)exit 1;printf "%.2f",s/g}'); then fail DEPTH_ERROR; continue; fi
  printf '%s,%s,%s,%s,%s,%s,%s,%s,%sx,OK,%s,%s,%s,%s\n' "$(row_prefix)" "$total" "$mapped" "$(pct "$mapped" "$total")" "$bases" "$raw" "$mean" "$breadth" "$mean" "$paired" "$proper" "$(pct "$proper" "$total")" "$readdepth" >> "$CSV"
  echo "$sample: pairs=$paired; mapping=$(pct "$mapped" "$total")%; depth=${mean}x; breadth=$breadth%"
  ok=$((ok+1))
done < <(find -L "$DIR" -maxdepth 1 -type f \( -iname '*.fasta' -o -iname '*.fa' -o -iname '*.fna' \) -print0 | sort -z)
echo "Assemblies: $n; OK: $ok; failed: $failed; CSV: $CSV"
(( failed == 0 && n > 0 ))
