#!/usr/bin/env bash
set -euo pipefail

THREADS=6
CSV_PATH="$(pwd)/ids_2"
BASE_DIR="$(pwd)/runs_bw2"
REF="$(pwd)/PA14/GCF_000014625.1_ASM1462v1_genomic.fna"
GTF="$(pwd)/PA14/GCF_000014625.1_ASM1462v1_genomic.gtf"
# Define your workspace and path variables
workspace_id="21818"
POLLY_DEST_ROOT="polly:/"

mkdir -p "$BASE_DIR"
mkdir -p "$BASE_DIR/ref_index"
REF_INDEX="$BASE_DIR/ref_index/ref_index"

mkdir -p "$BASE_DIR/bam"
mkdir -p "$BASE_DIR/fastqc"
mkdir -p "$BASE_DIR/fastqc_trimmed"


if [[ ! -f "${REF_INDEX}.1.ht2" ]]; then
  echo "Building bowtie2 index..."
  mamba run -n snp_calling bowtie2-build "$REF" "$REF_INDEX"
fi

echo "Starting for loop..."

for RUNID in $(cat "$CSV_PATH"); do
  printf "\n=== Processing %s ===\n" "$RUNID"

  RUN_DIR="$BASE_DIR/$RUNID"
  FASTQ_DIR="$RUN_DIR/fastq"
  OUTDIR="$RUN_DIR/results"
  mkdir -p "$FASTQ_DIR" "$OUTDIR/bam" "$OUTDIR/qc_results" "$OUTDIR/qc_results_trimmed" #"$OUTDIR/cufflinks"


  ##download sra and convert to fastq if not already present
  if [[ ! -f "$FASTQ_DIR/${RUNID}_1.fastq.gz" || ! -f "$FASTQ_DIR/${RUNID}_2.fastq.gz" ]]; then
    echo "Downloading $RUNID..."
    ##download SRA file using mamba prefetch and convert to FASTQ using fastq-dump
    mamba run -n base prefetch -O "$RUN_DIR" "$RUNID"

    ##sra file may be in a subdirectory under $RUN_DIR, so find it and then run fastq-dump on it
    sra_file=$(find "$RUN_DIR" -maxdepth 3 -type f -name "${RUNID}.sra" | head -n 1)
    if [[ -z "$sra_file" ]]; then
      echo "ERROR: could not find ${RUNID}.sra under $RUN_DIR" >&2
      exit 1
    fi
    ##run fastq-dum and gzip files in one step to save space
    mamba run -n base fastq-dump --split-files --gzip -O "$FASTQ_DIR" "$sra_file"
    ##remove sra file to save space
    rm -f "$sra_file"
  else
    echo "FASTQ files already present for $RUNID, skipping download."
  fi

  if [[ ! -f "$FASTQ_DIR/${RUNID}_1.fastq.gz" || ! -f "$FASTQ_DIR/${RUNID}_2.fastq.gz" ]]; then
    echo "ERROR: expected FASTQ files not found for $RUNID" >&2
    exit 1
  fi

  ##run fastqc for quality control
  echo "Running QC for $RUNID..."
  mamba run -n qc fastqc -t "$THREADS" -o "$OUTDIR/qc_results" "$FASTQ_DIR/${RUNID}_1.fastq.gz" "$FASTQ_DIR/${RUNID}_2.fastq.gz"

  ##copy QC results to central directory for running multiqc later
  echo "Copying QC results for $RUNID to $BASE_DIR/fastqc/${RUNID}..."
  cp -r "$OUTDIR/qc_results/" "$BASE_DIR/fastqc/${RUNID}"

  ##filter out rRNA reads using bowtie2
  echo "Filtering rRNA reads for $RUNID..."
  mamba run -n snp_calling bowtie2 \
    -x "$(pwd)/rrna/rrna_index" \
    -1 "$FASTQ_DIR/${RUNID}_1.fastq.gz" \
    -2 "$FASTQ_DIR/${RUNID}_2.fastq.gz" \
    --very-sensitive \
    --threads "$THREADS" \
    --un-conc "$FASTQ_DIR/${RUNID}_rr.fastq" \
    -S /dev/null

  ##gzip the rRNA-filtered fastq files
  gzip "$FASTQ_DIR/${RUNID}_rr.1.fastq"
  gzip "$FASTQ_DIR/${RUNID}_rr.2.fastq"

  ##run trimming with trimmomatic on rRNA-filtered reads
  echo "Trimming reads for $RUNID..."
  mamba run -n qc trimmomatic PE -threads "$THREADS" \
    "$FASTQ_DIR/${RUNID}_rr.1.fastq.gz" "$FASTQ_DIR/${RUNID}_rr.2.fastq.gz" \
    "$FASTQ_DIR/${RUNID}_1.trimmed.fastq.gz" /dev/null \
    "$FASTQ_DIR/${RUNID}_2.trimmed.fastq.gz" /dev/null \
    ILLUMINACLIP:adapters.fasta:2:30:10 \
    LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36

  ##run post trimming QC
  echo "Running post-trimming QC for $RUNID..."
  mamba run -n qc fastqc -t "$THREADS" -o "$OUTDIR/qc_results_trimmed" "$FASTQ_DIR/${RUNID}_1.trimmed.fastq.gz" "$FASTQ_DIR/${RUNID}_2.trimmed.fastq.gz"

  ##copy post-trimming QC results to central directory for running multiqc later
  echo "Copying post-trimming QC results for $RUNID to $BASE_DIR/fastqc_trimmed/${RUNID}..."
  cp -r "$OUTDIR/qc_results_trimmed/" "$BASE_DIR/fastqc_trimmed/${RUNID}"

  ##align reads to reference genome using HISAT2
  echo "Aligning $RUNID..."
  mamba run -n snp_calling bowtie2 -p "$THREADS" \
    --very-sensitive \
    -x "$REF_INDEX" \
    -1 "$FASTQ_DIR/${RUNID}_1.trimmed.fastq.gz" \
    -2 "$FASTQ_DIR/${RUNID}_2.trimmed.fastq.gz" \
    -S "$OUTDIR/bam/${RUNID}.sam"
  
  ##convert SAM to sorted BAM and index
  mamba run -n snp_calling samtools view -@ $THREADS -bS $OUTDIR/bam/${RUNID}.sam | mamba run -n snp_calling samtools sort -@ $THREADS -o $OUTDIR/bam/${RUNID}.bam
  
  mamba run -n snp_calling samtools index "$OUTDIR/bam/${RUNID}.bam"
  
  rm -f "$OUTDIR/bam/${RUNID}.sam"
  
  cp "$OUTDIR/bam/${RUNID}.bam" "$BASE_DIR/bam/${RUNID}.bam"
  cp "$OUTDIR/bam/${RUNID}.bam.bai" "$BASE_DIR/bam/${RUNID}.bam.bai"

  if command -v polly >/dev/null 2>&1; then
    source_path="$RUN_DIR"
    destination_path="$POLLY_DEST_ROOT/$RUNID"
    echo "Syncing $RUN_DIR with polly to $destination_path..."
    polly files sync \
      --workspace-id "$workspace_id" \
      --source "$source_path" \
      --destination "$destination_path" || echo "WARNING: polly sync failed for $RUNID"
  else
    echo "WARNING: polly command not found; skipping sync for $RUNID"
  fi

  # rm -rf "$RUN_DIR"

done

echo "Generating counts for all samples..."
mamba run -n snp_calling featureCounts -T "$THREADS" \
  -p -B -C \
  -t gene \
  -g locus_tag \
  -a "$GTF" \
  -o "$BASE_DIR/counts.txt" \
  $BASE_DIR/bam/*.bam



echo "Running multiqc on all samples..."
#run on trimmed and untrimmed QC results separately so we can compare in multiqc report
mamba run -n qc multiqc -o "$BASE_DIR/multiqc_report" $BASE_DIR/fastqc/*/ 
mamba run -n qc multiqc -o "$BASE_DIR/multiqc_trimmed_report" $BASE_DIR/fastqc_trimmed/*/



#generate mapping summary statistics for all samples
echo -e "Sample\tTotal\tMapped\tUnmapped\tMap(%)\tAvg_MAPQ" > mapping_summary.txt


# ##run through all BAM files and calculate mapping statistics
for f in $BASE_DIR/bam/*.bam
do
    sample=$(basename $f .bam)

    total=$(mamba run -n snp_calling samtools view -c $f)
    mapped=$(mamba run -n snp_calling samtools view -c -F 4 $f)
    unmapped=$(mamba run -n snp_calling samtools view -c -f 4 $f)

    percent=$(awk -v m=$mapped -v t=$total 'BEGIN {printf "%.2f", (m/t)*100}')

    avg_mapq=$(mamba run -n snp_calling samtools view $f | awk '{sum+=$5; n++} END {if(n>0) printf "%.2f", sum/n; else print 0}')

    echo -e "$sample\t$total\t$mapped\t$unmapped\t$percent\t$avg_mapq" >> mapping_summary.txt
done

# #sync multiqc reports to polly
mkdir -p final_reports_bw2

mv "$BASE_DIR/multiqc_report" final_reports_bw2/multiqc_report
mv "$BASE_DIR/multiqc_trimmed_report" final_reports_bw2/multiqc_trimmed_report

mv mapping_summary.txt final_reports_bw2/mapping_summary.txt
mv "$BASE_DIR/counts.txt" final_reports_bw2/counts.txt
mv "$BASE_DIR/counts.txt.summary" final_reports_bw2/counts.txt.summary

#raw fastqc report
source_path="final_reports_bw2"
destination_path="$POLLY_DEST_ROOT/final_reports_bw2"

polly files sync \
      --workspace-id "$workspace_id" \
      --source "$source_path" \
      --destination "$destination_path"


echo "All samples processed."
