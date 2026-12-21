
#!/bin/bash

#### YAP ChIP-seq processing pipeline

set -euo pipefail


#### 01. Define SRA Toolkit and validate existing SRA files

SRA_DIR="/data1/fenilparmar/data2/Yap_ChIPseq/Dec_25/SRA_Raw/sratoolkit.3.3.0-ubuntu64"
SRA_BIN="$SRA_DIR/bin"

#### Verify SRA Toolkit executables

ls -l "$SRA_BIN/vdb-validate" "$SRA_BIN/fasterq-dump"

#### Check SRA Toolkit version

"$SRA_BIN/fasterq-dump" --version


#### Define YAP biological replicates

REP1=(SRR1810900 SRR1810901 SRR1810902)
REP2=(SRR1810903 SRR1810904 SRR1810905)

ALL_RUNS=("${REP1[@]}" "${REP2[@]}")


#### Validate all six previously downloaded SRA files

for RUN in "${ALL_RUNS[@]}"; do

    echo "Validating $RUN"

    "$SRA_BIN/vdb-validate" "$SRA_DIR/$RUN/$RUN.sra"

done


#### 02. Convert existing SRA files into FASTQ files

TMP_DIR="/tmp/fenil_YAP_trial"
FASTQ_DIR="$TMP_DIR/FASTQ"

mkdir -p "$FASTQ_DIR"

#### Convert all six SRA files

for RUN in "${ALL_RUNS[@]}"; do

    echo "Converting $RUN"

    "$SRA_BIN/fasterq-dump" \
        "$SRA_DIR/$RUN/$RUN.sra" \
        --outdir "$FASTQ_DIR" \
        --threads 8

done


#### Verify individual FASTQ files

for RUN in "${ALL_RUNS[@]}"; do

    FASTQ="$FASTQ_DIR/$RUN.fastq"

    echo "Checking $RUN"

    ls -lh "$FASTQ"

    awk '
    NR == 2 {
        print "Read length:", length($0), "bp"
    }
    END {
        if (NR % 4 != 0) {
            print "ERROR: Invalid FASTQ record structure"
            exit 1
        }
        print "Total reads:", NR/4
    }' "$FASTQ"

done


#### 03. Run FastQC quality control

FASTQC="/data1/fenilparmar/data2/Yap_ChIPseq/tools/FastQC/fastqc"
FASTQC_TMP="$TMP_DIR/FastQC"

mkdir -p "$FASTQC_TMP"

#### Verify FastQC installation

"$FASTQC" --version


#### Run FastQC on all six individual FASTQ files

"$FASTQC" \
    "$FASTQ_DIR"/*.fastq \
    --outdir "$FASTQC_TMP" \
    --threads 8


#### Verify FastQC reports

ls -lh "$FASTQC_TMP"/*.html
ls -lh "$FASTQC_TMP"/*.zip

echo "HTML reports: $(find "$FASTQC_TMP" -maxdepth 1 -name '*.html' | wc -l)"
echo "ZIP reports:  $(find "$FASTQC_TMP" -maxdepth 1 -name '*.zip' | wc -l)"


#### Define project directory

PROJECT="/data1/fenilparmar/data2/YAPtrial"

#### Copy FastQC reports to the YAPtrial project

mkdir -p "$PROJECT/FastQC"

cp "$FASTQC_TMP"/*.html "$PROJECT/FastQC/"
cp "$FASTQC_TMP"/*.zip "$PROJECT/FastQC/"

#### Verify copied reports

echo "HTML reports: $(find "$PROJECT/FastQC" -maxdepth 1 -name '*.html' | wc -l)"
echo "ZIP reports:  $(find "$PROJECT/FastQC" -maxdepth 1 -name '*.zip' | wc -l)"

ls -lh "$PROJECT/FastQC"


#### 04. Combine FASTQ files by biological replicate

#### Combine YAP replicate 1

cat \
    "$FASTQ_DIR/SRR1810900.fastq" \
    "$FASTQ_DIR/SRR1810901.fastq" \
    "$FASTQ_DIR/SRR1810902.fastq" \
    | gzip -1 > "$TMP_DIR/YAP_rep1.fastq.gz"

#### Verify replicate 1 FASTQ

gzip -t "$TMP_DIR/YAP_rep1.fastq.gz" && echo "Replicate 1 compression verified"

ls -lh "$TMP_DIR/YAP_rep1.fastq.gz"


#### Combine YAP replicate 2

cat \
    "$FASTQ_DIR/SRR1810903.fastq" \
    "$FASTQ_DIR/SRR1810904.fastq" \
    "$FASTQ_DIR/SRR1810905.fastq" \
    | gzip -1 > "$TMP_DIR/YAP_rep2.fastq.gz"

#### Verify replicate 2 FASTQ

gzip -t "$TMP_DIR/YAP_rep2.fastq.gz" && echo "Replicate 2 compression verified"

ls -lh "$TMP_DIR/YAP_rep2.fastq.gz"


#### Copy combined replicate FASTQ files to YAPtrial

cp "$TMP_DIR/YAP_rep1.fastq.gz" "$PROJECT/"
cp "$TMP_DIR/YAP_rep2.fastq.gz" "$PROJECT/"

#### Verify copied files

ls -lh "$PROJECT"/YAP_rep*.fastq.gz

#### Verify file integrity

gzip -t "$PROJECT/YAP_rep1.fastq.gz" && echo "Replicate 1 verified"
gzip -t "$PROJECT/YAP_rep2.fastq.gz" && echo "Replicate 2 verified"


#### 05. Define alignment tools and reference genome

BOWTIE2="/data1/fenilparmar/data2/Yap_ChIPseq/tools/bowtie2-2.5.0-linux-x86_64/bowtie2"
BOWTIE2_INDEX="/data1/fenilparmar/data2/genome/hg19_bowtie2/hg19"
SAMTOOLS="/usr/bin/samtools"

#### Verify Bowtie2

"$BOWTIE2" --version

#### Verify SAMtools

"$SAMTOOLS" --version | head -n 1

#### Verify hg19 Bowtie2 index files

ls -lh "${BOWTIE2_INDEX}".*.bt2*


#### Create alignment output directories

ALIGN_DIR="$PROJECT/Alignment"

mkdir -p "$ALIGN_DIR/YAP_rep1"
mkdir -p "$ALIGN_DIR/YAP_rep2"

#### Verify directory structure

find "$ALIGN_DIR" -maxdepth 2 -type d | sort


#### Full Bowtie2 alignment: YAP replicate 1

"$BOWTIE2" \
    -x "$BOWTIE2_INDEX" \
    -U "$PROJECT/YAP_rep1.fastq.gz" \
    -k 2 \
    --very-sensitive \
    --no-unal \
    -p 16 \
    2> "$ALIGN_DIR/YAP_rep1/YAP_rep1.bowtie2.log" \
| awk '
    /^@/ {
        print
        next
    }
    {
        if (!seen) {
            previous = $1
            count = 1
            record = $0
            seen = 1
            next
        }

        if ($1 == previous) {
            count++
        } else {
            if (count == 1) print record

            previous = $1
            count = 1
            record = $0
        }
    }
    END {
        if (count == 1) print record
    }
' \
| "$SAMTOOLS" view -b - \
| "$SAMTOOLS" sort -@ 8 \
    -o "$ALIGN_DIR/YAP_rep1/YAP_rep1.unique.sorted.bam" -


#### Check alignment completion

tail -n 8 "$ALIGN_DIR/YAP_rep1/YAP_rep1.bowtie2.log"

ls -lh "$ALIGN_DIR/YAP_rep1/"


#### Verify YAP replicate 1 BAM

"$SAMTOOLS" quickcheck -v \
    "$ALIGN_DIR/YAP_rep1/YAP_rep1.unique.sorted.bam"

echo "Replicate 1 BAM integrity check completed"

#### Generate BAM index

"$SAMTOOLS" index \
    "$ALIGN_DIR/YAP_rep1/YAP_rep1.unique.sorted.bam"

#### Verify BAM and index

ls -lh "$ALIGN_DIR/YAP_rep1/"


#### Full Bowtie2 alignment: YAP replicate 2

"$BOWTIE2" \
    -x "$BOWTIE2_INDEX" \
    -U "$PROJECT/YAP_rep2.fastq.gz" \
    -k 2 \
    --very-sensitive \
    --no-unal \
    -p 16 \
    2> "$ALIGN_DIR/YAP_rep2/YAP_rep2.bowtie2.log" \
| awk '
    /^@/ {
        print
        next
    }
    {
        if (!seen) {
            previous = $1
            count = 1
            record = $0
            seen = 1
            next
        }

        if ($1 == previous) {
            count++
        } else {
            if (count == 1) print record

            previous = $1
            count = 1
            record = $0
        }
    }
    END {
        if (count == 1) print record
    }
' \
| "$SAMTOOLS" view -b - \
| "$SAMTOOLS" sort -@ 8 \
    -o "$ALIGN_DIR/YAP_rep2/YAP_rep2.unique.sorted.bam" -


#### Check alignment summary

tail -n 8 "$ALIGN_DIR/YAP_rep2/YAP_rep2.bowtie2.log"

ls -lh "$ALIGN_DIR/YAP_rep2/"


#### Verify YAP replicate 2 BAM

"$SAMTOOLS" quickcheck -v \
    "$ALIGN_DIR/YAP_rep2/YAP_rep2.unique.sorted.bam"

echo "Replicate 2 BAM integrity check completed"

#### Generate BAM index

"$SAMTOOLS" index \
    "$ALIGN_DIR/YAP_rep2/YAP_rep2.unique.sorted.bam"

#### Verify BAM and index

ls -lh "$ALIGN_DIR/YAP_rep2/"


#### 06. Remove PCR duplicates from both biological replicates

#### Remove duplicates: YAP replicate 1

"$SAMTOOLS" rmdup -s \
    "$ALIGN_DIR/YAP_rep1/YAP_rep1.unique.sorted.bam" \
    "$ALIGN_DIR/YAP_rep1/YAP_rep1.unique.rmdup.bam"

#### Verify duplicate-removed BAM

"$SAMTOOLS" quickcheck -v \
    "$ALIGN_DIR/YAP_rep1/YAP_rep1.unique.rmdup.bam"

ls -lh "$ALIGN_DIR/YAP_rep1/"


#### Remove duplicates: YAP replicate 2

"$SAMTOOLS" rmdup -s \
    "$ALIGN_DIR/YAP_rep2/YAP_rep2.unique.sorted.bam" \
    "$ALIGN_DIR/YAP_rep2/YAP_rep2.unique.rmdup.bam"

#### Verify duplicate-removed BAM

"$SAMTOOLS" quickcheck -v \
    "$ALIGN_DIR/YAP_rep2/YAP_rep2.unique.rmdup.bam"

ls -lh "$ALIGN_DIR/YAP_rep2/"


#### 07. Merge duplicate-removed YAP biological replicates

"$SAMTOOLS" merge \
    -f \
    "$ALIGN_DIR/YAP_combined.rmdup.sorted.bam" \
    "$ALIGN_DIR/YAP_rep1/YAP_rep1.unique.rmdup.bam" \
    "$ALIGN_DIR/YAP_rep2/YAP_rep2.unique.rmdup.bam"

#### Verify merged BAM integrity

"$SAMTOOLS" quickcheck -v \
    "$ALIGN_DIR/YAP_combined.rmdup.sorted.bam"

#### Count reads in merged BAM

"$SAMTOOLS" view -c \
    "$ALIGN_DIR/YAP_combined.rmdup.sorted.bam"

#### Check merged BAM size

ls -lh "$ALIGN_DIR/YAP_combined.rmdup.sorted.bam"


#### 08. Generate CPM-normalized YAP BigWig

DEEPTOOLS_ENV="/data1/fenilparmar/data2/YAP11Dec26/tools/deeptools_env"
BAM_COVERAGE="$DEEPTOOLS_ENV/bin/bamCoverage"

#### Verify bamCoverage

"$BAM_COVERAGE" --version


#### Generate index for merged YAP BAM

"$SAMTOOLS" index \
    "$ALIGN_DIR/YAP_combined.rmdup.sorted.bam"

#### Verify merged BAM and index

ls -lh \
    "$ALIGN_DIR/YAP_combined.rmdup.sorted.bam" \
    "$ALIGN_DIR/YAP_combined.rmdup.sorted.bam.bai"


#### Generate YAP CPM-normalized BigWig

"$BAM_COVERAGE" \
    -b "$ALIGN_DIR/YAP_combined.rmdup.sorted.bam" \
    -o "$PROJECT/YAP.bw" \
    --normalizeUsing CPM \
    --binSize 25 \
    --extendReads 300 \
    --numberOfProcessors 8


#### Verify generated YAP BigWig

ls -lh "$PROJECT/YAP.bw"

#### Check file type

file "$PROJECT/YAP.bw"

#### Check file size in bytes

stat -c '%n %s bytes' "$PROJECT/YAP.bw"
