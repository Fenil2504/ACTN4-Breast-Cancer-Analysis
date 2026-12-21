
#!/usr/bin/env bash

#### 01. SRA setup, validation and FASTQ conversion

#### Correct SRA Toolkit path

SRA_DIR="/data1/fenilparmar/data2/Yap_ChIPseq/Dec_25/SRA_Raw/sratoolkit.3.3.0-ubuntu64"

SRA_BIN="$SRA_DIR/bin"

#### Verify SRA Toolkit executables

ls -l "$SRA_BIN/vdb-validate" "$SRA_BIN/fasterq-dump" "$SRA_BIN/prefetch"

#### Check version

"$SRA_BIN/fasterq-dump" --version

#### Define the six Rabbit IgG SRA accessions

REP1=(SRR1810912 SRR1810913 SRR1810914)
REP2=(SRR1810915 SRR1810916 SRR1810917)

ALL_RUNS=("${REP1[@]}" "${REP2[@]}")

#### Validate all six previously downloaded SRA files

for RUN in "${ALL_RUNS[@]}"; do

    echo "Validating $RUN"

    "$SRA_BIN/vdb-validate" "$SRA_DIR/$RUN/$RUN.sra"

done

#### Create temporary FASTQ directory

TMP_DIR="/tmp/fenil_YAP_IgG_trial"

FASTQ_DIR="$TMP_DIR/FASTQ"

mkdir -p "$FASTQ_DIR"

#### Convert existing SRA files into individual FASTQ files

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


#### 02. FastQC quality control

#### Define FastQC paths

FASTQC="/data1/fenilparmar/data2/Yap_ChIPseq/tools/FastQC/fastqc"

FASTQC_TMP="/tmp/fenil_YAP_IgG_trial/FastQC"

mkdir -p "$FASTQC_TMP"

#### Verify FastQC installation

"$FASTQC" --version

#### Run FastQC on all six individual Rabbit IgG FASTQ files

"$FASTQC" \
    "$FASTQ_DIR"/*.fastq \
    --outdir "$FASTQC_TMP" \
    --threads 8

#### Verify FastQC report files

ls -lh "$FASTQC_TMP"/*.html
ls -lh "$FASTQC_TMP"/*.zip

#### Count generated reports

echo "HTML reports: $(find "$FASTQC_TMP" -maxdepth 1 -name '*.html' | wc -l)"
echo "ZIP reports:  $(find "$FASTQC_TMP" -maxdepth 1 -name '*.zip' | wc -l)"

#### Copy FastQC reports to the YAPtrial project

PROJECT="/data1/fenilparmar/data2/YAPtrial"

mkdir -p "$PROJECT/FastQC"

cp "$FASTQC_TMP"/*.html "$PROJECT/FastQC/"
cp "$FASTQC_TMP"/*.zip "$PROJECT/FastQC/"

#### Verify copied reports

echo "HTML reports: $(find "$PROJECT/FastQC" -maxdepth 1 -name '*.html' | wc -l)"
echo "ZIP reports:  $(find "$PROJECT/FastQC" -maxdepth 1 -name '*.zip' | wc -l)"

ls -lh "$PROJECT/FastQC/"


#### 03. FASTQ merging by biological replicate

#### Define replicate FASTQ files and combine replicate 1

TMP_DIR="/tmp/fenil_YAP_IgG_trial"
FASTQ_DIR="$TMP_DIR/FASTQ"

cat \
    "$FASTQ_DIR/SRR1810912.fastq" \
    "$FASTQ_DIR/SRR1810913.fastq" \
    "$FASTQ_DIR/SRR1810914.fastq" \
    | gzip -1 > "$TMP_DIR/Rabbit_IgG_rep1.fastq.gz"

#### Verify replicate 1 FASTQ

gzip -t "$TMP_DIR/Rabbit_IgG_rep1.fastq.gz" && echo "Replicate 1 compression verified"

ls -lh "$TMP_DIR/Rabbit_IgG_rep1.fastq.gz"

#### Combine Rabbit IgG replicate 2

cat \
    "$FASTQ_DIR/SRR1810915.fastq" \
    "$FASTQ_DIR/SRR1810916.fastq" \
    "$FASTQ_DIR/SRR1810917.fastq" \
    | gzip -1 > "$TMP_DIR/Rabbit_IgG_rep2.fastq.gz"

#### Verify replicate 2 FASTQ

gzip -t "$TMP_DIR/Rabbit_IgG_rep2.fastq.gz" && echo "Replicate 2 compression verified"

ls -lh "$TMP_DIR/Rabbit_IgG_rep2.fastq.gz"

#### Copy combined replicate FASTQ files to YAPtrial

cp "$TMP_DIR/Rabbit_IgG_rep1.fastq.gz" "$PROJECT/"
cp "$TMP_DIR/Rabbit_IgG_rep2.fastq.gz" "$PROJECT/"

#### Verify copied files

ls -lh "$PROJECT"/Rabbit_IgG_rep*.fastq.gz

#### Verify file integrity

gzip -t "$PROJECT/Rabbit_IgG_rep1.fastq.gz" && echo "Replicate 1 verified"
gzip -t "$PROJECT/Rabbit_IgG_rep2.fastq.gz" && echo "Replicate 2 verified"


#### 04. Reference genome and alignment setup

#### Define alignment tools and reference genome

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

PROJECT="/data1/fenilparmar/data2/YAPtrial"
ALIGN_DIR="$PROJECT/Alignment"

mkdir -p "$ALIGN_DIR/Rabbit_IgG_rep1"
mkdir -p "$ALIGN_DIR/Rabbit_IgG_rep2"

#### Verify directory structure

find "$ALIGN_DIR" -maxdepth 2 -type d | sort


#### 05. Bowtie2 alignment and BAM processing

#### Full Bowtie2 alignment: Rabbit IgG replicate 1

set -o pipefail

"$BOWTIE2" \
    -x "$BOWTIE2_INDEX" \
    -U "$PROJECT/Rabbit_IgG_rep1.fastq.gz" \
    -k 2 \
    --very-sensitive \
    --no-unal \
    -p 16 \
    2> "$ALIGN_DIR/Rabbit_IgG_rep1/Rabbit_IgG_rep1.bowtie2.log" \
| awk '
    /^@/ {
        print
        next
    }
    {
        if (NR == 1) {
            previous = $1
            count = 1
            record = $0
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
    -o "$ALIGN_DIR/Rabbit_IgG_rep1/Rabbit_IgG_rep1.unique.sorted.bam" -

#### Check alignment completion

tail -n 8 "$ALIGN_DIR/Rabbit_IgG_rep1/Rabbit_IgG_rep1.bowtie2.log"

ls -lh "$ALIGN_DIR/Rabbit_IgG_rep1/"

#### Verify Rabbit IgG replicate 1 BAM

"$SAMTOOLS" quickcheck -v \
    "$ALIGN_DIR/Rabbit_IgG_rep1/Rabbit_IgG_rep1.unique.sorted.bam"

echo "Replicate 1 BAM integrity check completed"

#### Generate BAM index

"$SAMTOOLS" index \
    "$ALIGN_DIR/Rabbit_IgG_rep1/Rabbit_IgG_rep1.unique.sorted.bam"

#### Verify BAM and index

ls -lh "$ALIGN_DIR/Rabbit_IgG_rep1/"

#### Full Bowtie2 alignment: Rabbit IgG replicate 2

set -o pipefail

"$BOWTIE2" \
    -x "$BOWTIE2_INDEX" \
    -U "$PROJECT/Rabbit_IgG_rep2.fastq.gz" \
    -k 2 \
    --very-sensitive \
    --no-unal \
    -p 16 \
    2> "$ALIGN_DIR/Rabbit_IgG_rep2/Rabbit_IgG_rep2.bowtie2.log" \
| awk '
    /^@/ {
        print
        next
    }
    {
        if (NR == 1) {
            previous = $1
            count = 1
            record = $0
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
    -o "$ALIGN_DIR/Rabbit_IgG_rep2/Rabbit_IgG_rep2.unique.sorted.bam" -

#### Check alignment summary

tail -n 8 "$ALIGN_DIR/Rabbit_IgG_rep2/Rabbit_IgG_rep2.bowtie2.log"

ls -lh "$ALIGN_DIR/Rabbit_IgG_rep2/"

#### Verify Rabbit IgG replicate 2 BAM

"$SAMTOOLS" quickcheck -v \
    "$ALIGN_DIR/Rabbit_IgG_rep2/Rabbit_IgG_rep2.unique.sorted.bam"

echo "Replicate 2 BAM integrity check completed"

#### Generate BAM index

"$SAMTOOLS" index \
    "$ALIGN_DIR/Rabbit_IgG_rep2/Rabbit_IgG_rep2.unique.sorted.bam"

#### Verify BAM and index

ls -lh "$ALIGN_DIR/Rabbit_IgG_rep2/"


#### 06. Duplicate removal and replicate merging

#### Remove PCR duplicates: Rabbit IgG replicate 1

"$SAMTOOLS" rmdup -s \
    "$ALIGN_DIR/Rabbit_IgG_rep1/Rabbit_IgG_rep1.unique.sorted.bam" \
    "$ALIGN_DIR/Rabbit_IgG_rep1/Rabbit_IgG_rep1.unique.rmdup.bam"

#### Verify duplicate-removed BAM

"$SAMTOOLS" quickcheck -v \
    "$ALIGN_DIR/Rabbit_IgG_rep1/Rabbit_IgG_rep1.unique.rmdup.bam"

ls -lh "$ALIGN_DIR/Rabbit_IgG_rep1/"

#### Remove PCR duplicates: Rabbit IgG replicate 2

"$SAMTOOLS" rmdup -s \
    "$ALIGN_DIR/Rabbit_IgG_rep2/Rabbit_IgG_rep2.unique.sorted.bam" \
    "$ALIGN_DIR/Rabbit_IgG_rep2/Rabbit_IgG_rep2.unique.rmdup.bam"

#### Verify duplicate-removed BAM

"$SAMTOOLS" quickcheck -v \
    "$ALIGN_DIR/Rabbit_IgG_rep2/Rabbit_IgG_rep2.unique.rmdup.bam"

ls -lh "$ALIGN_DIR/Rabbit_IgG_rep2/"

#### Merge duplicate-removed Rabbit IgG replicates

"$SAMTOOLS" merge \
    -f \
    "$ALIGN_DIR/Rabbit_IgG_combined.rmdup.sorted.bam" \
    "$ALIGN_DIR/Rabbit_IgG_rep1/Rabbit_IgG_rep1.unique.rmdup.bam" \
    "$ALIGN_DIR/Rabbit_IgG_rep2/Rabbit_IgG_rep2.unique.rmdup.bam"

#### Verify merged BAM integrity

"$SAMTOOLS" quickcheck -v \
    "$ALIGN_DIR/Rabbit_IgG_combined.rmdup.sorted.bam"

#### Count reads in merged BAM

"$SAMTOOLS" view -c \
    "$ALIGN_DIR/Rabbit_IgG_combined.rmdup.sorted.bam"

#### Check merged BAM size

ls -lh "$ALIGN_DIR/Rabbit_IgG_combined.rmdup.sorted.bam"


#### 07. Merged BAM indexing and BigWig generation

#### Define deepTools environment

DEEPTOOLS_ENV="/data1/fenilparmar/data2/YAP11Dec26/tools/deeptools_env"
BAM_COVERAGE="$DEEPTOOLS_ENV/bin/bamCoverage"

#### Verify bamCoverage

"$BAM_COVERAGE" --version

#### Generate index for merged Rabbit IgG BAM

"$SAMTOOLS" index \
    "$ALIGN_DIR/Rabbit_IgG_combined.rmdup.sorted.bam"

#### Verify merged BAM and index

ls -lh \
    "$ALIGN_DIR/Rabbit_IgG_combined.rmdup.sorted.bam" \
    "$ALIGN_DIR/Rabbit_IgG_combined.rmdup.sorted.bam.bai"

#### Generate Rabbit IgG CPM-normalized BigWig

"$BAM_COVERAGE" \
    -b "$ALIGN_DIR/Rabbit_IgG_combined.rmdup.sorted.bam" \
    -o "$PROJECT/IgG.CPM.bw" \
    --normalizeUsing CPM \
    --binSize 25 \
    --extendReads 300 \
    --numberOfProcessors 8


#### 08. Final BigWig verification

#### Verify generated Rabbit IgG BigWig

ls -lh "$PROJECT/IgG.CPM.bw"

#### Check file type

file "$PROJECT/IgG.CPM.bw"

#### Check file size in bytes

stat -c '%n %s bytes' "$PROJECT/IgG.CPM.bw"
