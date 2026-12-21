
#!/bin/bash

#### H3 histone modification BEDGRAPH processing and BigWig generation

set -euo pipefail

#### 01. Define directories and tools

PROJECT="/data1/fenilparmar/data2/YAPtrial"
H3_DIR="$PROJECT/H3modification"

PREP_DIR="$H3_DIR/Prepared_BEDGRAPH"
FINAL_BEDGRAPH_DIR="$H3_DIR/Final_BEDGRAPH"
OUTPUT_DIR="$H3_DIR/BigWig"

BEDGRAPH_TO_BIGWIG="/data1/fenilparmar/data2/ucsc_tools/bedGraphToBigWig"

CHROM_SIZES="/data1/fenilparmar/data2/Yap_ChIPseq/New_integrated_analysis/hg19.chrom.sizes"

BIGWIG_INFO="/data1/fenilparmar/data2/ChIPseq_MMP2/MMP_2/bigWigInfo"

mkdir -p "$PREP_DIR" "$FINAL_BEDGRAPH_DIR" "$OUTPUT_DIR"

cd "$H3_DIR"

#### 02. Define six original BEDGRAPH files

FILES=(
"GSM1204470_MDAMB231.H3K4me1_1.hg19.tags.bedGraph.gz"
"GSM1204471_MDAMB231.H3K4me1_2.hg19.tags.bedGraph.gz"
"GSM1204472_MDAMB231.H3K4me3_1.hg19.tags.bedGraph.gz"
"GSM1204473_MDAMB231.H3K4me3_2.hg19.tags.bedGraph.gz"
"GSM1204474_MDAMB231.H3K27Ac_1.hg19.tags.bedGraph.gz"
"GSM1204475_MDAMB231.H3K27Ac_2.hg19.tags.bedGraph.gz"
)

#### 03. Prepare and sort all six BEDGRAPH files

for FILE in "${FILES[@]}"; do

    echo "Preparing $FILE"

    INPUT="$H3_DIR/$FILE"

    gzip -t "$INPUT"

    BASE="${FILE%.gz}"
    BASE="${BASE%.bedGraph}"

    SORTED="$PREP_DIR/${BASE}.sorted.bedGraph"

    zcat "$INPUT" \
    | awk '!/^track/ && !/^browser/' \
    | LC_ALL=C sort -k1,1 -k2,2n -k3,3n \
    > "$SORTED"

    ls -lh "$SORTED"

done

#### 04. Validate all six prepared BEDGRAPH files

for FILE in "$PREP_DIR"/*.sorted.bedGraph; do

    echo "Validating $(basename "$FILE")"

    awk -v file="$FILE" '
    BEGIN {
        FS = OFS = "\t"
        error = 0
        previous_chr = ""
        previous_end = -1
    }

    NR == FNR {
        chrlen[$1] = $2
        next
    }

    {
        if (NF != 4) {
            print "ERROR: Incorrect number of columns at line", FNR
            error = 1
            exit 1
        }

        if (!($1 in chrlen)) {
            print "ERROR: Unknown chromosome:", $1
            error = 1
            exit 1
        }

        if ($2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/) {
            print "ERROR: Invalid coordinates at line", FNR
            error = 1
            exit 1
        }

        if ($2 < 0 || $3 <= $2 || $3 > chrlen[$1]) {
            print "ERROR: Invalid interval at line", FNR
            error = 1
            exit 1
        }

        if ($4 !~ /^[-+]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][-+]?[0-9]+)?$/) {
            print "ERROR: Invalid signal value at line", FNR
            error = 1
            exit 1
        }

        if ($1 < previous_chr) {
            print "ERROR: Chromosomes not sorted at line", FNR
            error = 1
            exit 1
        }

        if ($1 == previous_chr && $2 < previous_end) {
            print "ERROR: Overlapping intervals at line", FNR
            error = 1
            exit 1
        }

        previous_chr = $1
        previous_end = $3
    }

    END {
        if (error == 0)
            print "Validation passed:", file
    }

    ' "$CHROM_SIZES" "$FILE"

done

#### 05. Generate averaged H3K4me1 BEDGRAPH

bedtools unionbedg \
    -filler 0 \
    -i "$PREP_DIR/GSM1204470_MDAMB231.H3K4me1_1.hg19.tags.sorted.bedGraph" \
       "$PREP_DIR/GSM1204471_MDAMB231.H3K4me1_2.hg19.tags.sorted.bedGraph" \
| awk 'BEGIN {OFS="\t"}
    {
        mean = ($4 + $5) / 2

        if (mean > 0) {
            printf "%s\t%s\t%s\t%.10g\n", $1, $2, $3, mean
        }
    }' \
> "$FINAL_BEDGRAPH_DIR/H3K4me1_merged.bedGraph"

#### 06. Generate averaged H3K4me3 BEDGRAPH

bedtools unionbedg \
    -filler 0 \
    -i "$PREP_DIR/GSM1204472_MDAMB231.H3K4me3_1.hg19.tags.sorted.bedGraph" \
       "$PREP_DIR/GSM1204473_MDAMB231.H3K4me3_2.hg19.tags.sorted.bedGraph" \
| awk 'BEGIN {OFS="\t"}
    {
        mean = ($4 + $5) / 2

        if (mean > 0) {
            printf "%s\t%s\t%s\t%.10g\n", $1, $2, $3, mean
        }
    }' \
> "$FINAL_BEDGRAPH_DIR/H3K4me3_merged.bedGraph"

#### 07. Retain H3K27Ac replicate 1

cp \
"$PREP_DIR/GSM1204474_MDAMB231.H3K27Ac_1.hg19.tags.sorted.bedGraph" \
"$FINAL_BEDGRAPH_DIR/H3K27Ac_rep1.bedGraph"

#### 08. Validate the three final BEDGRAPH files

for FILE in \
    "$FINAL_BEDGRAPH_DIR/H3K4me1_merged.bedGraph" \
    "$FINAL_BEDGRAPH_DIR/H3K4me3_merged.bedGraph" \
    "$FINAL_BEDGRAPH_DIR/H3K27Ac_rep1.bedGraph"
do

    echo "Validating $(basename "$FILE")"

    awk -v file="$FILE" '
    BEGIN {
        FS = OFS = "\t"
        error = 0
        previous_chr = ""
        previous_end = -1
    }

    NR == FNR {
        chrlen[$1] = $2
        next
    }

    {
        if (NF != 4 || !($1 in chrlen) ||
            $2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ ||
            $2 < 0 || $3 <= $2 || $3 > chrlen[$1] ||
            $4 !~ /^[-+]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][-+]?[0-9]+)?$/ ||
            $1 < previous_chr ||
            ($1 == previous_chr && $2 < previous_end)) {

            print "ERROR: Invalid BEDGRAPH at line", FNR
            error = 1
            exit 1
        }

        previous_chr = $1
        previous_end = $3
    }

    END {
        if (error == 0)
            print "Validation passed:", file
    }

    ' "$CHROM_SIZES" "$FILE"

done

#### 09. Convert H3K4me1 to BigWig

"$BEDGRAPH_TO_BIGWIG" \
"$FINAL_BEDGRAPH_DIR/H3K4me1_merged.bedGraph" \
"$CHROM_SIZES" \
"$OUTPUT_DIR/H3K4me1_merged.bw"

#### 10. Convert H3K4me3 to BigWig

"$BEDGRAPH_TO_BIGWIG" \
"$FINAL_BEDGRAPH_DIR/H3K4me3_merged.bedGraph" \
"$CHROM_SIZES" \
"$OUTPUT_DIR/H3K4me3_merged.bw"

#### 11. Convert H3K27Ac to BigWig

"$BEDGRAPH_TO_BIGWIG" \
"$FINAL_BEDGRAPH_DIR/H3K27Ac_rep1.bedGraph" \
"$CHROM_SIZES" \
"$OUTPUT_DIR/H3K27Ac_rep1.bw"

#### 12. Verify final BigWig files

ls -lh "$OUTPUT_DIR"/*.bw

#### Check BigWig metadata

"$BIGWIG_INFO" "$OUTPUT_DIR/H3K4me1_merged.bw"

"$BIGWIG_INFO" "$OUTPUT_DIR/H3K4me3_merged.bw"

"$BIGWIG_INFO" "$OUTPUT_DIR/H3K27Ac_rep1.bw"
