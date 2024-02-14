#!/bin/bash

set -e;
set -u;


usage() {
cat << EOF
Usage: ./run_preprocessing.sh [options]

Where options are

  -h, --help
  -s, --species=<species>
  -d, --diricore-dir=<diricore-directory>
  -e, --experiment-dir=<experiment-directory>

EOF
}

export species=mouse
export diricoredir="/media/data/nas_scratch/maarten/diricore/"
export experimentdir=""

options=$(getopt -l "help,species:,diricore-dir:,experiment-dir:" -o "hs:d:e:" -a -- "$@")

eval set -- "$options"

while true; do
    case "$1" in
        
        -h|--help)
            usage
            exit 0
        ;;
        
        -s|--species)
            shift
            export species="$1"
        ;;
        
        -d|--diricore-dir)
            shift
            export diricoredir="$1"
        ;;
        
        -e|--experiment-dir)
            shift
            export experimentdir="$1"
        ;;

		--)
			shift
			break
			;;
    esac
	shift
done

if [ ! -d ${diricoredir} ]; then
    echo "Directory ${diricoredir} does not exist"
    exit 1;
fi

STATICDATADIR="${diricoredir}/diricore_genomic_data/${species}/"

INDIR="${experimentdir}/output/clean/"
OUTDIR="${experimentdir}/output/tophat_out/"

BOWTIE_PATH="/home/maarten/diricore/opt/bowtie2-2.0.6/"
TOPHAT_BIN="/home/maarten/diricore/opt/tophat-2.0.7/tophat2"

REF="${STATICDATADIR}/genome"
GTF="${STATICDATADIR}/transcripts.gff"
TIDX="${STATICDATADIR}/transcripts"

# BOWTIE_PATH="/opt/bowtie2-2.0.6/";
# TOPHAT_BIN="/opt/tophat-2.0.7/tophat2";

# INDIR="./data/output/clean/";
# OUTDIR="./data/output/tophat_out/";

# species=$1;

# REF="./staticdata/${species}/genome";
# GTF="./staticdata/${species}/transcripts.gff";
# TIDX="./staticdata/${species}/transcripts";


###
ls -1 ${INDIR}/*.fastq.gz | while read fn; do
    bn=$(basename "$fn");
    b=${bn%%.*};

    od="${OUTDIR}/${b}";
    mkdir -p "${od}"
    thout="${OUTDIR}/${b}/tophat.out"
    therr="${OUTDIR}/${b}/tophat.err"

    echo "Starting alignment of file: $bn";

    PATH="${BOWTIE_PATH}:$PATH" \
        ${TOPHAT_BIN} --seed 42 -n 2 -m 1 \
        --no-novel-juncs --no-novel-indels --no-coverage-search \
        --segment-length 25 \
        --transcriptome-index "${TIDX}" -G "${GTF}" \
        -o "${od}" \
        -p 1 "${REF}" "${fn}" \
        > "${thout}" |& tee "${therr}"
done

echo "Done with alignments; now filtering out non-primary/low-quality alignments";

# isolate "hqmapped" reads
ls -1 ${OUTDIR}/*/accepted_hits.bam | while read fn; do
    dn=$(dirname "$fn");
    of="${dn}/accepted_hits.hqmapped.bam";

    cat \
        <(samtools view -H "${fn}") \
        <(cat "${fn}" | samtools view -q10 -F260 -) \
    | samtools view -bS - \
    > "${of}";
done

echo "Done filtering";
###
