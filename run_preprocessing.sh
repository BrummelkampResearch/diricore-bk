#!/bin/bash

set -e;
set -u;

usage() {
cat << EOF
Usage: ./run_preprocessing.sh [options]

Where options are

  -h, --help
  -s, --species=<species>
  -a, --adapter=<adapter sequence>
  -d, --diricore-dir=<diricore-directory>
  -e, --experiment-dir=<experiment-directory>

EOF
}

export species=mouse
export adapter="TCGTATGCCGTCTTCTGCTTG"
export diricoredir="/media/data/nas_scratch/maarten/diricore/"
export experimentdir=""

options=$(getopt -l "help,species:,adapter:,diricore-dir:,experiment-dir:" -o "hs:a:d:e:" -a -- "$@")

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
        
        -a|--adapter)
            shift
            export adapter="$1"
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

INDIR="${experimentdir}/input/fastq/";
OUTDIR="${experimentdir}/output/clean/";

BOWTIE_BIN="/home/maarten/diricore/opt/bowtie2-2.0.6/bowtie2";
RRNA_REF="${STATICDATADIR}/rRNAs";
TRNA_REF="${STATICDATADIR}/tRNAs";


###
mkdir -p $OUTDIR

ls -1 ${INDIR}/*.fastq.gz | while read fn; do
    bn=$(basename "$fn");
    b=${bn%%.*};

    of="${OUTDIR}/${b}.fastq.gz";
    ca_err="${OUTDIR}/${b}.clipadapt.err";
    ca2_err="${OUTDIR}/${b}.clipadapt_2.err";
    rrna_err="${OUTDIR}/${b}.rrna.err";
    trna_err="${OUTDIR}/${b}.trna.err";

    tmpfile=$(tempfile -d "/tmp/" -s ".${b}.rrna_cleaned.tmp.fastq.gz");

    echo "Starting preprocessing of file: ${bn}";

    gzip -dc "${fn}" \
    | cutadapt --quality-base=33 -a "${adapter}" -O 7 -e 0.15 -m 20 -q 5 --untrimmed-output=/dev/null - 2> "${ca_err}" \
    | cutadapt --quality-base=33 -a "GGCATTAACGCGAACTCGGCCTACAATAGT" -a "AAGCGTGTACTCCGAAGAGGATCCAAA" -O 7 -e 0.15 -m 20 - 2> "${ca2_err}" \
    | ${BOWTIE_BIN} --seed 42 -p 1 --local --un-gz "${tmpfile}" "${RRNA_REF}" - \
    > /dev/null |& tee "${rrna_err}"

    gzip -dc "${tmpfile}" \
    | ${BOWTIE_BIN} --seed 42 --local --un-gz "${of}" "${TRNA_REF}" - \
    > /dev/null |& tee "${trna_err}"

    rm ${tmpfile};
done

echo "Done with preprocessing";
###
