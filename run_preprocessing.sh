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
export adapter="CTGTAGGCACCATCAAT"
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

if [ -z "${experimentdir}" ]; then
    echo "Experiment directory not specified"
    exit 1;
elif [ ! -d ${experimentdir} ]; then
    echo "Experiment directory '${experimentdir}' does not exist"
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

preprocessfile () {
	fn=$1
	bn=$(basename $fn)
	
	b="${OUTDIR}/${bn%%.*}"

    of="${b}.fastq.gz";
    ca_err="${b}.clipadapt.err";
    ca2_err="${b}.clipadapt_2.err";
    rrna_err="${b}.rrna.err";
    trna_err="${b}.trna.err";

    tmpfile=$(mktemp -u "/tmp/${bn%%.*}-XXXXXXXX");
	mkfifo ${tmpfile}

    echo "Starting preprocessing of file: ${fn}"

	cutadapt --quiet --quality-base=33 -a "${adapter}" -O 7 -e 0.15 -m 20 -q 5 --untrimmed-output=/dev/null ${fn} | \
    cutadapt --quiet --quality-base=33 -a "GGCATTAACGCGAACTCGGCCTACAATAGT" -a "AAGCGTGTACTCCGAAGAGGATCCAAA" -O 7 -e 0.15 -m 20 - | \
    ${BOWTIE_BIN} --seed 42 -p 1 --local --un "${tmpfile}" "${RRNA_REF}" - > /dev/null |& tee "${rrna_err}" &

    ${BOWTIE_BIN} --seed 42 --local --un-gz "${of}" "${TRNA_REF}" ${tmpfile} > /dev/null |& tee "${trna_err}"

    rm ${tmpfile};
}

for fn in ${INDIR}/*.fastq.gz; do
	preprocessfile "${fn}" &
done

wait

echo "Done with preprocessing";
###
