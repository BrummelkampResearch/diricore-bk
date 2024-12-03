#!/bin/bash

set -e;
set -u;

usage() {
cat << EOF
Usage: ./run_preprocessing.sh [options]

Where options are

  -h, --help
  -p, --project=<projectdir>
  -s, --species=<species>
  -a, --adapter=<adapter sequence>
  -d, --diricore-dir=<diricore-directory>

EOF
}

export project=""
export species=mouse
export adapter="CTGTAGGCACCATCAAT"
export diricoredir="/srv/data/diricore"
export fastqdir=""

options=$(getopt -l "help,project:,species:,adapter:,diricore-dir:" -o "hp:s:a:d:" -a -- "$@")

eval set -- "$options"

while true; do
    case "$1" in
        
        -h|--help)
            usage
            exit 0
        ;;

		-p|--project)
			shift
			export project="$1"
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

STATICDATADIR="${diricoredir}/static-data/${species}/"
if [ ! -d ${STATICDATADIR} ]; then
    echo "Directory ${STATICDATADIR} does not exist"
    exit 1;
fi

RRNA_REF="${STATICDATADIR}/rRNAs";
TRNA_REF="${STATICDATADIR}/tRNAs";

INDIR="${diricoredir}/${project}/fastq/";
OUTDIR="${diricoredir}/${project}/clean/";

###
mkdir -p $OUTDIR

preprocessfile () {
	fn=$1
	bn=$(basename $fn)
	
	b="${OUTDIR}/${bn%%.*}"

    of="${b}.fastq.gz";
    rrna_err="${b}.rrna.err";
    trna_err="${b}.trna.err";

    tmpfile=$(mktemp -u "/tmp/${bn%%.*}-XXXXXXXX");
	mkfifo ${tmpfile}

    echo "Start preprocessing of file: ${fn}"

	cutadapt --quiet --quality-base=33 -a "${adapter}" -O 7 -e 0.15 -m 20 -q 5 --trimmed-only ${fn} | \
    bowtie2 -x "${RRNA_REF}" -p 1 --local --un "${tmpfile}" - > /dev/null |& tee "${rrna_err}" &

    bowtie2 -x "${TRNA_REF}" --local --un-gz "${of}" ${tmpfile} > /dev/null |& tee "${trna_err}"

    rm ${tmpfile};
}

for fn in ${INDIR}/*.fastq.gz; do
	preprocessfile "${fn}" &
done

wait

echo "Done with preprocessing";
###
