#!/bin/bash

set -e;
set -u;

usage() {
cat << EOF
Usage: ./run_alignment.sh [options]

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

if [ -z "${experimentdir}" ]; then
    echo "Experiment directory not specified"
    exit 1;
elif [ ! -d ${experimentdir} ]; then
    echo "Experiment directory '${experimentdir}' does not exist"
    exit 1;
fi

# Check python version (we should be in the virtual environment)
python_version=$(python --version 2>&1)
if [ "${python_version}" != "Python 2.7.18" ]; then
	echo "Incorrect python version"
	exit 1
fi

# STATICDATADIR="/home/maarten/projects/Ribosome_Diricore_pipeline/Riboseq_part/REF/"
STATICDATADIR="${diricoredir}/"

INDIR="${experimentdir}/output/clean/"
OUTDIR="${experimentdir}/output/tophat_out/"

# BOWTIE_PATH="/home/maarten/diricore/opt/bowtie2-2.0.6/"
BOWTIE_PATH="/usr/bin"
TOPHAT_BIN="/home/maarten/.local/bin/tophat"

REF="${STATICDATADIR}/diricore_genomic_data/${species}/genome"
GTF="${STATICDATADIR}/diricore_genomic_data/${species}/transcripts.gff"
TIDX="${STATICDATADIR}/diricore_genomic_data/${species}/transcripts"
# TIDX="${STATICDATADIR}/transcripts/${species}/transcripts"

###

align_file () {
	fn="$1"
	bn=$(basename $fn)
	b=${bn%%.*}
	
    od="${OUTDIR}/${b}"

    mkdir -p "${od}"

    tophat_out="${od}/tophat.out"

    echo "Starting alignment of file: $bn";

    python ${TOPHAT_BIN} -n 2 -m 1 \
        --no-novel-juncs --no-novel-indels --no-coverage-search \
		-G "${GTF}" \
		--transcriptome-index "${TIDX}" \
        -o "${od}" \
        -p 1 "${REF}" "${fn}" \
        |& tee "${tophat_out}"

    echo "Filtering: $bn";

	bamfile="${od}/accepted_hits.bam"
	outfile="${od}/accepted_hits.hqmapped.bam"

	samtools view -h -q10 -F260 "${bamfile}" -b -o "${outfile}"
}

###

# First make sure the transcriptome index is valid

python ${TOPHAT_BIN} -G "${GTF}" --transcriptome-index "${TIDX}" "${REF}"

# Then call tophat for each input file

for fn in ${INDIR}/*.fastq.gz; do
	align_file "${fn}" &
done

wait

echo "Done filtering";
###
