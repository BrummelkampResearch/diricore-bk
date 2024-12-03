#!/bin/bash

set -e;
set -u;

usage() {
cat << EOF
Usage: ./run_alignment_with_STAR.sh [options]

Where options are

  -h, --help
  -p, --project=<project directory>
  -r, --reference=<reference genome (for STAR)>

EOF
}

export project=""
export star="/usr/bin/STAR"
export reference=""

options=$(getopt -l "help,project:,reference:" -o "hp:r:" -a -- "$@")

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
        
		-r|--reference)
			shift
			export reference="$1"
		;;
        
		--)
			shift
			break
			;;
    esac
	shift
done

if [ ! -d ${reference} ]; then
    echo "Directory ${reference} does not exist"
    exit 1;
fi

if [ -z "${project}" ]; then
    echo "project directory not specified"
    exit 1;
elif [ ! -d ${project} ]; then
    echo "project directory '${project}' does not exist"
    exit 1;
fi

INDIR="${project}/clean/"
OUTDIR="${project}/STAR/"

###

align_file () {
	fn="$1"
	bn=$(basename $fn)
	b=${bn%%.*}
	
    od="${OUTDIR}/${b}"

    mkdir -p "${od}"

    echo "Starting alignment of file: $bn";

	STAR --genomeDir "${reference}" \
		--runThreadN 12 \
		--readFilesIn "${fn}" \
		--readFilesCommand zcat \
		--outFileNamePrefix "${od}/" \
		--outSAMtype BAM SortedByCoordinate \
		--quantMode GeneCounts

	# samtools sort "${od}/Aligned.out.bam" -o "${od}/accepted_hits.bam"
	ln -s "${od}/Aligned.sortedByCoord.out.bam" "${od}/accepted_hits.bam"

	bamfile="${od}/accepted_hits.bam"
	outfile="${od}/accepted_hits.hqmapped.bam"

	samtools view -h -q10 -F260 "${bamfile}" -b -o "${outfile}"
}

###

# Then STAR for each input file

for fn in ${INDIR}/*.fastq.gz; do
	align_file "${fn}"
done

wait

echo "Done aligning";
###
