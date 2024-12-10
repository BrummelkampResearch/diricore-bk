#!/bin/bash

set -e;
set -u;

usage() {
cat << EOF
Usage: ./collect_version_info.sh <project-dir> <outputfile>
EOF
}

if [ $# != 2 ]; then
	usage
	exit 1
fi

project="$1"
of="$2"

if [ ! -d "${project}" ]; then
	echo "Not a project dir"
	exit 1
fi

printf "raw\tclean\tmapped\tmapped_hq\n" > ${of}

for fq in ${project}/fastq/*.fastq.gz; do

	fn=$(basename $fq)

	echo ${fn}

	# Count lines in fq first
	fq_count=$(zcat $fq | wc -l)
	fq_count=$((fq_count / 4))

	fq_clean_count=$(zcat "${project}/clean/${fn}" | wc -l)
	fq_clean_count=$((fq_clean_count / 4))

	printf "${fq_count}\t${fq_clean_count}\t0\t0\n" >> ${of}
done
