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

printf "file\traw\tclean\tmapped\n" > ${of}

get_number() {
	expr="$1"
	file="$2"
	line=$(grep "${expr}" "${file}")
	number=$(expr "${line}" : "[^0-9]*\([0-9]\+\)$")
	echo $number
}

for fq in ${project}/fastq/*.fastq.gz; do

	bn=$(basename $fq)
	fn=${bn%%.*}

	echo ${fn}

	# Count lines in fq first
	fq_count=$(zcat $fq | wc -l)
	fq_count=$((fq_count / 4))

	f_log="${project}/STAR/${fn}/Log.final.out"

	fq_clean_count=$(get_number 'Number of input reads' ${f_log})
	fq_mapped_count=$(get_number 'Uniquely mapped reads number' ${f_log})

	printf "${fn}\t${fq_count}\t${fq_clean_count}\t${fq_mapped_count}\n" >> ${of}
done
