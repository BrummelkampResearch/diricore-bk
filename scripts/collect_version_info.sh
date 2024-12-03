#!/bin/bash

set -e;
set -u;

usage() {
cat << EOF
Usage: ./collect_version_info.sh <outputfile>
EOF
}

if [ $# != 1 ]; then
	usage
	exit 1
fi

of="$1"

(
	echo "bowtie version"
	bowtie2 --version
	echo

	echo "-----------------------------"
	echo "STAR version"
	STAR --version
	echo

	echo "-----------------------------"
	echo "cutadapt version"
	cutadapt --version
	echo

	echo "-----------------------------"
	echo "samtools version"
	samtools --version
) > ${of}
