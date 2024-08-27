#!/bin/bash

set -e

input="$1"

while read -r file one two; do
	output="subsequence_${file}.tsv"
	echo "${one}	${two}" >> $output
done < "${input}"

