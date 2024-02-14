#!/bin/bash

set -e;
set -u;

usage() {
cat << EOF
Usage: ./run_subsequence_analysis.sh [options]

Where options are

  -h, --help
  -s, --species=<species>
  -p, --project-name=<project-name>
  -m, --minreads=<minreads>
  -d, --diricore-dir=<diricore-directory>
  -e, --experiment-dir=<experiment-directory>

EOF
}

export species=mouse
export projectname=unnamed
export minreads=100
export diricoredir="/media/data/nas_scratch/maarten/diricore/"
export experimentdir=""

options=$(getopt -l "help,species:,project-name:,min-reads:,diricore-dir:,experiment-dir:" -o "hs:p:m:d:e:" -a -- "$@")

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
        
        -p|--project-name)
            shift
            export projectname="$1"
        ;;
        
        -m|--min-reads)
            shift
            export minreads="$1"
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

OUTDIR="${experimentdir}/output/subsequence_data/";
INDIR="${experimentdir}/output/tophat_out/";
PLOTDIR="${experimentdir}/output/figures/";
SAMPLENAME_FILE="${experimentdir}/input/metadata/subsequence_samplenames.tsv";
CONTRAST_FILE="${experimentdir}/input/metadata/subsequence_contrasts.tsv";

if [ ! -e ${SAMPLENAME_FILE} ]; then
    echo "Sample file ${SAMPLENAME_FILE} does not exist"
    exit 1
fi

if [ ! -e ${CONTRAST_FILE} ]; then
    echo "Contrast file ${CONTRAST_FILE} does not exist"
    exit 1
fi

if [ ! -d ${INDIR} ]; then
    echo "Tophat directory does not exist"
    exit 1
fi

INDEXDATAFN="${STATICDATADIR}/subseq_index_data.pkl.gz"
of="${OUTDIR}/${projectname}.subsequence_data.frame0.hdf5"

if [ -e ${of} ]; then rm ${of}; fi

###
mkdir -p ${OUTDIR}
mkdir -p "${PLOTDIR}/subsequence_shift_plots/"

ls -1 ${INDIR}/*/accepted_hits.hqmapped.bam | sort -V | while read bamfn; do

    b=$(basename $(dirname "$bamfn"));
    
    python2.7 ${diricoredir}/diricore_pipeline/bin/extract_subsequences.py \
        -v \
        run \
        -o "${of}" \
        -f 0 \
        "${INDEXDATAFN}" \
        "${b},${bamfn}"
done

# create subsequence shift plots
python2.7 bin/plot_subsequence_shifts.py \
    -o ${PLOTDIR}/subsequence_shift_plots/${projectname}.m${minreads}. \
    -m $minreads \
    --sample-names ${SAMPLENAME_FILE} \
    --contrasts ${CONTRAST_FILE} \
    "${of}"
###
