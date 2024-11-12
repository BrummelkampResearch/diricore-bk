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

OUTDIR="${experimentdir}/output/rpf_5p_density/";
INDIR="${experimentdir}/output/tophat_out/";
PLOTDIR="${experimentdir}/output/figures/";
SAMPLENAME_FILE="${experimentdir}/input/metadata/rpf_density_samplenames.tsv";
CONTRAST_FILE="${experimentdir}/input/metadata/rpf_density_contrasts.tsv";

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

INDEXDATA_FILE="${diricoredir}/diricore_genomic_data/${species}/transcript_data.hdf5";
MAPS_FILE="${diricoredir}/diricore_genomic_data/${species}/codon_regions.width_61.hdf5";
MAPSSTART_FILE="${diricoredir}/diricore_genomic_data/${species}/codon_regions.START_Other_ATG.width_61.hdf5";

mkdir -p ${OUTDIR}
mkdir -p "${PLOTDIR}/rpf_5p_density_plots/"

###
# { setup
of="${OUTDIR}/${projectname}.txcoord_counts.hdf5";

if [ ! -f "${of}" ]; then
	# map RPFs to transcriptome coordinates
	python bin/map_rpfs_to_transcriptome_positions.py \
		-t "${INDEXDATA_FILE}" \
		-o "${of}" \
		-b <(\
			ls -1 ${INDIR}/*/accepted_hits.hqmapped.bam | sort -V | while read fn; do
					b=$(basename $(dirname "$fn"));
					b=${b%%.*};

					echo -e "${b}\t${fn}";
				done \
			)
fi
# }

# { generate RPF density shift plots
datafile="${of}";
echo -ne "\
Ala\tGCA,GCC,GCG,GCT
Arg\tCGA,CGC,CGG,CGT,AGA,AGG
Asn\tAAC,AAT
Asp\tGAC,GAT
Cys\tTGC,TGT
Gln\tCAA,CAG
Glu\tGAA,GAG
Gly\tGGA,GGC,GGG,GGT
His\tCAC,CAT
Ile\tATA,ATC,ATT
Leu\tCTA,CTC,CTG,CTT,TTA,TTG
Lys\tAAA,AAG
Met\tATG
Phe\tTTC,TTT
Pro\tCCA,CCC,CCG,CCT
Ser\tTCA,TCC,TCG,TCT,AGC,AGT
Thr\tACA,ACC,ACG,ACT
Trp\tTGG
Tyr\tTAC,TAT
Val\tGTA,GTC,GTG,GTT
" | while read aa codongroupstr; do
    of="${PLOTDIR}/rpf_5p_density_plots/${projectname}.m${minreads}.${aa}.rpf_5p_density_shift_plot.pdf";
    codons=$(echo $codongroupstr | sed 's/,/ /g');

    python bin/plot_rpf_5p_density.py \
        -c "${CONTRAST_FILE}" \
        -n "${SAMPLENAME_FILE}" \
        -o "${of}" \
        -m ${minreads} \
        "${datafile}" \
        ${MAPS_FILE} \
        ${codons}
done

# RPF density at special codons
# (START/other ATG)
echo -ne "\
ATG_split\tSTART_ATG,Other_ATG
" | while read aa codongroupstr; do
    of="${PLOTDIR}/rpf_5p_density_plots/${projectname}.m${minreads}.${aa}.rpf_5p_density_shift_plot.pdf";
    codons=$(echo $codongroupstr | sed 's/,/ /g');

    python bin/plot_rpf_5p_density.py \
        -c "${CONTRAST_FILE}" \
        -n "${SAMPLENAME_FILE}" \
        -o "${of}" \
        -m ${minreads} \
        "${datafile}" \
        ${MAPSSTART_FILE} \
        ${codons}
done
