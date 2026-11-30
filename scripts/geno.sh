#!/bin/bash

# run this after manual cropping of fasta files

# needes args: input fasta file, output tsv file

# Check if the required arguments are provided
if [ "$#" -lt 2 ]; then
 echo "Usage: $0 query.fasta output"
 exit 1
fi

# set date variable
DATE=$(date +%Y-%m-%d)

# Input files
query_file=$1
output_file=$2

if [ ! -f "$query_file" ]; then
    echo "Error: Input FASTA file not found: $query_file" >&2
    exit 1
fi

# set paths
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

output_file_cds="$script_dir/analysis/"$DATE"-"$output_file"_CDS.tsv"
output_file_gDNA="$script_dir/analysis/"$DATE"-"$output_file"_gDNA.tsv"

mkdir -p "$script_dir/analysis"


#rev compl. RXX seqs
"$script_dir/reverseComplement.sh" "$query_file"

sense_file="${query_file%.*}""_sense.fasta"


# define genes for geno:

# Default genes
default_genes=(sf3b1 srsf2 gna11 gnaq)

# Use user-specified genes if provided; otherwise, use defaults
if [ "$#" -gt 2 ]; then
    genes=("${@:3}")
else
    genes=("${default_genes[@]}")
fi

for gene in "${genes[@]}"; do
    if [ ! -f "$script_dir/seqs/${gene}_gDNA.fasta" ]; then
        echo "Error: Reference file for gene '$gene' not found." >&2
        exit 1
    fi
done

# print header for cds
echo -e "QueryID\tSubjectID\tLocation\tChange\tMutcDNA\tCodonChange\tAAChange\tSeqStart\tSeqEnd\tSeqType\tSynonymous\tMutPercentage" > "$output_file_cds"
# print header for gDNA
echo -e "QueryID\tSubjectID\tLocationGene\tChr\tLocationChr\tChange\tMutgDNA\tSeqStart\tSeqEnd\tSeqStartChr\tSeqEndChr\tSeqType\tMutPercentage" > "$output_file_gDNA"

for gene in "${genes[@]}"
do
    #run cds analysis for all genes
    "$script_dir/blastnCDS.sh" "$sense_file" "$gene" "$output_file_cds"

    #run gDNA analysis for all
    "$script_dir/blastngDNA.sh" "$sense_file" "$gene" "$output_file_gDNA"
done

echo "Blast genotyping complete. Output saved to $output_file_cds and $output_file_gDNA"
