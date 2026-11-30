#!/bin/bash

# post cropping manually

# needes args: input fasta file, output tsv file

# Check if the required arguments are provided
if [ "$#" -ne 2 ]; then
 echo "Usage: $0 query.fasta output"
 exit 1
fi

# set date variable
DATE=$(date +%Y-%m-%d)

# Input files
query_file=$1
output_file=$2

# set paths
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

output_file_cds="$script_dir/analysis/"$DATE"-"$output_file"_CDS.tsv"
output_file_gDNA="$script_dir/analysis/"$DATE"-"$output_file"_gDNA.tsv"

mkdir -p "$script_dir/analysis"


#rev compl. RXX seqs
$script_dir/reverseComplement.sh "$query_file"

sense_file="${query_file%.*}""_sense.fasta"


# define genes for geno:

GENES=('sf3b1' 'u2af1' 'srsf2' 'gna11' 'gnaq')

# print header for cds
echo -e "QueryID\tSubjectID\tLocation\tChange\tMutcDNA\tCodonChange\tAAChange\tSeqStart\tSeqEnd\tSeqType\tSynonymous\tMutPercentage" > "$output_file_cds"
# print header for gDNA
echo -e "QueryID\tSubjectID\tLocationGene\tChr\tLocationChr\tChange\tMutgDNA\tSeqStart\tSeqEnd\tSeqStartChr\tSeqEndChr\tSeqType\tMutPercentage" > "$output_file_gDNA"

for gene in "${GENES[@]}"
do
    #run cds analysis for all genes
    $script_dir/blastnCDS.sh "$sense_file" "$gene" "bla" >> "$output_file_cds"

    #run gDNA analysis for all
    $script_dir/blastngDNA.sh "$sense_file" "$gene" "bla" >> "$output_file_gDNA"
done

echo "Blast genotyping complete. Output saved to $output_file_cds and $output_file_gDNA"
