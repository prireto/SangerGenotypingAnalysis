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

output_file_cds="/home/vera/gueseer/Projects/cancerna/genotyping/analysis/"$DATE"-"$output_file"_CDS.tsv"
output_file_gDNA="/home/vera/gueseer/Projects/cancerna/genotyping/analysis/"$DATE"-"$output_file"_gDNA.tsv"


#rev compl. RXX seqs
/home/vera/gueseer/Pipelines/veralab_genotyping/reverseComplement.sh "$query_file"

sense_file="${query_file%%.*}""_sense.fasta"


# define genes for geno:

GENES=('sf3b1' 'u2af1' 'srsf2' 'gna11' 'gnaq')

# print header for cds
echo -e "QueryID\tSubjectID\tLocation\tChange\tMutcDNA\tCodonChange\tAAChange\tSeqStart\tSeqEnd\tSeqType\tSynonymous\tMutPercentage" > "$output_file_cds"
# print header for gDNA
echo -e "QueryID\tSubjectID\tLocationGene\tChr\tLocationChr\tChange\tMutgDNA\tSeqStart\tSeqEnd\tSeqStartChr\tSeqEndChr\tSeqType\tMutPercentage" > "$output_file_gDNA"

for gene in "${GENES[@]}"
do
    #run cds analysis for all genes
    /home/vera/gueseer/Pipelines/veralab_genotyping/blastnCDS.sh "$sense_file" "$gene" "bla" >> "$output_file_cds"

    #run gDNA analysis for all
    /home/vera/gueseer/Pipelines/veralab_genotyping/blastngDNA.sh "$sense_file" "$gene" "bla" >> "$output_file_gDNA"
done

echo "Blast genotyping complete. Output saved to $output_file_cds and $output_file_gDNA"
