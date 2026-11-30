#!/bin/bash

#get mut positions from blastn

# Check if the required arguments are provided
if [ "$#" -ne 3 ]; then
 echo "Usage: $0 query.fasta gene output.tsv"
 exit 1
fi

# Input files
query_file=$1
gene=$2
output_file=$3

# set paths
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
subject_file="$script_dir/seqs/${gene}_gDNA.fasta"
coords_file="$script_dir/CDS_coords.tsv"
codon_file="$script_dir/codons.tsv"

# Check required input and reference files
for file in "$query_file" "$subject_file" "$coords_file" "$codon_file"; do
    if [ ! -f "$file" ]; then
        echo "Error: Required file not found: $file" >&2
        exit 1
    fi
done

# Check dependencies
if ! command -v blastn >/dev/null 2>&1; then
    echo "Error: BLAST+ (blastn) is not installed or not in PATH." >&2
    exit 1
fi

if ! command -v gawk >/dev/null 2>&1; then
    echo "Error: GNU awk (gawk) is not installed or not in PATH." >&2
    exit 1
fi

#tmp storage file
temp_out=$(mktemp)
trap 'rm -f "$temp_out"' EXIT


# Run blastn with custom output format and save in $temp_out
if ! blastn -query "$query_file" \
    -subject "$subject_file" \
    -out "$temp_out" \
    -outfmt "6 qseqid sseqid qstart qend sstart send qseq sseq"; then
    echo "Error: BLAST failed for gene $gene." >&2
    exit 1
fi
#echo "Alignment results saved to: $output_file"


# grep gene name from input file
# grep cds_seq ($5) from cds_coords file adn save as cds_seq
# 

# Print header
# echo -e "QueryID\tSubjectID\tLocation\tChange\tMutcDNA\tCodonChange\tAAChange\tSeqType\tSeqStart\SeqEnd\tSynonymous\tMutPercentage" > "$output_file"

# blast seq file vs gDNA/cds file to get point mutations and codon changes.
gawk -F '\t' -v coords_file="$coords_file" -v gene="$gene" '
    # map 1st col to 3rd col of codon table
    BEGIN {
        delete codon_mapping;
        delete coord_mapping;
        delete coords_ranges;
     }
    # only do this for file1
    # FNR starts at 1 w each new file and increases for each line
    # NR starts at 1 at the beginning of the code and then increases for each line throughout all files (no reset)
    # NR==FNR &&FNR==1 {next} # skip first line bc header
    NR==FNR {
        file1_counter=FNR;
        if ($1 != "" && $3 != "") {
            codon_mapping[$1] = $3;
        }
        next;
    }
    # only do this for file2
    NR==file1_counter+FNR && FNR==1 {next} # skip first line of file2 bc header
    NR==file1_counter+FNR {
        file2_counter=FNR;
        # Block for the second file
        # Skip if gene is empty
        if ($1 != "" && $5 != "" && $1 == gene){
            # Create an array of ranges for the current gene
            split($5, ranges, ",");
            n = split($5, ranges, ",");
            for (i = 1; i <= n; i++) {
                split(ranges[i], range, "-");
                start = range[1];
                end = range[2]+0; # +0 ensures end is numeric
                coords_ranges[start] = end; # dont want start to be numeric here bc then storage would be at pos start I think
            }
        }
        next;        
    }
    # only do this for file3
    NR==file1_counter+file2_counter+FNR {
    query_id = $1;
    subject_id = $2;
    sstart = $5;
    qseq = $7;
    sseq = $8;
    codonmut = "bla";
    codonwt = "bla";
    aawt = "bla";
    aamut = "bla";
    protmut = "bla";
    seqtype = "bla";
    synonymous = "bla";
    send = $6;

    # print one line per analysed sample, add more for each detected mut
    print query_id "\t" subject_id "\t" "" "\t" "" "\t" "" "\t" "" "\t" "" "\t" sstart "\t" send "\t" "" "\t" "";

    for (i = 1; i <= length(qseq); i++) {
        # iterate over all seqed positions
        qchar = substr(qseq, i, 1);
        schar = substr(sseq, i, 1);

        #extract codon - if bases do not match
        if (qchar != schar) {
            location = sstart + i - 1;
            change = schar " -> " qchar;
            if (location % 3==0){
                #last nt in codon
                codonmut = substr(qseq, i-2, 3);
                codonwt = substr(sseq, i-2, 3);
                protmut = location/3
            }
            else if (location % 3==1) {
                #first nt in codon
                    codonmut = substr(qseq, i, 3);
                    codonwt = substr(sseq, i, 3);
                    protmut = (location+2)/3
            }
            else {
                #second nt in codon
                codonmut = substr(qseq, i-1, 3);
                codonwt = substr(sseq, i-1, 3);
                protmut = (location+1)/3
            }
            
            # Retrieve value for aawt from the mapping
            aawt = codon_mapping[codonwt];
            aamut = codon_mapping[codonmut];

            # Check if the mutation is synonymous
            if(aawt == aamut){
                synonymous = "yes";
            }
            else
            {
                synonymous = "no";
            }

            # Check if location is within any of the ranges
            for (x in coords_ranges) {
                end = coords_ranges[x];
                # +0 ensures end is numeric
                if (location >= (x+0) && location <= end) {
                    seqtype = "exon";
                    break;
                } else {
                    seqtype = "intron";
                }
            }

            # also print seqrange (sstart and send)

            # Print only if seqtype == exon (i.e. actually part of the seq region and properly aligned)
            if(seqtype == "exon"){
                print query_id "\t" subject_id "\t" location "\t" change "\t" "c." location schar ">" qchar "\t" codonwt ">" codonmut "\t" aawt protmut aamut "\t" sstart "\t" send "\t" seqtype "\t" synonymous;
            }   
        }
    }
}' "$codon_file" "$coords_file" "$temp_out" >> "$output_file"
