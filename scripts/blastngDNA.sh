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
coords_file="$script_dir/gDNA_coords.tsv"
locus_file="$script_dir/geno_loci.tsv"

# Check required input and reference files
for file in "$query_file" "$subject_file" "$coords_file" "$locus_file"; do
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


# Run blastn with custom output format and save result in $temp_out
if ! blastn -query "$query_file" \
    -subject "$subject_file" \
    -out "$temp_out" \
    -outfmt "6 qseqid sseqid qstart qend sstart send qseq sseq"; then
    echo "Error: BLAST failed for gene $gene." >&2
    exit 1
fi

#echo "Alignment results saved to: $output_file"


# Print header (print this in geno.sh now)
#echo -e "QueryID\tSubjectID\tLocationGene\tChr\tLocationChr\tChange\tMutgDNA\tSeqStart\tSeqEnd\tSeqStartChr\tSeqEndChr\tSeqType\tMutPercentage" > "$output_file"

# uses result of blast seq file vs gDNA file to get point mutations and codon changes (temp_out) 
gawk -F '\t' -v coords_file="$coords_file" -v gene="$gene" -v locus_file="$locus_file" '

    BEGIN {
        delete coord_mapping;
        delete chr_locus_start_mapping;
        delete chr_locus_end_mapping;
        delete chr_mapping;
        delete strand_mapping;
        delete chr_gene_start_mapping;
        delete chr_gene_end_mapping;
    }
    
    # NR => total # of lines
    # FNR => # of lines in current file

    # only do this for file 1
    NR==FNR && FNR ==1 {next} # skip first line bc header
    NR==FNR {
        file1_counter=FNR;
        # Extract the gene name from the first column
        #gene_coords = $1
        # Skip if gene is empty
        if ($1 != "" && $3 != "" && $1 == gene){
            # Create an array of ranges for the current gene
            split($3, ranges, ",");
            n = split($3, ranges, ",");
            for (i = 1; i <= n; i++) {
                split(ranges[i], range, "-");
                start = range[1];
                end = range[2]+0; # +0 ensures end is numeric
                coords_ranges[start] = end; # dont want start to be numeric here bc then storage would be at pos start I think
            }
        }
        next;     
    }

    # only do this for file2 (locus_file)
    NR==file1_counter+FNR && FNR==1 {next} # skip first line of file2 bc header
    NR==file1_counter+FNR {
        file2_counter=FNR;
        # Block for the second file
        # Skip if gene is empty or strand is neither + nor -
        if ($1 != "" && $8 != "" && $9 != "" && $1 == gene && ($6 == "+" || $6 =="-")) {
            chr_mapping[$1] = $2;
            chr_locus_start_mapping[$1] = $3;
            chr_locus_end_mapping[$1] = $4;
            strand_mapping[$1] = $6;
            chr_gene_start_mapping[$1] = $8;
            chr_gene_end_mapping[$1] = $9;
        }
        else {chr_locus = "NA"}
        next;        
    }

    # only do this for file3
    NR==file1_counter+file2_counter+FNR {
    query_id = $1;
    subject_id = $2;
    sstart = $5;
    qseq = $7;
    sseq = $8;
    seqtype = "bla";
    send = $6;

    for (i = 1; i <= length(qseq); i++) {
        qchar = substr(qseq, i, 1);
        schar = substr(sseq, i, 1);

        #extract codon
        if (qchar != schar) {
            location = sstart + i - 1;
            change = schar " -> " qchar;
            if (location % 3==0){
                #last nt in codon
                codonmut = substr(qseq, i-2, 3);
                codonwt = substr(sseq, i-2, 3);
            }
            else if (location % 3==1) {
                #first nt in codon
                    codonmut = substr(qseq, i, 3);
                    codonwt = substr(sseq, i, 3);
            }
            else {
                #second nt in codon
                codonmut = substr(qseq, i-1, 3);
                codonwt = substr(sseq, i-1, 3);
            }
            
            # Check if location is within any of the ranges of the cds => is an exon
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

            #include genomic locus
            #mutLocus = chr_locus_start_mapping + location -1
            #BUT gene (RefSeq) often starts ~500 bp upstream of gene start on locus and ends ~200 bp downstream of gene locus => need to consider this when deriving gene locus from alignment w gene, otherwise needs extra alignment
            #so the diff between chr locus start and gene locus start needs to be considered
            locus_diff_start = chr_locus_start_mapping[gene] - chr_gene_start_mapping[gene];
            locus_diff_end = chr_gene_end_mapping[gene] - chr_locus_end_mapping[gene];
            chr = chr_mapping[gene];

            #need to switch counting dir if gene is on - strand
            if (strand_mapping[gene]=="+") {
                # print strand_mapping[gene];

                chr_locus = chr_locus_start_mapping[gene]+location-1-locus_diff_start;
                # print chr_locus_start_mapping[gene] "+" location "-1+" locus_diff_start " = " chr_locus;

                # also print seqstart and seqend on chr level
                seqstart_chr = chr_locus_start_mapping[gene]+sstart-1-locus_diff_start;
                seqend_chr = chr_locus_start_mapping[gene]+send-1-locus_diff_start;
            }
            else {
                chr_locus = chr_locus_end_mapping[gene]-location+1+locus_diff_end;
                # print chr_locus_end_mapping[gene] "-" location "+1-" locus_diff_end " = " chr_locus;
                # print strand_mapping[gene];

                # also print seqstart and seqend on chr level
                # switch start and end here if rev stranded gene
                seqend_chr = chr_locus_end_mapping[gene]-sstart+1+locus_diff_end;
                seqstart_chr = chr_locus_end_mapping[gene]-send+1+locus_diff_end;
            }

            # also print seqrange (sstart and send)

            
            print query_id "\t" subject_id "\t" location "\t" chr "\t" chr_locus "\t" change "\t" "g." location schar ">" qchar "\t" sstart "\t" send "\t" seqstart_chr "\t" seqend_chr "\t" seqtype;
        }
    }
    # print one line per analysed sample, add more for each detected mut
    #print query_id "\t" subject_id "\t" "" "\t" "" "\t" "" "\t" "" "\t" "" "\t" "" "\t" "" "\t" "seqstart_chr" "\t" "seqend_chr" "\t" "";
}' "$coords_file" "$locus_file" "$temp_out" >> "$output_file"
