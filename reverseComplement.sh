#!/bin/bash

# Check if an input file is provided
if [ $# -ne 1 ]; then
    echo "Usage: $0 input.fasta"
    exit 1
fi

# Input file
input_file=$1

# Check if the input file exists
if [ ! -f "$input_file" ]; then
    echo "Error: File not found: $input_file"
    exit 1
fi

# Output file
output_file="${input_file%.*}_sense.fasta"

#cat "$input_file" | while read L; do  echo $L; read L; echo "$L" | rev | tr "ATGC" "TACG" ; done > "$output_file"

reverse_next=false

#rev and complement all non-header lines below a header containing _RXX_
while read -r L; do
    if [[ $L =~ _R[0-9]+_ ]]; then
        echo "$L""_sense"
        reverse_next=true
    elif [[ "$reverse_next" == true ]]; then
        echo "$L" | rev | tr "ATGC" "TACG"
        reverse_next=false
    else
        echo "$L"
    fi
done < <(grep . "$input_file") > "$output_file"

#grep needed to include also last line; otherwise only lines including a line end are considerer i.e. last line is skipped



echo "Reverse complement saved to: $output_file"
