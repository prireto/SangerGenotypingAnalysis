#!/bin/bash

#linearize FASTA file

# Check if the required arguments are provided (if cmd line input !=3 print error message and abort)
if [ "$#" -ne 1 ]; then
    echo "Usage: $0 input.fasta"
    exit 1
fi


# input file
input_file=$1


# Check if the file exists
if [ ! -f "$input_file" ]; then
    echo "Error: File not found: $input_file"
    exit 1
fi

# create output file
output_file="${input_file%.*}_lin.fasta"


awk '/^>/ {printf("\n%s\n",$0);next; } { printf("%s",$0);} END {printf("\n");}' "$input_file" > "$output_file"

echo "Linearization complete. Output saved to $output_file"
