# SangerGenotypingAnalysis
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24693989.svg)](https://doi.org/10.5281/zenodo.24693989)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

A pipeline to derive variant positions and get corresponding amino acids changes based on fasta sequences and variants detected in Sanger electropherograms.

## Requirements

- BLAST+ (`blastn`)
- GNU awk (`gawk`)
- Standard Unix tools (`bash`, `awk`, `grep`, `rev`, `tr`)

## Workflow

The workflow currently requires manual sequence inspection and cropping before genotyping.

1. **Prepare the input sequences**
   - Inspect the sequencing results and manually crop the sequences as required.
   - Use the suffix `_alt_A30` for alternative alleles and `_wt_T70` for wild-type alleles.
   - Ensure that the input FASTA file contains the expected sequence names.
   - The FASTA file must be linearized (one sequence line per entry) before running `reverseComplement.sh`.

2. **Run the genotyping pipeline**

   Run `geno.sh` with the input FASTA file and an output name:

   ```bash
   ./geno.sh query.fasta output_name
   ```

   The genes processed are defined in `geno.sh` and can be adapted by modifying the gene list in the script.

3. **Determine and enter mutation percentages manually**
   - Review the corresponding Sanger sequencing electropherograms.
   - Determine the mutation percentages from the relative signal intensities of the alternative and wild-type alleles.
   - Manually enter the resulting percentages in the `MutPercentage` column of the generated output files.
   - The pipeline does not calculate mutation percentages automatically.

4. **Review the results**
   - Check the annotated variants and manually entered mutation percentages.
   - Verify that the reported variant positions and annotations correspond to the expected reference sequences.

## Output

The pipeline generates separate output files for coding DNA sequence (CDS) and genomic DNA (gDNA) variant annotations.

The output includes:
- Query and reference sequence identifiers
- Alignment coordinates
- Variant position
- Reference and alternative nucleotides
- Codon and amino acid changes (CDS analysis)
- Genomic/chromosomal coordinates (gDNA analysis)
- `MutPercentage` (entered manually based on Sanger electropherogram signal intensities)

## Notes and limitations

- **Manual sequence preparation:** Input sequences must be inspected and cropped manually before analysis.
- **Manual mutation percentage determination:** Mutation percentages are not calculated by the pipeline. They must be determined from Sanger electropherogram signal intensities and entered manually in the output files.
- **Alignment restrictions:** The pipeline currently assumes gap-free BLAST alignments in the forward orientation. Alignments containing gaps or reverse-oriented alignments are not supported and may result in incorrect variant coordinates.
- **Ambiguous nucleotide codes:** Reverse complementation supports standard IUPAC nucleotide codes, including ambiguous bases. However, the variant analysis itself is based on direct character comparisons and does not interpret ambiguous nucleotide codes as specific nucleotide variants.
- **Reference sequence requirements:** The reference files and coordinate tables must correspond to the genes and genomic regions being analyzed.
- **Genomic reference sequences:** Ensure that the reference sequences cover the target region and the genomic positions required for coordinate annotation. The reference sequences and coordinate tables must correspond to one another. The currently provided reference sequences include approximately 2,000 bp upstream and 5,000 bp downstream of the target region.
- **Coordinate information:** The `geno_loci.tsv` file needs to be updated when applying the pipeline to new genomic regions or reference sequences.
- **Gene-specific reference files:** The pipeline uses gene-specific reference sequences and coordinate information stored in the `seqs/` directory.
