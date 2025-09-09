# SangerGenotypingAnalysis
A pipeline to derive variant positions and get corresponding amino acids changes based on fasta sequences and variants detected in Sanger electropherograms.


needs to be run in 2 steps so far bc of the manual seq cropping:
1) linearise the fasta file (linearizeFasta.sh)
2) manually check which sequences worked, remove all other ones from fasta file
	- then crop seqs so that only the good parts remain,
	- also in case several nt are called in at least one position,
	- create a new seq harbouring all the alternative nts
	- and modify seq name to XX_alt_A30 as well as the WT to XX_wt_T70
	- to keep track of signal intensities
3) run geno.sh providing a) the query fasta file and b) a name for the output file (e.g. geno1)

NOTES:
- for getting correct chr loci, geno_loci.tsv needs to be up to date
- genes seem to ususally have ~2000 bp upstream and ~5000 bp downstream extra. Check NCBI for exact numbers and update sheet when using different genes
- searched for locus beginning seq in RefSeq here and counted difference in chars 
- consider strand specificity here
