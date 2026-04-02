mafft --auto allRepresentativeCitrusAndCA.fasta > aligned_genomes.fasta
trimal -in aligned_genomes.fasta -out trimmed_alignment.fasta -automated1
