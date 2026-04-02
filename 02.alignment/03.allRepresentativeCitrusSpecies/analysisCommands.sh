cat ../../02.assembly/all_assembly_files/*_complete.fasta ../01.Citrus_aurantium_only/available_complete_chloroplast_genomes/*.fasta citrusChloroplastGenomes/*.fasta >allRepresentativeCitrusAndCA.fasta
mafft --auto allRepresentativeCitrusAndCA.fasta > aligned_genomes.fasta
trimal -in aligned_genomes.fasta -out trimmed_alignment.fasta -automated1
iqtree -s trimmed_alignment.fasta -m GTR+G -bb 100000 -nt AUTO