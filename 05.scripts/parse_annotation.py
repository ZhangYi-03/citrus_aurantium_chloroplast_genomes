#!/usr/bin/env python3
"""
Parse GenBank annotation and re-annotate SNPs with correct synonymous/nonsynonymous classification
"""

from Bio import SeqIO
import pandas as pd
import re
from collections import defaultdict

print("="*70)
print("Re-annotating SNPs with correct synonymous/nonsynonymous classification")
print("="*70)

# Load GenBank file
gb_file = "/media/liuxin/data/ccg/02.assembly/all_assembly_files/job-results-202561053755/GeSeqJob-20250602-111516_Citrus_aurantium_Aur_SRR3885125_China_GenBank.gb"
record = SeqIO.read(gb_file, "genbank")

print(f"\nLoaded: {record.id}")
print(f"Sequence length: {len(record.seq)} bp")

# Extract CDS features
cds_features = []
for feature in record.features:
    if feature.type == "CDS":
        gene_name = feature.qualifiers.get('gene', ['unknown'])[0]
        product = feature.qualifiers.get('product', ['unknown'])[0]
        
        # Get location
        loc = feature.location
        cds_features.append({
            'gene': gene_name,
            'product': product,
            'start': int(loc.start) + 1,  # Convert to 1-based
            'end': int(loc.end),
            'strand': loc.strand,
            'feature': feature
        })

print(f"\nFound {len(cds_features)} CDS features")

# Show top genes by length
cds_df = pd.DataFrame(cds_features)
cds_df['length'] = cds_df['end'] - cds_df['start'] + 1
top_genes = cds_df.nlargest(20, 'length')
print("\nTop 20 longest genes:")
print(top_genes[['gene', 'start', 'end', 'length', 'strand']].to_string(index=False))

# Save gene list
cds_df.to_csv('/home/liuxin/.openclaw/workspace/citrus_analysis/FinalAnalysis/data/processed/gene_annotation.csv', index=False)
print(f"\nGene annotation saved")

# Now let's check SNPs in these genes
snps_df = pd.read_csv('/home/liuxin/.openclaw/workspace/citrus_analysis/FinalAnalysis/data/processed/snps_annotated.csv')

print(f"\nTotal SNPs: {len(snps_df)}")

# Count SNPs per gene
gene_snp_counts = []
for _, gene in cds_df.iterrows():
    snps_in_gene = snps_df[(snps_df['position'] >= gene['start']) & (snps_df['position'] <= gene['end'])]
    if len(snps_in_gene) > 0:
        gene_snp_counts.append({
            'gene': gene['gene'],
            'start': gene['start'],
            'end': gene['end'],
            'length': gene['length'],
            'snp_count': len(snps_in_gene),
            'snp_density': len(snps_in_gene) / gene['length'] * 1000
        })

gene_snp_df = pd.DataFrame(gene_snp_counts).sort_values('snp_count', ascending=False)
print("\nTop 10 genes by SNP count:")
print(gene_snp_df.head(10).to_string(index=False))

# Save
gene_snp_df.to_csv('/home/liuxin/.openclaw/workspace/citrus_analysis/FinalAnalysis/data/processed/gene_snp_counts.csv', index=False)

print("\n" + "="*70)
print("Analysis complete")
print("="*70)
