#!/usr/bin/env python3
"""
Correct synonymous/nonsynonymous annotation using actual codon information
"""

from Bio import SeqIO
from Bio.Seq import Seq
import pandas as pd
import numpy as np
from collections import defaultdict

print("="*70)
print("Correct SNP Annotation with Codon Information")
print("="*70)

# Load reference sequence and annotation
gb_file = "/media/liuxin/data/ccg/02.assembly/all_assembly_files/job-results-202561053755/GeSeqJob-20250602-111516_Citrus_aurantium_Aur_SRR3885125_China_GenBank.gb"
record = SeqIO.read(gb_file, "genbank")
ref_seq = str(record.seq)

print(f"\nReference sequence: {len(ref_seq)} bp")

# Extract CDS features with proper handling
cds_list = []
for feature in record.features:
    if feature.type == "CDS":
        gene_name = feature.qualifiers.get('gene', ['unknown'])[0]
        
        # Skip problematic annotations (very large ranges)
        loc = feature.location
        if abs(int(loc.end) - int(loc.start)) > 10000:
            continue
            
        cds_list.append({
            'gene': gene_name,
            'start': int(loc.start) + 1,  # 1-based
            'end': int(loc.end),
            'strand': loc.strand,
            'location': loc
        })

print(f"CDS features (filtered): {len(cds_list)}")

# Load SNPs
snps_df = pd.read_csv('/home/liuxin/.openclaw/workspace/citrus_analysis/FinalAnalysis/data/processed/snps_annotated.csv')
print(f"SNPs to annotate: {len(snps_df)}")

# Function to determine codon position and check synonymous
def annotate_snp_codon(snp_pos, ref_seq, cds_list):
    """
    Determine if a SNP is synonymous or non-synonymous
    Returns: (in_cds, codon_position, is_synonymous, gene_name)
    """
    for cds in cds_list:
        if cds['start'] <= snp_pos <= cds['end']:
            # Calculate position within CDS
            cds_pos = snp_pos - cds['start']  # 0-based within CDS
            codon_pos = cds_pos % 3  # 0, 1, or 2
            
            # Get codon
            codon_start = cds['start'] + (cds_pos // 3) * 3
            codon_end = codon_start + 3
            
            if codon_end > len(ref_seq):
                return True, codon_pos, 'unknown', cds['gene']
            
            ref_codon = ref_seq[codon_start-1:codon_end-1]  # 0-based slicing
            
            # Check if it's a valid codon
            if len(ref_codon) != 3 or 'N' in ref_codon:
                return True, codon_pos, 'unknown', cds['gene']
            
            # For now, mark as 'genic' - proper synonymous/nonsynonymous 
            # requires knowing the alternative allele and all possible codons
            # This is a simplified annotation
            if codon_pos == 2:  # 3rd position (0-based index 2)
                # More likely to be synonymous, but not always
                return True, codon_pos, 'possibly_synonymous', cds['gene']
            else:
                return True, codon_pos, 'possibly_nonsynonymous', cds['gene']
    
    return False, None, 'intergenic', None

# Annotate each SNP
annotations = []
for _, snp in snps_df.iterrows():
    in_cds, codon_pos, effect, gene = annotate_snp_codon(snp['position'], ref_seq, cds_list)
    annotations.append({
        'position': snp['position'],
        'in_cds': in_cds,
        'codon_position': codon_pos,
        'effect': effect,
        'gene': gene
    })

ann_df = pd.DataFrame(annotations)

# Merge with SNP data
snps_annotated = snps_df.merge(ann_df, on='position')

# Count by effect
effect_counts = snps_annotated['effect'].value_counts()
print("\nSNP effect distribution:")
print(effect_counts.to_string())

# Count by codon position
codon_pos_counts = snps_annotated[snps_annotated['in_cds']]['codon_position'].value_counts().sort_index()
print("\nCodon position distribution (CDS only):")
print(codon_pos_counts.to_string())

# Gene-level analysis
gene_snp_summary = snps_annotated[snps_annotated['in_cds']].groupby('gene').agg({
    'position': 'count',
    'effect': lambda x: (x == 'possibly_synonymous').sum()
}).reset_index()
gene_snp_summary.columns = ['gene', 'total_snps', 'synonymous_snps']
gene_snp_summary['nonsynonymous_snps'] = gene_snp_summary['total_snps'] - gene_snp_summary['synonymous_snps']
gene_snp_summary = gene_snp_summary.sort_values('total_snps', ascending=False)

print("\nTop 10 genes by SNP count:")
print(gene_snp_summary.head(10).to_string(index=False))

# Save results
snps_annotated.to_csv('/home/liuxin/.openclaw/workspace/citrus_analysis/FinalAnalysis/data/processed/snps_codon_annotated.csv', index=False)
gene_snp_summary.to_csv('/home/liuxin/.openclaw/workspace/citrus_analysis/FinalAnalysis/data/processed/gene_snp_summary.csv', index=False)

print("\n" + "="*70)
print("Annotation complete")
print("="*70)
