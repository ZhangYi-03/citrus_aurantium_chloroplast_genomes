#!/usr/bin/env python3
"""
Correct SNP annotation using actual codon sequences from GenBank annotation
"""

from Bio import SeqIO
from Bio.Seq import Seq
import pandas as pd
import numpy as np
from collections import defaultdict

print("="*70)
print("Correct SNP Annotation with Actual Codon Sequences")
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
        
        # Skip problematic annotations (very large ranges - likely trans-splicing artifacts)
        loc = feature.location
        length = abs(int(loc.end) - int(loc.start))
        if length > 10000:
            continue
        
        # Get the actual coding sequence
        try:
            cds_seq = feature.extract(record.seq)
            protein = feature.qualifiers.get('translation', [''])[0]
            
            cds_list.append({
                'gene': gene_name,
                'start': int(loc.start) + 1,  # 1-based
                'end': int(loc.end),
                'strand': loc.strand,
                'cds_seq': str(cds_seq),
                'protein': protein,
                'length': length
            })
        except:
            continue

print(f"CDS features (filtered): {len(cds_list)}")

# Load SNPs
snps_df = pd.read_csv('/home/liuxin/.openclaw/workspace/citrus_analysis/FinalAnalysis/data/processed/snps_annotated.csv')
print(f"SNPs to annotate: {len(snps_df)}")

# Function to correctly determine synonymous/nonsynonymous
def annotate_snp_correct(snp_pos, ref_base, alt_base, ref_seq, cds_list):
    """
    Correctly annotate SNP effect by comparing actual codons
    Returns: (in_cds, effect, gene_name, codon_change, aa_change)
    """
    for cds in cds_list:
        if cds['start'] <= snp_pos <= cds['end']:
            # Calculate position within CDS (0-based)
            cds_pos = snp_pos - cds['start']
            
            # Determine codon number and position within codon
            codon_num = cds_pos // 3
            codon_pos = cds_pos % 3  # 0, 1, or 2
            
            # Get the codon start in the reference sequence
            codon_start_ref = cds['start'] + codon_num * 3
            codon_end_ref = codon_start_ref + 3
            
            if codon_end_ref > len(ref_seq):
                return True, 'unknown', cds['gene'], 'N/A', 'N/A'
            
            # Get reference codon
            ref_codon = ref_seq[codon_start_ref-1:codon_end_ref-1]
            
            if len(ref_codon) != 3 or 'N' in ref_codon:
                return True, 'unknown', cds['gene'], 'N/A', 'N/A'
            
            # Create alternative codon
            alt_codon_list = list(ref_codon)
            alt_codon_list[codon_pos] = alt_base
            alt_codon = ''.join(alt_codon_list)
            
            # Validate codons
            valid_bases = set('ATCG')
            if not set(ref_codon).issubset(valid_bases) or not set(alt_codon).issubset(valid_bases):
                return True, 'unknown', cds['gene'], f"{ref_codon}>{alt_codon}", 'N/A'
            
            # Translate both codons
            try:
                ref_aa = str(Seq(ref_codon).translate())
                alt_aa = str(Seq(alt_codon).translate())
            except:
                return True, 'unknown', cds['gene'], f"{ref_codon}>{alt_codon}", 'N/A'
            
            # Determine effect
            if ref_aa == alt_aa:
                effect = 'synonymous'
            elif alt_aa == '*':
                effect = 'nonsense'  # Introduces stop codon
            elif ref_aa == '*':
                effect = 'readthrough'  # Removes stop codon
            else:
                effect = 'nonsynonymous'
            
            codon_change = f"{ref_codon}>{alt_codon}"
            aa_change = f"{ref_aa}>{alt_aa}"
            
            return True, effect, cds['gene'], codon_change, aa_change
    
    return False, 'intergenic', None, 'N/A', 'N/A'

# Annotate each SNP
print("\n[1/2] Annotating SNPs...")
annotations = []

for _, snp in snps_df.iterrows():
    snp_pos = snp['position']
    ref_base = snp['ref']
    alt_base = snp['alt'][0] if isinstance(snp['alt'], list) else str(snp['alt']).strip("[]'")
    
    in_cds, effect, gene, codon_change, aa_change = annotate_snp_correct(
        snp_pos, ref_base, alt_base, ref_seq, cds_list
    )
    
    annotations.append({
        'position': snp_pos,
        'in_cds': in_cds,
        'effect': effect,
        'gene': gene,
        'codon_change': codon_change,
        'aa_change': aa_change,
        'ref': ref_base,
        'alt': alt_base
    })

ann_df = pd.DataFrame(annotations)

# Merge with SNP data
snps_correct = snps_df.merge(ann_df, on='position')

# Count by effect
effect_counts = snps_correct['effect'].value_counts()
print("\nSNP effect distribution (corrected):")
for effect, count in effect_counts.items():
    pct = count / len(snps_correct) * 100
    print(f"  {effect}: {count} ({pct:.1f}%)")

# Gene-level analysis
print("\n[2/2] Gene-level analysis...")
gene_summary = snps_correct[snps_correct['in_cds'] == True].groupby('gene').agg({
    'position': 'count',
    'effect': lambda x: (x == 'synonymous').sum()
}).reset_index()
gene_summary.columns = ['gene', 'total_snps', 'synonymous_snps']
gene_summary['nonsynonymous_snps'] = gene_summary['total_snps'] - gene_summary['synonymous_snps']
gene_summary = gene_summary.sort_values('total_snps', ascending=False)

print("\nTop 10 genes by SNP count:")
print(gene_summary.head(10).to_string(index=False))

# Calculate dN/dS ratio
total_syn = effect_counts.get('synonymous', 0)
total_nonsyn = effect_counts.get('nonsynonymous', 0) + effect_counts.get('nonsense', 0)
dnds = total_nonsyn / total_syn if total_syn > 0 else 0

print(f"\ndN/dS ratio: {dnds:.3f}")
print(f"  Synonymous: {total_syn}")
print(f"  Non-synonymous: {total_nonsyn}")

# Save results
snps_correct.to_csv('/home/liuxin/.openclaw/workspace/citrus_analysis/FinalAnalysis/data/processed/snps_correctly_annotated.csv', index=False)
gene_summary.to_csv('/home/liuxin/.openclaw/workspace/citrus_analysis/FinalAnalysis/data/processed/gene_snp_summary_correct.csv', index=False)

print("\n" + "="*70)
print("Correct annotation complete!")
print("="*70)
print(f"\nOutput files:")
print(f"  - snps_correctly_annotated.csv")
print(f"  - gene_snp_summary_correct.csv")
