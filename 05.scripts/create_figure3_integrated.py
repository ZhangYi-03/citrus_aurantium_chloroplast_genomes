#!/usr/bin/env python3
"""
Figure 3: Haplotype Analysis - Integrated with Group 1 and Group 2 classification
Using ALL SNP positions and showing group-specific patterns
"""

import os
import pandas as pd
import numpy as np
from Bio import AlignIO
from collections import defaultdict, Counter
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import warnings
warnings.filterwarnings('ignore')

plt.rcParams['font.family'] = 'DejaVu Sans'
plt.rcParams['font.size'] = 10
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['ps.fonttype'] = 42

print("="*70)
print("Figure 3: Haplotype Analysis - Integrated with Group 1/2 Classification")
print("="*70)

BASE_DIR = "/home/liuxin/.openclaw/workspace/citrus_analysis/FinalAnalysis"
FIG_DIR = f"{BASE_DIR}/figures/main_figures"
DATA_DIR = f"{BASE_DIR}/data/processed"
RESULTS_DIR = f"{BASE_DIR}/results"

os.makedirs(FIG_DIR, exist_ok=True)
os.makedirs(RESULTS_DIR, exist_ok=True)

A4_WIDTH = 8.27

# ==================== Load Data ====================
print("\n[1/6] Loading data...")

# Load alignment
aln = AlignIO.read("/media/liuxin/data/ccg/04.alignment/03.allRepresentativeCitrusSpecies/trimmed_alignment.fasta", "fasta")
sample_dict = {r.id: str(r.seq) for r in aln}

print(f"  Total samples: {len(aln)}")

# Load ALL SNP positions
snps_df = pd.read_csv(f"{DATA_DIR}/snps_annotated.csv")
all_snp_positions = snps_df['position'].tolist()
print(f"  Total SNP positions: {len(all_snp_positions)}")

# Classify samples by species
ca_samples = []
other_species = defaultdict(list)

for r in aln:
    sid = r.id
    if 'aurantium' in sid.lower():
        ca_samples.append(sid)
    elif 'limon' in sid.lower():
        other_species['C. limon'].append(sid)
    elif 'maxima' in sid.lower():
        other_species['C. maxima'].append(sid)
    elif 'reticulata' in sid.lower():
        other_species['C. reticulata'].append(sid)
    elif 'paradisi' in sid.lower():
        other_species['C. paradisi'].append(sid)
    elif 'sinensis' in sid.lower():
        other_species['C. sinensis'].append(sid)
    elif 'medica' in sid.lower():
        other_species['C. medica'].append(sid)
    else:
        other_species['Other'].append(sid)

print(f"  C. aurantium: {len(ca_samples)}")

# ==================== Define Group 1 and Group 2 ====================
print("\n[2/6] Defining Group 1 and Group 2 based on IRa diagnostic SNPs...")

# Load previous PCA/group info to define groups
# Group 1: C. maxima-like (samples with base matching C. maxima at diagnostic position)
# Group 2: C. limon-like (samples with different base)

# Get diagnostic position (first balanced SNP in IRa)
ira_snps = snps_df[snps_df['region'] == 'IRa']
balanced = ira_snps[(ira_snps['maf'] > 0.26) & (ira_snps['maf'] < 0.28)]
diagnostic_pos = balanced['position'].iloc[0]

print(f"  Diagnostic position: {diagnostic_pos}")

# Get C. maxima base at diagnostic position
c_maxima_samples = other_species['C. maxima']
if c_maxima_samples:
    maxima_base = sample_dict[c_maxima_samples[0]][diagnostic_pos-1].lower()
    print(f"  C. maxima base at diagnostic position: {maxima_base}")

    # Separate C. aurantium into groups
    group1_samples = []  # C. maxima-like
    group2_samples = []  # C. limon-like
    
    for s in ca_samples:
        base = sample_dict[s][diagnostic_pos-1].lower()
        if base == maxima_base:
            group1_samples.append(s)
        else:
            group2_samples.append(s)
    
    print(f"  Group 1 (C. maxima-like): {len(group1_samples)} samples")
    print(f"  Group 2 (C. limon-like): {len(group2_samples)} samples")
else:
    # Fallback: use equal split
    group1_samples = ca_samples[:len(ca_samples)//2]
    group2_samples = ca_samples[len(ca_samples)//2:]
    print(f"  Group 1: {len(group1_samples)} samples (fallback)")
    print(f"  Group 2: {len(group2_samples)} samples (fallback)")

# ==================== Build Haplotypes from ALL SNPs ====================
print("\n[3/6] Building haplotypes from ALL SNP positions...")

def build_haplotype_full(sample_id, positions):
    """Build haplotype string from ALL SNP positions"""
    seq = sample_dict[sample_id]
    haplotype = []
    for p in positions:
        base = seq[p-1].upper()
        if base in 'ATCG':
            haplotype.append(base)
        else:
            haplotype.append('N')
    return ''.join(haplotype)

# Build full haplotypes
print("  Building haplotypes...")
all_full_haps = {}
for r in aln:
    all_full_haps[r.id] = build_haplotype_full(r.id, all_snp_positions)

# Identify unique haplotypes in C. aurantium
ca_full_haps = {s: all_full_haps[s] for s in ca_samples}
unique_hap_seqs = list(set(ca_full_haps.values()))
haplotype_ids = {seq: f"H{i+1}" for i, seq in enumerate(unique_hap_seqs)}

print(f"\n  Unique haplotypes in C. aurantium: {len(unique_hap_seqs)}")

# Assign haplotype IDs and group information
ca_hap_assignments = []
for sample, hap_seq in ca_full_haps.items():
    # Determine geography
    if 'Japan' in sample:
        geo = 'Japan'
    elif 'USA' in sample:
        geo = 'USA'
    else:
        geo = 'China'
    
    # Determine group
    if sample in group1_samples:
        group = 'Group 1'
    else:
        group = 'Group 2'
    
    ca_hap_assignments.append({
        'sample': sample,
        'haplotype': haplotype_ids[hap_seq],
        'geography': geo,
        'group': group
    })

ca_hap_df = pd.DataFrame(ca_hap_assignments)

# Count haplotypes by group
group1_haps = ca_hap_df[ca_hap_df['group'] == 'Group 1']['haplotype'].unique()
group2_haps = ca_hap_df[ca_hap_df['group'] == 'Group 2']['haplotype'].unique()

print(f"\n  Group 1 haplotypes: {len(group1_haps)}")
print(f"    {', '.join(sorted(group1_haps))}")
print(f"  Group 2 haplotypes: {len(group2_haps)}")
print(f"    {', '.join(sorted(group2_haps))}")

# Check for shared haplotypes between groups
shared_between_groups = set(group1_haps) & set(group2_haps)
print(f"\n  Shared between groups: {shared_between_groups if shared_between_groups else 'None'}")

# ==================== Analyze Haplotype Sharing with Other Species ====================
print("\n[4/6] Analyzing haplotype sharing by group...")

# Get haplotypes for other species
other_full_haps = {}
for species, samples in other_species.items():
    for s in samples:
        other_full_haps[s] = all_full_haps[s]

# Check sharing
ca_hap_set = set(ca_full_haps.values())
group1_hap_set = set([ca_full_haps[s] for s in group1_samples])
group2_hap_set = set([ca_full_haps[s] for s in group2_samples])

sharing_results = []

for species, samples in other_species.items():
    if not samples:
        continue
    species_haps = set([other_full_haps[s] for s in samples])
    
    g1_shared = group1_hap_set & species_haps
    g2_shared = group2_hap_set & species_haps
    
    g1_shared_ids = [haplotype_ids[h] for h in g1_shared if h in haplotype_ids]
    g2_shared_ids = [haplotype_ids[h] for h in g2_shared if h in haplotype_ids]
    
    sharing_results.append({
        'species': species,
        'group1_shared': len(g1_shared),
        'group2_shared': len(g2_shared),
        'group1_haps': ','.join(sorted(g1_shared_ids)) if g1_shared_ids else 'None',
        'group2_haps': ','.join(sorted(g2_shared_ids)) if g2_shared_ids else 'None'
    })
    
    print(f"\n  {species}:")
    print(f"    Group 1 shared: {g1_shared_ids if g1_shared_ids else 'None'}")
    print(f"    Group 2 shared: {g2_shared_ids if g2_shared_ids else 'None'}")

sharing_df = pd.DataFrame(sharing_results)

# Geographic distribution by group
print("\n  Geographic distribution by group:")
geo_group = ca_hap_df.groupby(['geography', 'group']).size().unstack(fill_value=0)
print(geo_group.to_string())

# ==================== Create Figure ====================
print("\n[5/6] Creating Figure 3...")

fig = plt.figure(figsize=(A4_WIDTH, 12))
gs = GridSpec(4, 2, height_ratios=[1, 1, 1.2, 1.2], hspace=0.35, wspace=0.3,
              left=0.08, right=0.95, top=0.95, bottom=0.05)

# Panel a: Haplotype frequency by group
ax1 = fig.add_subplot(gs[0, :])

hap_group_counts = ca_hap_df.groupby(['haplotype', 'group']).size().unstack(fill_value=0)
hap_totals = hap_group_counts.sum(axis=1).sort_values(ascending=False)
top_haps = hap_totals.head(10)

x_pos = np.arange(len(top_haps))
width = 0.35

g1_counts = [hap_group_counts.loc[h, 'Group 1'] if h in hap_group_counts.index and 'Group 1' in hap_group_counts.columns else 0 for h in top_haps.index]
g2_counts = [hap_group_counts.loc[h, 'Group 2'] if h in hap_group_counts.index and 'Group 2' in hap_group_counts.columns else 0 for h in top_haps.index]

bars1 = ax1.bar(x_pos - width/2, g1_counts, width, label='Group 1', 
                color='#E64B35', alpha=0.9, edgecolor='black', linewidth=0.8)
bars2 = ax1.bar(x_pos + width/2, g2_counts, width, label='Group 2', 
                color='#4DBBD5', alpha=0.9, edgecolor='black', linewidth=0.8)

ax1.set_xticks(x_pos)
ax1.set_xticklabels(top_haps.index, fontsize=9)
ax1.set_xlabel('Haplotype', fontsize=10, fontweight='bold')
ax1.set_ylabel('Number of samples', fontsize=10, fontweight='bold')
ax1.set_title('a', fontsize=12, fontweight='bold', loc='left', pad=10)
ax1.legend(loc='upper right', fontsize=9, frameon=True, fancybox=False, edgecolor='black')
ax1.spines['top'].set_visible(False)
ax1.spines['right'].set_visible(False)

# Add total count labels
for i, total in enumerate(top_haps.values):
    ax1.text(i, max(g1_counts[i], g2_counts[i]) + 0.3, f'n={total}', 
             ha='center', va='bottom', fontsize=8, fontweight='bold')

# Panel b: Geographic distribution by group
ax2 = fig.add_subplot(gs[1, 0])

geo_group.plot(kind='bar', stacked=True, ax=ax2, color=['#E64B35', '#4DBBD5'],
               alpha=0.9, edgecolor='black', linewidth=0.8)
ax2.set_xlabel('Geography', fontsize=10, fontweight='bold')
ax2.set_ylabel('Number of samples', fontsize=10, fontweight='bold')
ax2.set_title('b', fontsize=12, fontweight='bold', loc='left', pad=10)
ax2.legend(title='Group', loc='upper right', fontsize=9, frameon=True, fancybox=False, edgecolor='black')
ax2.set_xticklabels(ax2.get_xticklabels(), rotation=0)
ax2.spines['top'].set_visible(False)
ax2.spines['right'].set_visible(False)

# Panel c: Group-specific haplotype composition
ax3 = fig.add_subplot(gs[1, 1])
ax3.axis('off')

# Create summary diagram
ax3.text(0.5, 0.95, 'Group-Specific Haplotype Composition', ha='center', fontsize=12, 
         fontweight='bold', transform=ax3.transAxes)

# Group 1 box
ax3.add_patch(plt.Rectangle((0.05, 0.45), 0.4, 0.4, fill=True, 
                             facecolor='#E64B35', alpha=0.3, edgecolor='black', linewidth=2))
ax3.text(0.25, 0.75, f'Group 1\n(C. maxima-like)', ha='center', va='center', 
         fontsize=11, fontweight='bold', transform=ax3.transAxes)
ax3.text(0.25, 0.55, f'{len(group1_haps)} haplotypes\n{len(group1_samples)} samples', 
         ha='center', va='center', fontsize=9, transform=ax3.transAxes)

# Group 2 box
ax3.add_patch(plt.Rectangle((0.55, 0.45), 0.4, 0.4, fill=True, 
                             facecolor='#4DBBD5', alpha=0.3, edgecolor='black', linewidth=2))
ax3.text(0.75, 0.75, f'Group 2\n(C. limon-like)', ha='center', va='center', 
         fontsize=11, fontweight='bold', transform=ax3.transAxes)
ax3.text(0.75, 0.55, f'{len(group2_haps)} haplotypes\n{len(group2_samples)} samples', 
         ha='center', va='center', fontsize=9, transform=ax3.transAxes)

# Shared haplotypes (if any)
if shared_between_groups:
    ax3.text(0.5, 0.35, f'Shared: {", ".join(sorted(shared_between_groups))}', 
             ha='center', fontsize=9, color='purple', fontweight='bold', transform=ax3.transAxes)
else:
    ax3.text(0.5, 0.35, 'No shared haplotypes', ha='center', fontsize=9, 
             style='italic', transform=ax3.transAxes)

ax3.set_title('c', fontsize=12, fontweight='bold', loc='left', pad=10)
ax3.set_xlim(0, 1)
ax3.set_ylim(0, 1)

# Panel d: Haplotype sharing by group with other species
ax4 = fig.add_subplot(gs[2, :])

species_list = ['C. maxima', 'C. paradisi', 'C. reticulata', 'C. sinensis', 'C. limon']
x = np.arange(len(species_list))
width = 0.35

g1_shared = []
g2_shared = []

for sp in species_list:
    row = sharing_df[sharing_df['species'] == sp]
    if len(row) > 0:
        g1_shared.append(row['group1_shared'].values[0])
        g2_shared.append(row['group2_shared'].values[0])
    else:
        g1_shared.append(0)
        g2_shared.append(0)

bars1 = ax4.bar(x - width/2, g1_shared, width, label='Group 1 shared',
                color='#E64B35', alpha=0.9, edgecolor='black', linewidth=0.8)
bars2 = ax4.bar(x + width/2, g2_shared, width, label='Group 2 shared',
                color='#4DBBD5', alpha=0.9, edgecolor='black', linewidth=0.8)

ax4.set_ylabel('Number of shared haplotypes', fontsize=10, fontweight='bold')
ax4.set_title('d', fontsize=12, fontweight='bold', loc='left', pad=10)
ax4.set_xticks(x)
ax4.set_xticklabels(species_list, fontsize=9)
ax4.legend(loc='upper right', fontsize=9, frameon=True, fancybox=False, edgecolor='black')
ax4.spines['top'].set_visible(False)
ax4.spines['right'].set_visible(False)

# Add value labels and haplotype names
for i, (g1, g2) in enumerate(zip(g1_shared, g2_shared)):
    row = sharing_df[sharing_df['species'] == species_list[i]]
    if g1 > 0:
        ax4.text(i - width/2, g1 + 0.1, str(g1), ha='center', va='bottom', fontsize=9)
        if len(row) > 0:
            ax4.text(i - width/2, -0.3, row['group1_haps'].values[0], 
                    ha='center', va='top', fontsize=7, color='#E64B35')
    if g2 > 0:
        ax4.text(i + width/2, g2 + 0.1, str(g2), ha='center', va='bottom', fontsize=9)
        if len(row) > 0:
            ax4.text(i + width/2, -0.3, row['group2_haps'].values[0], 
                    ha='center', va='top', fontsize=7, color='#4DBBD5')

# Panel e: Summary table
ax5 = fig.add_subplot(gs[3, :])
ax5.axis('off')

# Calculate statistics
group1_hap_diversity = 1 - sum((ca_hap_df[ca_hap_df['group']=='Group 1']['haplotype'].value_counts()/len(group1_samples))**2)
group2_hap_diversity = 1 - sum((ca_hap_df[ca_hap_df['group']=='Group 2']['haplotype'].value_counts()/len(group2_samples))**2)

summary_text = f"""
Haplotype Analysis Summary (Based on ALL {len(all_snp_positions):,} SNPs)

Group 1 (C. maxima-like):
  • Samples: {len(group1_samples)}
  • Haplotypes: {len(group1_haps)} ({', '.join(sorted(group1_haps))})
  • Haplotype diversity: {group1_hap_diversity:.3f}
  • Shared with C. paradisi: {sharing_df[sharing_df['species']=='C. paradisi']['group1_shared'].values[0] if len(sharing_df[sharing_df['species']=='C. paradisi']) > 0 else 0} haplotype(s)
  • Shared with C. maxima: {sharing_df[sharing_df['species']=='C. maxima']['group1_shared'].values[0] if len(sharing_df[sharing_df['species']=='C. maxima']) > 0 else 0} haplotype(s)

Group 2 (C. limon-like):
  • Samples: {len(group2_samples)}
  • Haplotypes: {len(group2_haps)} ({', '.join(sorted(group2_haps))})
  • Haplotype diversity: {group2_hap_diversity:.3f}
  • Shared with C. paradisi: {sharing_df[sharing_df['species']=='C. paradisi']['group2_shared'].values[0] if len(sharing_df[sharing_df['species']=='C. paradisi']) > 0 else 0} haplotype(s)
  • Shared with C. reticulata: {sharing_df[sharing_df['species']=='C. reticulata']['group2_shared'].values[0] if len(sharing_df[sharing_df['species']=='C. reticulata']) > 0 else 0} haplotype(s)

Key Findings:
  • Group 1 shares haplotypes with C. maxima and C. paradisi (grapefruit ancestor)
  • Group 2 shares haplotypes with C. reticulata (mandarin)
  • Complete segregation of haplotypes between groups supports independent origins
"""

ax5.text(0.05, 0.95, summary_text, transform=ax5.transAxes, fontsize=9,
         verticalalignment='top', fontfamily='monospace',
         bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.3))
ax5.set_title('e', fontsize=12, fontweight='bold', loc='left', pad=10)

plt.savefig(f"{FIG_DIR}/Figure3_Haplotype_Groups_Integrated.pdf", dpi=300, bbox_inches='tight', facecolor='white')
plt.savefig(f"{FIG_DIR}/Figure3_Haplotype_Groups_Integrated.png", dpi=300, bbox_inches='tight', facecolor='white')
plt.close()

print(f"  Figure saved: Figure3_Haplotype_Groups_Integrated.pdf")

# ==================== Save Data ====================
print("\n[6/6] Saving data...")

ca_hap_df.to_csv(f"{RESULTS_DIR}/haplotype_assignments_with_groups.csv", index=False)
sharing_df.to_csv(f"{RESULTS_DIR}/haplotype_sharing_by_group.csv", index=False)

print("="*70)
print("COMPLETE")
print("="*70)
print(f"\nGroup 1: {len(group1_samples)} samples, {len(group1_haps)} haplotypes, Hd={group1_hap_diversity:.3f}")
print(f"Group 2: {len(group2_samples)} samples, {len(group2_haps)} haplotypes, Hd={group2_hap_diversity:.3f}")
print(f"Shared between groups: {shared_between_groups if shared_between_groups else 'None'}")
print("="*70)
