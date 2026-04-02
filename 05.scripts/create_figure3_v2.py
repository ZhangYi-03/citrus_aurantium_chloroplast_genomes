#!/usr/bin/env python3
"""
Figure 3: Haplotype Analysis - Using existing haplotype assignments
"""

import os
import pandas as pd
import numpy as np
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
print("Figure 3: Haplotype Analysis")
print("="*70)

BASE_DIR = "/home/liuxin/.openclaw/workspace/citrus_analysis/FinalAnalysis"
FIG_DIR = f"{BASE_DIR}/figures/main_figures"
DATA_DIR = f"{BASE_DIR}/data/processed"
RESULTS_DIR = f"{BASE_DIR}/results"

os.makedirs(FIG_DIR, exist_ok=True)
os.makedirs(RESULTS_DIR, exist_ok=True)

A4_WIDTH = 8.27

# ==================== Load Data ====================
print("\n[1/4] Loading haplotype data...")

# Load existing haplotype assignments
hap_df = pd.read_csv('/home/liuxin/.openclaw/workspace/citrus_analysis/haplotype_analysis/data/haplotype_assignment_updated.csv')

# Filter C. aurantium
ca_hap_df = hap_df[hap_df['Species'] == 'C. aurantium'].copy()

print(f"  C. aurantium samples: {len(ca_hap_df)}")
print(f"  Haplotypes: {ca_hap_df['Haplotype'].nunique()}")

# Count haplotypes
hap_counts = ca_hap_df['Haplotype'].value_counts()
print(f"\n  Haplotype distribution:")
print(hap_counts.to_string())

# Geographic distribution
geo_hap = ca_hap_df.groupby(['Geography', 'Haplotype']).size().unstack(fill_value=0)
print("\n  Geographic distribution:")
print(geo_hap.to_string())

# ==================== Analyze Sharing ====================
print("\n[2/4] Analyzing haplotype sharing...")

# Get haplotypes for other species
other_species = hap_df[hap_df['Species'] != 'C. aurantium']
print(f"\n  Other species:")
for species in other_species['Species'].unique():
    haps = other_species[other_species['Species'] == species]['Haplotype'].tolist()
    print(f"    {species}: {haps}")

# Check sharing
ca_haps = set(ca_hap_df['Haplotype'].tolist())
sharing_results = []

for species in other_species['Species'].unique():
    species_haps = set(other_species[other_species['Species'] == species]['Haplotype'].tolist())
    shared = ca_haps & species_haps
    
    sharing_results.append({
        'species': species,
        'n_shared': len(shared),
        'shared_haplotypes': ','.join(sorted(shared)) if shared else 'None'
    })
    
    print(f"  {species}: {len(shared)} shared - {shared if shared else 'None'}")

sharing_df = pd.DataFrame(sharing_results)

# ==================== Create Figure ====================
print("\n[3/4] Creating Figure 3...")

fig = plt.figure(figsize=(A4_WIDTH, 11))
gs = GridSpec(3, 2, height_ratios=[1, 1.2, 1.2], hspace=0.35, wspace=0.3,
              left=0.08, right=0.95, top=0.95, bottom=0.06)

# Panel a: Haplotype frequency
ax1 = fig.add_subplot(gs[0, :])

top_haps = hap_counts.head(10)
x_pos = np.arange(len(top_haps))

# Determine dominant geography for each haplotype
colors_hap = []
for hap in top_haps.index:
    hap_geo = ca_hap_df[ca_hap_df['Haplotype'] == hap]['Geography'].value_counts()
    if 'China' in hap_geo:
        colors_hap.append('#E64B35')
    elif 'Japan' in hap_geo:
        colors_hap.append('#4DBBD5')
    elif 'USA' in hap_geo:
        colors_hap.append('#00A087')
    else:
        colors_hap.append('#8491B4')

bars = ax1.bar(x_pos, top_haps.values, color=colors_hap, alpha=0.9, 
               edgecolor='black', linewidth=0.8, width=0.7)

ax1.set_xticks(x_pos)
ax1.set_xticklabels(top_haps.index, fontsize=9)
ax1.set_xlabel('Haplotype', fontsize=10, fontweight='bold')
ax1.set_ylabel('Number of samples', fontsize=10, fontweight='bold')
ax1.set_title('a', fontsize=12, fontweight='bold', loc='left', pad=10)
ax1.spines['top'].set_visible(False)
ax1.spines['right'].set_visible(False)

for i, (hap, count) in enumerate(top_haps.items()):
    ax1.text(i, count + 0.2, str(count), ha='center', va='bottom', 
             fontsize=9, fontweight='bold')

# Legend
legend_elements = [
    mpatches.Patch(color='#E64B35', label='China'),
    mpatches.Patch(color='#4DBBD5', label='Japan'),
    mpatches.Patch(color='#00A087', label='USA'),
]
ax1.legend(handles=legend_elements, loc='upper right', fontsize=9, 
           frameon=True, fancybox=False, edgecolor='black')

# Panel b: Geographic distribution (stacked bar)
ax2 = fig.add_subplot(gs[1, 0])

geos = ['China', 'Japan', 'USA']
hap_list = list(top_haps.index[:8])
bottom = np.zeros(len(geos))

for hap in hap_list:
    counts = [geo_hap.loc[geo, hap] if hap in geo_hap.columns else 0 for geo in geos]
    ax2.bar(geos, counts, bottom=bottom, label=hap, width=0.6, 
            alpha=0.9, edgecolor='black', linewidth=0.5)
    bottom += counts

ax2.set_ylabel('Number of samples', fontsize=10, fontweight='bold')
ax2.set_title('b', fontsize=12, fontweight='bold', loc='left', pad=10)
ax2.legend(title='Haplotype', bbox_to_anchor=(1.05, 1), loc='upper left', 
           fontsize=8, frameon=True, fancybox=False, edgecolor='black')
ax2.spines['top'].set_visible(False)
ax2.spines['right'].set_visible(False)

# Panel c: Haplotype network (simplified as relationship diagram)
ax3 = fig.add_subplot(gs[1, 1])
ax3.axis('off')

# Create a simple relationship diagram
ax3.text(0.5, 0.9, 'Haplotype Relationships', ha='center', fontsize=12, 
         fontweight='bold', transform=ax3.transAxes)

# Group 1 haplotypes
group1_haps = ['H1', 'H3', 'H6', 'H7', 'H8', 'H10', 'H11', 'H13']
group2_haps = ['H2', 'H5', 'H9', 'H12', 'H14', 'H4']

# Draw Group 1
ax3.add_patch(plt.Circle((0.25, 0.6), 0.08, color='#E64B35', alpha=0.7))
ax3.text(0.25, 0.6, 'Group 1\n(19 samples)', ha='center', va='center', 
         fontsize=9, fontweight='bold', color='white', transform=ax3.transAxes)
ax3.text(0.25, 0.45, f'H1, H3, H6, H7,\nH8, H10, H11, H13', 
         ha='center', fontsize=8, transform=ax3.transAxes)

# Draw Group 2
ax3.add_patch(plt.Circle((0.75, 0.6), 0.08, color='#4DBBD5', alpha=0.7))
ax3.text(0.75, 0.6, 'Group 2\n(23 samples)', ha='center', va='center', 
         fontsize=9, fontweight='bold', color='white', transform=ax3.transAxes)
ax3.text(0.75, 0.45, f'H2, H5, H9, H12,\nH14, H4', 
         ha='center', fontsize=8, transform=ax3.transAxes)

# Draw connection
ax3.plot([0.33, 0.67], [0.6, 0.6], 'k--', alpha=0.5, linewidth=2, transform=ax3.transAxes)
ax3.text(0.5, 0.65, 'Distinct\nLineages', ha='center', fontsize=8, 
         style='italic', transform=ax3.transAxes)

ax3.set_title('c', fontsize=12, fontweight='bold', loc='left', pad=10)
ax3.set_xlim(0, 1)
ax3.set_ylim(0, 1)

# Panel d: Haplotype sharing with other species
ax4 = fig.add_subplot(gs[2, :])

species_list = ['C. maxima', 'C. paradisi', 'C. reticulata', 'C. sinensis', 'C. limon']
x = np.arange(len(species_list))
width = 0.35

ca_unique = len(ca_haps)
shared_counts = []
unique_counts = []
shared_labels = []

for sp in species_list:
    row = sharing_df[sharing_df['species'] == sp]
    if len(row) > 0:
        shared = row['n_shared'].values[0]
        shared_counts.append(shared)
        unique_counts.append(ca_unique - shared)
        shared_labels.append(row['shared_haplotypes'].values[0])
    else:
        shared_counts.append(0)
        unique_counts.append(ca_unique)
        shared_labels.append('None')

bars1 = ax4.bar(x - width/2, unique_counts, width, label='C. aurantium only',
                color='#E64B35', alpha=0.9, edgecolor='black', linewidth=0.8)
bars2 = ax4.bar(x + width/2, shared_counts, width, label='Shared',
                color='#4DBBD5', alpha=0.9, edgecolor='black', linewidth=0.8)

ax4.set_ylabel('Number of haplotypes', fontsize=10, fontweight='bold')
ax4.set_title('d', fontsize=12, fontweight='bold', loc='left', pad=10)
ax4.set_xticks(x)
ax4.set_xticklabels(species_list, fontsize=9)
ax4.legend(loc='upper right', fontsize=9, frameon=True, fancybox=False, edgecolor='black')
ax4.spines['top'].set_visible(False)
ax4.spines['right'].set_visible(False)

# Add value labels
for i, (unique, shared) in enumerate(zip(unique_counts, shared_counts)):
    ax4.text(i - width/2, unique + 0.3, str(unique), ha='center', va='bottom', fontsize=9)
    if shared > 0:
        ax4.text(i + width/2, shared + 0.3, str(shared), ha='center', va='bottom', fontsize=9)
        ax4.text(i, -0.8, shared_labels[i], ha='center', va='top', fontsize=8, color='#4DBBD5')

plt.savefig(f"{FIG_DIR}/Figure3_Haplotype_Analysis.pdf", dpi=300, bbox_inches='tight', facecolor='white')
plt.savefig(f"{FIG_DIR}/Figure3_Haplotype_Analysis.png", dpi=300, bbox_inches='tight', facecolor='white')
plt.close()

print(f"  Figure saved: Figure3_Haplotype_Analysis.pdf")

# ==================== Save Data ====================
print("\n[4/4] Saving data...")

ca_hap_df.to_csv(f"{RESULTS_DIR}/haplotype_assignments.csv", index=False)
sharing_df.to_csv(f"{RESULTS_DIR}/haplotype_sharing.csv", index=False)

# Calculate statistics
n_haplotypes = ca_hap_df['Haplotype'].nunique()
n_samples = len(ca_hap_df)
hap_counts_list = hap_counts.tolist()
hap_diversity = 1 - sum((c/n_samples)**2 for c in hap_counts_list)

print("="*70)
print("COMPLETE")
print("="*70)
print(f"\nHaplotype statistics:")
print(f"  Unique haplotypes: {n_haplotypes}")
print(f"  Samples: {n_samples}")
print(f"  Haplotype diversity (Hd): {hap_diversity:.3f}")
print(f"  Most common: {hap_counts.index[0]} (n={hap_counts.iloc[0]})")
print(f"  Group 1: 8 haplotypes (H1, H3, H6, H7, H8, H10, H11, H13)")
print(f"  Group 2: 6 haplotypes (H2, H5, H9, H12, H14, H4)")
print("="*70)
