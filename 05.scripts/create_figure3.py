#!/usr/bin/env python3
"""
Figure 3: Haplotype Analysis of Citrus aurantium
Panel a: Haplotype frequency and distribution within C. aurantium
Panel b: Haplotype network showing evolutionary relationships
Panel c: Haplotype sharing with other Citrus species
"""

import os
import pandas as pd
import numpy as np
from Bio import AlignIO
from collections import defaultdict, Counter
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import networkx as nx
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
print("\n[1/6] Loading data...")

# Load alignment
aln = AlignIO.read("/media/liuxin/data/ccg/04.alignment/03.allRepresentativeCitrusSpecies/trimmed_alignment.fasta", "fasta")
sample_dict = {r.id: str(r.seq) for r in aln}

print(f"  Total samples: {len(aln)}")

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
for sp, samples in other_species.items():
    print(f"  {sp}: {len(samples)}")

# ==================== Build Haplotypes ====================
print("\n[2/6] Building haplotypes...")

# Load SNP positions for haplotype definition
snps_df = pd.read_csv(f"{DATA_DIR}/snps_annotated.csv")
# Use top 100 variable SNPs for haplotype definition
haplotype_positions = snps_df.nlargest(100, 'maf')['position'].tolist()
print(f"  Using {len(haplotype_positions)} SNP positions")

def build_haplotype(sample_id, positions):
    """Build haplotype string from specified positions"""
    seq = sample_dict[sample_id]
    return ''.join([seq[p-1].upper() if seq[p-1] in 'ATCG' else 'N' for p in positions])

# Build haplotypes for all samples
all_haplotypes = {}
for r in aln:
    all_haplotypes[r.id] = build_haplotype(r.id, haplotype_positions)

# Identify unique haplotypes in C. aurantium
ca_haplotypes = {s: all_haplotypes[s] for s in ca_samples}
unique_hap_seqs = list(set(ca_haplotypes.values()))
haplotype_ids = {seq: f"H{i+1}" for i, seq in enumerate(unique_hap_seqs)}

print(f"  Unique haplotypes in C. aurantium: {len(unique_hap_seqs)}")

# Assign haplotype IDs to samples
ca_hap_assignments = []
for sample, hap_seq in ca_haplotypes.items():
    # Determine geography
    if 'Japan' in sample:
        geo = 'Japan'
    elif 'USA' in sample:
        geo = 'USA'
    else:
        geo = 'China'
    
    ca_hap_assignments.append({
        'sample': sample,
        'haplotype': haplotype_ids[hap_seq],
        'geography': geo
    })

ca_hap_df = pd.DataFrame(ca_hap_assignments)

# Count haplotypes
hap_counts = ca_hap_df['haplotype'].value_counts()
print(f"\n  Haplotype counts:")
for hap, count in hap_counts.head(10).items():
    print(f"    {hap}: {count}")

# ==================== Analyze Haplotype Sharing ====================
print("\n[3/6] Analyzing haplotype sharing...")

# Get haplotypes for other species
other_haplotypes = {}
for species, samples in other_species.items():
    for s in samples:
        other_haplotypes[s] = build_haplotype(s, haplotype_positions)

# Check sharing
ca_hap_set = set(ca_haplotypes.values())
sharing_results = []

for species, samples in other_species.items():
    if not samples:
        continue
    species_haps = set([other_haplotypes[s] for s in samples])
    shared = ca_hap_set & species_haps
    
    shared_ids = [haplotype_ids[h] for h in shared if h in haplotype_ids]
    
    sharing_results.append({
        'species': species,
        'n_shared': len(shared),
        'shared_haplotypes': ','.join(sorted(shared_ids)) if shared_ids else 'None'
    })
    
    print(f"  {species}: {len(shared)} shared haplotypes")
    if shared_ids:
        print(f"    Shared: {shared_ids}")

sharing_df = pd.DataFrame(sharing_results)

# ==================== Geographic Distribution ====================
print("\n[4/6] Analyzing geographic distribution...")

geo_hap = ca_hap_df.groupby(['geography', 'haplotype']).size().unstack(fill_value=0)
print("\n  Geographic distribution:")
print(geo_hap.to_string())

# ==================== Create Figure ====================
print("\n[5/6] Creating Figure 3...")

fig = plt.figure(figsize=(A4_WIDTH, 11))
gs = GridSpec(3, 2, height_ratios=[1, 1.2, 1.2], hspace=0.35, wspace=0.3,
              left=0.08, right=0.95, top=0.95, bottom=0.06)

# Panel a: Haplotype frequency in C. aurantium
ax1 = fig.add_subplot(gs[0, :])

top_haps = hap_counts.head(10)
x_pos = np.arange(len(top_haps))

# Color by geography dominance
colors_hap = []
for hap in top_haps.index:
    hap_geo = ca_hap_df[ca_hap_df['haplotype'] == hap]['geography'].value_counts()
    if 'China' in hap_geo and hap_geo['China'] > 1:
        colors_hap.append('#E64B35')  # Red for China-dominant
    elif 'Japan' in hap_geo:
        colors_hap.append('#4DBBD5')  # Cyan for Japan
    elif 'USA' in hap_geo:
        colors_hap.append('#00A087')  # Teal for USA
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
    ax1.text(i, count + 0.3, str(count), ha='center', va='bottom', 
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
hap_list = list(top_haps.index[:8])  # Top 8 haplotypes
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

# Panel c: Haplotype network
ax3 = fig.add_subplot(gs[1, 1])

# Build simple network based on haplotype similarity
G = nx.Graph()

# Add nodes with sizes proportional to frequency
for hap, count in hap_counts.items():
    G.add_node(hap, count=count, size=np.sqrt(count) * 200 + 100)

# Add edges based on sequence similarity (Hamming distance <= 5)
for i, hap1 in enumerate(unique_hap_seqs):
    for j, hap2 in enumerate(unique_hap_seqs[i+1:], i+1):
        id1 = haplotype_ids[hap1]
        id2 = haplotype_ids[hap2]
        
        # Calculate Hamming distance
        dist = sum(c1 != c2 for c1, c2 in zip(hap1, hap2))
        if dist <= 5:
            G.add_edge(id1, id2, weight=1/(dist+1))

if len(G.nodes()) > 0:
    pos = nx.spring_layout(G, k=1.5, iterations=50, seed=42)
    
    # Draw edges
    nx.draw_networkx_edges(G, pos, ax=ax3, alpha=0.4, edge_color='gray', width=1.5)
    
    # Draw nodes
    node_sizes = [G.nodes[n].get('size', 300) for n in G.nodes()]
    nx.draw_networkx_nodes(G, pos, ax=ax3, node_color='#E64B35', 
                          node_size=node_sizes, alpha=0.9, 
                          edgecolors='black', linewidths=1.5)
    
    # Draw labels
    nx.draw_networkx_labels(G, pos, ax=ax3, font_size=8, font_weight='bold')

ax3.set_title('c', fontsize=12, fontweight='bold', loc='left', pad=10)
ax3.axis('off')

# Panel d: Haplotype sharing with other species
ax4 = fig.add_subplot(gs[2, :])

species_list = ['C. maxima', 'C. paradisi', 'C. reticulata', 'C. sinensis', 'C. limon']
x = np.arange(len(species_list))
width = 0.35

# C. aurantium unique haplotypes
ca_unique = len(ca_hap_set)
shared_counts = []
unique_counts = []

for sp in species_list:
    row = sharing_df[sharing_df['species'] == sp]
    if len(row) > 0:
        shared = row['n_shared'].values[0]
        shared_counts.append(shared)
        unique_counts.append(ca_unique - shared)
    else:
        shared_counts.append(0)
        unique_counts.append(ca_unique)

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
    ax4.text(i - width/2, unique + 0.5, str(unique), ha='center', va='bottom', fontsize=9)
    ax4.text(i + width/2, shared + 0.5, str(shared), ha='center', va='bottom', fontsize=9)
    
    # Add shared haplotype names
    row = sharing_df[sharing_df['species'] == species_list[i]]
    if len(row) > 0 and row['shared_haplotypes'].values[0] != 'None':
        ax4.text(i, -1.5, row['shared_haplotypes'].values[0], 
                ha='center', va='top', fontsize=8, color='#4DBBD5')

plt.savefig(f"{FIG_DIR}/Figure3_Haplotype_Analysis.pdf", dpi=300, bbox_inches='tight', facecolor='white')
plt.savefig(f"{FIG_DIR}/Figure3_Haplotype_Analysis.png", dpi=300, bbox_inches='tight', facecolor='white')
plt.close()

print(f"  Figure saved: Figure3_Haplotype_Analysis.pdf")

# ==================== Save Data ====================
print("\n[6/6] Saving data...")

ca_hap_df.to_csv(f"{RESULTS_DIR}/haplotype_assignments.csv", index=False)
sharing_df.to_csv(f"{RESULTS_DIR}/haplotype_sharing.csv", index=False)

# Calculate statistics
n_haplotypes = len(unique_hap_seqs)
n_samples = len(ca_samples)
hap_diversity = 1 - sum((c/n_samples)**2 for c in hap_counts)

print("="*70)
print("COMPLETE")
print("="*70)
print(f"\nHaplotype statistics:")
print(f"  Unique haplotypes: {n_haplotypes}")
print(f"  Samples: {n_samples}")
print(f"  Haplotype diversity (Hd): {hap_diversity:.3f}")
print(f"  Most common haplotype: {hap_counts.index[0]} (n={hap_counts.iloc[0]})")
print("="*70)
