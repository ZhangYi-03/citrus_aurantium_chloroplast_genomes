#!/usr/bin/env python3
"""
Figure 1: Variant Analysis - With Correct Annotation
"""

import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import warnings
warnings.filterwarnings('ignore')

NATURE_COLORS = {
    'IRa': '#E64B35',
    'IRb': '#4DBBD5', 
    'LSC': '#00A087',
    'SSC': '#3C5488',
    'synonymous': '#91D1C2',
    'nonsynonymous': '#E64B35',
    'nonsense': '#F39B7F',
    'intergenic': '#8491B4',
    'transition': '#3C5488',
    'transversion': '#F39B7F',
}

plt.rcParams['font.family'] = 'DejaVu Sans'
plt.rcParams['font.size'] = 10
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['ps.fonttype'] = 42

print("="*70)
print("Figure 1: Variant Analysis - With Correct Annotation")
print("="*70)

BASE_DIR = "/home/liuxin/.openclaw/workspace/citrus_analysis/FinalAnalysis"
FIG_DIR = f"{BASE_DIR}/figures/main_figures"
DATA_DIR = f"{BASE_DIR}/data/processed"
RESULTS_DIR = f"{BASE_DIR}/results"

os.makedirs(FIG_DIR, exist_ok=True)

A4_WIDTH = 8.27

# Load data
print("\n[1/3] Loading data...")
snps_df = pd.read_csv(f"{DATA_DIR}/snps_annotated.csv")
snps_correct = pd.read_csv(f"{DATA_DIR}/snps_correctly_annotated.csv")
gene_summary = pd.read_csv(f"{DATA_DIR}/gene_snp_summary_correct.csv")

print(f"  SNPs: {len(snps_df)}")
print(f"  Correctly annotated: {len(snps_correct)}")

REGIONS = {
    'IRb': (1, 26074),
    'LSC': (26075, 92322),
    'SSC': (92323, 114878),
    'IRa': (114879, 160049)
}

# Create Figure
print("\n[2/3] Creating Figure 1...")

fig = plt.figure(figsize=(A4_WIDTH, 12))
gs = GridSpec(4, 2, height_ratios=[1, 1, 1, 1.2], hspace=0.35, wspace=0.3,
              left=0.08, right=0.95, top=0.95, bottom=0.08)

# Panel a: Genome-wide distribution
ax1 = fig.add_subplot(gs[0, :])
window_size = 1000
window_starts = range(1, 160049, window_size)
window_counts = []
window_centers = []

for start in window_starts:
    end = start + window_size
    count = len(snps_df[(snps_df['position'] >= start) & (snps_df['position'] < end)])
    window_counts.append(count)
    window_centers.append((start + end) / 2)

ax1.fill_between(window_centers, window_counts, alpha=0.7, color='#8491B4')
ax1.plot(window_centers, window_counts, linewidth=1, color='#3C5488')

region_colors = {'IRb': '#4DBBD5', 'LSC': '#00A087', 'SSC': '#3C5488', 'IRa': '#E64B35'}
for region, (start, end) in REGIONS.items():
    ax1.axvspan(start, end, alpha=0.1, color=region_colors[region])
    ax1.text((start + end) / 2, max(window_counts) * 1.05, region, 
             ha='center', fontsize=9, fontweight='bold', color=region_colors[region])

ax1.set_xlabel('Genome Position (bp)', fontsize=10, fontweight='bold')
ax1.set_ylabel('SNP Count (1 kb windows)', fontsize=10, fontweight='bold')
ax1.set_title('a', fontsize=12, fontweight='bold', loc='left', pad=10)
ax1.set_xlim(0, 160049)
ax1.spines['top'].set_visible(False)
ax1.spines['right'].set_visible(False)

# Panel b: Mutation effects (corrected)
ax2 = fig.add_subplot(gs[1, 0])

effect_counts = snps_correct['effect'].value_counts()
syn = effect_counts.get('synonymous', 0)
nonsyn = effect_counts.get('nonsynonymous', 0)
nonsense = effect_counts.get('nonsense', 0)
readthrough = effect_counts.get('readthrough', 0)
intergenic = effect_counts.get('intergenic', 0)
unknown = effect_counts.get('unknown', 0)

coding_total = syn + nonsyn + nonsense + readthrough
coding_data = [syn, nonsyn, nonsense]
labels = ['Synonymous', 'Non-synonymous', 'Nonsense']
colors_eff = [NATURE_COLORS['synonymous'], NATURE_COLORS['nonsynonymous'], NATURE_COLORS['nonsense']]

wedges, texts, autotexts = ax2.pie(coding_data, labels=labels, autopct='%1.1f%%', 
                                    colors=colors_eff, explode=(0.02, 0.02, 0.02), 
                                    shadow=False, wedgeprops={'edgecolor': 'black', 'linewidth': 1})
ax2.set_title('b', fontsize=12, fontweight='bold', loc='left', pad=10)

summary_text = f'Syn: {syn:,}\nNon-syn: {nonsyn:,}\nNonsense: {nonsense:,}'
ax2.text(0.5, -0.2, summary_text, transform=ax2.transAxes, ha='center', fontsize=8)

# Panel c: Transition/Transversion
ax3 = fig.add_subplot(gs[1, 1])

tv_counts = snps_df['substitution_type'].value_counts()
trans = tv_counts.get('transition', 0)
transv = tv_counts.get('transversion', 0)
titv_ratio = trans / transv if transv > 0 else 0

tv_data = [trans, transv]
colors_tv = [NATURE_COLORS['transition'], NATURE_COLORS['transversion']]
wedges, texts, autotexts = ax3.pie(tv_data, labels=['Transition', 'Transversion'], 
                                    autopct='%1.1f%%', colors=colors_tv,
                                    explode=(0.02, 0.02), shadow=False,
                                    wedgeprops={'edgecolor': 'black', 'linewidth': 1})
ax3.set_title('c', fontsize=12, fontweight='bold', loc='left', pad=10)
ax3.text(0.5, -0.2, f'Ti/Tv: {titv_ratio:.2f}', transform=ax3.transAxes, ha='center', fontsize=9)

# Panel d: MAF distribution
ax4 = fig.add_subplot(gs[2, 0])
ax4.hist(snps_df['maf'], bins=20, color='#8491B4', alpha=0.9, edgecolor='black', linewidth=0.8)
ax4.axvline(snps_df['maf'].mean(), color='red', linestyle='--', linewidth=2, 
            label=f"Mean: {snps_df['maf'].mean():.3f}")
ax4.axvline(snps_df['maf'].median(), color='orange', linestyle='--', linewidth=2,
            label=f"Median: {snps_df['maf'].median():.3f}")
ax4.set_xlabel('Minor Allele Frequency', fontsize=10, fontweight='bold')
ax4.set_ylabel('Number of SNPs', fontsize=10, fontweight='bold')
ax4.set_title('d', fontsize=12, fontweight='bold', loc='left', pad=10)
ax4.legend(loc='upper right', fontsize=8)
ax4.spines['top'].set_visible(False)
ax4.spines['right'].set_visible(False)

# Panel e: Regional distribution
ax5 = fig.add_subplot(gs[2, 1])
region_counts = snps_df['region'].value_counts()
regions_ordered = ['IRa', 'LSC', 'SSC', 'IRb']
counts = [region_counts.get(r, 0) for r in regions_ordered]
colors_bar = [region_colors[r] for r in regions_ordered]

bars = ax5.bar(regions_ordered, counts, color=colors_bar, alpha=0.9, edgecolor='black', linewidth=0.8)
ax5.set_ylabel('Number of SNPs', fontsize=10, fontweight='bold')
ax5.set_title('e', fontsize=12, fontweight='bold', loc='left', pad=10)
ax5.spines['top'].set_visible(False)
ax5.spines['right'].set_visible(False)

for bar, count in zip(bars, counts):
    ax5.text(bar.get_x() + bar.get_width()/2, bar.get_height() + max(counts)*0.02, 
             f'{count:,}\n({count/len(snps_df)*100:.1f}%)', 
             ha='center', va='bottom', fontsize=8, fontweight='bold')

# Panel f: Top 5 genes (now panel g is removed, this is the last panel)
ax6 = fig.add_subplot(gs[3, :])

top5 = gene_summary.head(5)
y_pos = np.arange(len(top5))

bars_syn = ax6.barh(y_pos, top5['synonymous_snps'], color=NATURE_COLORS['synonymous'], 
                    alpha=0.9, edgecolor='black', linewidth=0.8, label='Synonymous')
bars_nonsyn = ax6.barh(y_pos, top5['nonsynonymous_snps'], left=top5['synonymous_snps'],
                       color=NATURE_COLORS['nonsynonymous'], alpha=0.9, 
                       edgecolor='black', linewidth=0.8, label='Non-synonymous')

ax6.set_yticks(y_pos)
ax6.set_yticklabels(top5['gene'], fontsize=10)
ax6.set_xlabel('Number of SNPs', fontsize=10, fontweight='bold')
ax6.set_title('f', fontsize=12, fontweight='bold', loc='left', pad=10)
ax6.legend(loc='lower right', fontsize=9, frameon=True, fancybox=False, edgecolor='black')
ax6.spines['top'].set_visible(False)
ax6.spines['right'].set_visible(False)

for i, (_, row) in enumerate(top5.iterrows()):
    total = row['total_snps']
    syn = row['synonymous_snps']
    nonsyn = row['nonsynonymous_snps']
    ax6.text(total + max(top5['total_snps'])*0.02, i, 
             f'Total: {total}\nSyn: {syn} ({syn/total*100:.1f}%)\nNon-syn: {nonsyn} ({nonsyn/total*100:.1f}%)', 
             va='center', fontsize=8)



plt.savefig(f"{FIG_DIR}/Figure1_Variant_Analysis_Final.pdf", dpi=300, bbox_inches='tight', facecolor='white')
plt.savefig(f"{FIG_DIR}/Figure1_Variant_Analysis_Final.png", dpi=300, bbox_inches='tight', facecolor='white')
plt.close()

print(f"  Figure saved: Figure1_Variant_Analysis_Final.pdf")

# Update Table 1
print("\n[3/3] Updating tables...")
regional_summary = snps_df.groupby('region').agg({
    'position': 'count',
    'maf': 'mean'
}).reset_index()
regional_summary.columns = ['Region', 'SNP_Count', 'Mean_MAF']
regional_summary['Length_kb'] = [26.074, 66.248, 22.556, 45.171]
regional_summary['SNP_Density'] = regional_summary['SNP_Count'] / regional_summary['Length_kb']
regional_summary = regional_summary.sort_values('SNP_Count', ascending=False)
regional_summary.to_csv(f"{RESULTS_DIR}/Table1_Regional_SNP_Summary.csv", index=False)

dnds = (nonsyn + nonsense) / syn if syn > 0 else 0

print("="*70)
print("COMPLETE")
print("="*70)
print(f"\nCorrected dN/dS ratio: {dnds:.3f}")
print(f"  Synonymous: {syn:,}")
print(f"  Non-synonymous: {nonsyn:,}")
print(f"  Nonsense: {nonsense:,}")
