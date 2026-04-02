import re
from Bio import SeqIO

# Define input GenBank file
gb_file = "chloroplast.gb"

# Define output configuration files
karyotype_file = "karyotype.conf"
links_file = "links.conf"
genes_file = "genes.conf"

# Define colors for regions
region_colors = {
    "LSC": "red",
    "SSC": "blue",
    "IRA": "green",
    "IRB": "green"
}

# Parse GenBank file
def parse_genbank(gb_file):
    regions = []
    genes = []
    
    with open(gb_file, "r") as handle:
        record = SeqIO.read(handle, "genbank")
        for feature in record.features:
            if feature.type == "source":
                if "note" in feature.qualifiers:
                    note = feature.qualifiers["note"][0]
                    match = re.search(r"(LSC|SSC|IRA|IRB)", note)
                    if match:
                        regions.append((match.group(), feature.location.start, feature.location.end))
            
            if feature.type == "gene":
                gene_name = feature.qualifiers.get("gene", ["unknown"])[0]
                genes.append((gene_name, feature.location.start, feature.location.end))
    
    return regions, genes

# Write karyotype configuration file
def write_karyotype(regions):
    with open(karyotype_file, "w") as f:
        for region_name, start, end in regions:
            color = region_colors.get(region_name, "grey")
            f.write(f"chr - {region_name} {region_name} 0 {end-start} {color}\n")

# Write links configuration file for IR regions
def write_links(regions):
    with open(links_file, "w") as f:
        ir_regions = [r for r in regions if r[0] in ["IRA", "IRB"]]
        if len(ir_regions) == 2:
            f.write(f"link IR  {ir_regions[0][0]} {ir_regions[0][1]} {ir_regions[0][2]} "
                    f"{ir_regions[1][0]} {ir_regions[1][1]} {ir_regions[1][2]} color=purple\n")

# Write gene annotation configuration file
def write_genes(genes):
    with open(genes_file, "w") as f:
        for gene, start, end in genes:
            f.write(f"band LSC {gene} {gene} {start} {end} grey\n")

# Process files
regions, genes = parse_genbank(gb_file)
write_karyotype(regions)
write_links(regions)
write_genes(genes)

print("Configuration files generated successfully!")
