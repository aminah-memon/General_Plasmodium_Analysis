################################################################################
# Script Name: P47 Haplotype Analysis, Sample QC & Variant Frequency Pipeline
# Description: Organizes P47 VCF filtering, sample-level QC (missingness and
#              heterozygosity/polyploidy thresholds), Nei's haplotype diversity
#              (Hd) calculation, haplotype matrix plotting, and allele frequency
#              annotation/sorting into discrete subscripts with descriptions.
################################################################################

# Move into the working directory for P47 downstream analysis.
cd /mnt/storage9/amemon/knowlesi/P47/NEW/


################################################################################
# SUBSCRIPT 1: Sample Stats & Strict Haplotype Sample Selection
# Description: Computes per-sample VCF statistics, identifies complete (zero
#              missing), homozygous/clonal (zero het) samples carrying at least
#              one non-reference homozygous call, counts hom-alt carriers in a
#              reference VCF, and extracts those samples into haplotype.vcf.gz.
################################################################################

# 1. Run bcftools stats per sample (-s - computes stats for all samples in the VCF)
bcftools stats -s - /mnt/storage9/amemon/Poc/P47/NEW/P47.fixed.vcf.gz > sample_stats.txt

# 2. Filter: nMissing == 0, nHets == 0, and nNonRefHom > 0
# Extracts PSC (Per-Sample Counts) lines: $6 = missing, $14 = het, $5 = non-ref hom, $3 = sample name
grep ^PSC sample_stats.txt | awk '$6 == 0 && $14 == 0 && $5 > 0 {print $3}' > samples_to_keep.txt

# Count unique samples with at least one 1/1 (homozygous alternative) call in the specified VCF
vcf="/mnt/storage9/amemon/Pow/P47/NEW/P47_at_least_one_homalt.vcf.gz"
bcftools query -f '[%SAMPLE\t%GT\n]' "$vcf" | \
  awk '$2 == "1/1" {samples[$1]++} END {
    count = 0;
    for (s in samples) { count++ }
    print "Total samples with >= 1 hom-alt (1/1) call: " count
  }'

# Report how many samples passed the strict completeness and hom-alt filter
echo "Retained $(wc -l < samples_to_keep.txt) complete samples with at least one ALT mutation."

# 3. Create the filtered VCF containing only the selected samples and index it with tabix
bcftools view -S samples_to_keep.txt -Oz -o haplotype.vcf.gz P47_ann.vcf.gz
tabix -p vcf haplotype.vcf.gz


################################################################################
# SUBSCRIPT 2: Haplotype Diversity (Hd) Calculation (Strict Haplotype VCF)
# Description: Reads haplotype.vcf.gz using scikit-allel, keeps variants with
#              >= 1 homozygous alternative call, formats SNP/indel labels,
#              collapses samples into unique binary haplotypes, and computes
#              haplotype diversity (Hd) and standard deviation per Nei (1987).
################################################################################

python3 << 'EOF'
import allel
import numpy as np
import pandas as pd

# Point to ANY multi-sample VCF
vcf_path = "/mnt/storage9/amemon/malariae/P47/NEW/haplotype.vcf.gz"

# 1. Load callset
callset = allel.read_vcf(
    vcf_path, 
    fields=['samples', 'calldata/GT', 'variants/POS', 'variants/REF', 'variants/ALT']
)
samples = np.array(callset['samples'])
pos = callset['variants/POS']
ref = np.array(callset['variants/REF']).astype(str)
alt = np.array(callset['variants/ALT'][:, 0]).astype(str)
gt = allel.GenotypeArray(callset['calldata/GT'])

# 2. Filter: Keep ALL variants (SNPs + Indels) with >= 1 homozygous alternative (1/1) call
# gt.is_hom_alt() returns boolean array of shape (n_variants, n_samples)
has_hom_alt = np.sum(gt.is_hom_alt(), axis=1) > 0

gt_filtered = gt[has_hom_alt, :, :]
var_pos = pos[has_hom_alt]
var_ref = ref[has_hom_alt]
var_alt = alt[has_hom_alt]
n_vars = gt_filtered.shape[0]

if n_vars == 0:
    print("No variants found with >=1 hom-alt call.")
    exit()

# 3. Format variant labels cleanly for SNPs, insertions, and deletions
var_labels = []
for p, r, a in zip(var_pos, var_ref, var_alt):
    if len(r) == 1 and len(a) == 1:
        var_labels.append(f"{r}{p}{a}")
    elif len(r) < len(a):
        var_labels.append(f"{p}ins{a[len(r):]}")
    else:
        var_labels.append(f"{p}del{r[len(a):]}")

# 4. Convert to binary haploid dosage matrix (0 = REF, 1 = ALT)
# Shapes: (n_vars, n_samples) -> transpose to (n_samples, n_vars)
h = gt_filtered.to_n_alt(fill=0)
dosage = (h > 0).astype(int)
sample_profiles = dosage.T
n = sample_profiles.shape[0]

# 5. Collapse to unique haplotypes
hap_strings = ["".join(map(str, row)) for row in sample_profiles]
unique_haps, counts = np.unique(hap_strings, return_counts=True)
num_haplotypes = len(unique_haps)

# 6. Haplotype Diversity (Hd) and Standard Deviation (Nei 1987)
freqs = counts / n
hd = (n / (n - 1)) * (1.0 - np.sum(freqs ** 2)) if n > 1 else 0.0

sum_p2 = np.sum(freqs ** 2)
sum_p3 = np.sum(freqs ** 3)
var_hd = (2 / (n * (n - 1))) * (2 * (n - 2) * (sum_p3 - sum_p2**2) + sum_p2 - sum_p2**2) if n > 2 else 0.0
sd_hd = np.sqrt(max(0.0, var_hd))

print("=" * 55)
print(f"Total Isolates (n):              {n}")
print(f"Retained Informative Variants:   {n_vars}")
print(f"Loci:                            {', '.join(var_labels)}")
print(f"Number of Haplotypes (h):        {num_haplotypes}")
print(f"Haplotype Diversity (Hd):        {hd:.4f} ± {sd_hd:.4f}")
print("=" * 55)

print("\nHaplotype Frequency Breakdown:")
sorted_indices = np.argsort(-counts)
for rank, idx in enumerate(sorted_indices, 1):
    c = counts[idx]
    pct = (c / n) * 100
    print(f"  H{rank:<2} [{unique_haps[idx]}]: {c:>3} isolates ({pct:>6.2f}%)")
EOF


################################################################################
# SUBSCRIPT 3: Haplotype Stacked Bar & Amino Acid Mutation Matrix Plot
# Description: Maps VCF variants to cleaned 1-letter amino acid changes from
#              mutations.tsv, merges sample metadata by region, groups isolates
#              into haplotypes sorted by frequency, and saves a two-panel plot
#              (regional counts on top, REF/ALT mutation dot matrix on bottom).
# INPUTS:
#   vcf_path: Path to the input VCF file (make sure it is annotated with SnpEff or similar)
#   metadata_path: Path to the sample metadata file with Index, Sample, and Region (or whatever metadata you like) columns
#   mutations_path: Path to the amino acid mutation file
################################################################################

####
#PLOT
####

python << 'EOF'
import gzip
import allel
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Paths
vcf_path = "/mnt/storage9/amemon/malariae/P47/NEW/haplotype.vcf.gz"
metadata_path = "/mnt/storage9/amemon/malariae/P47/NEW/samples.meta.txt"

# Standard 3-letter to 1-letter amino acid code mapping
aa_map = {
    'Ala': 'A', 'Arg': 'R', 'Asn': 'N', 'Asp': 'D', 'Cys': 'C',
    'Gln': 'Q', 'Glu': 'E', 'Gly': 'G', 'His': 'H', 'Ile': 'I',
    'Leu': 'L', 'Lys': 'K', 'Met': 'M', 'Phe': 'F', 'Pro': 'P',
    'Ser': 'S', 'Thr': 'T', 'Trp': 'W', 'Tyr': 'Y', 'Val': 'V',
    'Ter': '*'
}

def clean_aa(val):
    s = str(val).replace("p.", "")
    for three, one in aa_map.items():
        s = s.replace(three, one)
    return s

def extract_vcf_aa_annotations(vcf_file):
    """Extract amino acid changes from BCSQ or ANN tags directly in the VCF."""
    aa_by_variant = {}
    open_fn = gzip.open if vcf_file.endswith(".gz") else open

    with open_fn(vcf_file, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue

            chrom = parts[0]
            pos = int(parts[1])
            ref = parts[3]
            alt = parts[4].split(",")[0]
            info = parts[7]
            aa_label = None

            # 1. Check bcftools csq 'BCSQ' field
            for field in info.split(";"):
                if field.startswith("BCSQ="):
                    csq_entries = field[5:].split(",")
                    for entry in csq_entries:
                        cols = entry.split("|")
                        # Look for protein change token (e.g., 148S>T, p.Ser148Thr, S148T)
                        for tok in cols:
                            if tok.startswith("p.") or ("/" not in tok and any(ch.isdigit() for ch in tok) and (">" in tok or any(aa in tok for aa in aa_map))):
                                aa_label = clean_aa(tok)
                                break
                        if aa_label:
                            break

            # 2. Check SnpEff / VEP 'ANN' field if BCSQ was not found
            if not aa_label:
                for field in info.split(";"):
                    if field.startswith("ANN="):
                        ann_entries = field[4:].split(",")
                        for entry in ann_entries:
                            cols = entry.split("|")
                            # HGVS.p is typically index 10 (11th field)
                            if len(cols) > 10 and cols[10]:
                                aa_label = clean_aa(cols[10])
                                break
                        if aa_label:
                            break

            if aa_label:
                aa_by_variant[(chrom, pos, ref, alt)] = aa_label

    return aa_by_variant

# 1. Extract AA annotations directly from VCF (if present)
vcf_aa_lookup = extract_vcf_aa_annotations(vcf_path)

# 2. Load VCF
callset = allel.read_vcf(
    vcf_path,
    fields=[
        "samples",
        "variants/CHROM",
        "variants/POS",
        "variants/REF",
        "variants/ALT",
        "calldata/GT",
    ],
)
samples = list(callset["samples"])
chrom = np.array(callset["variants/CHROM"]).astype(str)
pos = callset["variants/POS"]
ref = np.array(callset["variants/REF"]).astype(str)
alt = np.array(callset["variants/ALT"][:, 0]).astype(str)
gt = allel.GenotypeArray(callset["calldata/GT"])

# 3. Filter: Keep ALL variants (SNPs + Indels) having >= 1 homozygous alternative (1/1) call
has_hom_alt = np.sum(gt.is_hom_alt(), axis=1) > 0

chrom = chrom[has_hom_alt]
pos = pos[has_hom_alt]
ref = ref[has_hom_alt]
alt = alt[has_hom_alt]
gt = gt[has_hom_alt, :, :]

if len(pos) == 0:
    raise ValueError("No variants found with >= 1 hom-alt call.")

# 4. Build variant labels from VCF annotations, falling back to REF+POS+ALT
variant_labels = []
for c, p, r, a in zip(chrom, pos, ref, alt):
    label = vcf_aa_lookup.get((str(c), int(p), str(r), str(a)))
    if label:
        variant_labels.append(label)
    else:
        variant_labels.append(f"{r}{p}{a}")

# 5. Convert to haploid dosage (0 = REF, 1 = ALT)
X = (gt.to_n_alt(fill=0) > 0).astype(int).T

# 6. Load Metadata & Merge Region
meta = pd.read_csv(metadata_path, sep="\t").set_index("sample")
common_samples = [s for s in samples if s in meta.index]
sample_indices = [samples.index(s) for s in common_samples]

X = X[sample_indices, :]
regions = meta.loc[common_samples, "region"].values

# 7. Group Samples into Unique Haplotypes
df_haps = pd.DataFrame(X, columns=variant_labels)
df_haps["region"] = regions

unique_patterns = df_haps.drop(columns="region").drop_duplicates()
hap_sample_counts = []
hap_region_counts = []
hap_matrices = []

for idx, pattern in unique_patterns.iterrows():
    match = (df_haps.drop(columns="region") == pattern).all(axis=1)
    matched_regions = df_haps.loc[match, "region"]

    hap_sample_counts.append(len(matched_regions))
    hap_region_counts.append(matched_regions.value_counts())
    hap_matrices.append(pattern.values)

# Sort haplotypes by total sample count descending
sort_order = np.argsort(-np.array(hap_sample_counts))
hap_sample_counts = [hap_sample_counts[i] for i in sort_order]
hap_region_counts = [hap_region_counts[i] for i in sort_order]
hap_matrices = np.array([hap_matrices[i] for i in sort_order])
n_haps = len(hap_sample_counts)
hap_labels = [f"H{i+1}" for i in range(n_haps)]

# 8. Sort Regions from Largest to Smallest Sample Count
region_totals = df_haps["region"].value_counts()
ordered_regions = region_totals.index.tolist()

cmap = plt.get_cmap("tab10")
region_colors = {reg: cmap(i % 10) for i, reg in enumerate(ordered_regions)}

# 9. Plotting
n_vars = len(variant_labels)
fig_height = max(7, 3 + n_vars * 0.45)
fig, (ax_top, ax_bot) = plt.subplots(
    nrows=2,
    ncols=1,
    figsize=(max(8, n_haps * 1.4), fig_height),
    sharex=True,
    gridspec_kw={"height_ratios": [1, max(1.2, n_vars * 0.25)], "hspace": 0.08},
)

# --- TOP PANEL: Stacked Bar Chart ---
x_positions = np.arange(n_haps)
bar_width = 0.55
bottoms = np.zeros(n_haps)

for reg in ordered_regions:
    counts = [h_cnt.get(reg, 0) for h_cnt in hap_region_counts]
    total_reg = region_totals[reg]
    ax_top.bar(
        x_positions,
        counts,
        bottom=bottoms,
        width=bar_width,
        label=f"{reg} (n = {total_reg})",
        color=region_colors[reg],
        edgecolor="none",
    )
    bottoms += np.array(counts)

for x_idx, total_cnt in enumerate(hap_sample_counts):
    ax_top.text(
        x_idx,
        total_cnt + max(hap_sample_counts) * 0.02,
        f"n={total_cnt}",
        ha="center",
        va="bottom",
        fontsize=8,
    )

ax_top.set_ylabel("Sample count", fontweight="bold", fontsize=10)
ax_top.set_ylim(0, max(hap_sample_counts) * 1.18)
ax_top.spines["top"].set_visible(False)
ax_top.spines["right"].set_visible(False)
ax_top.tick_params(axis="x", bottom=True, labelbottom=True)
ax_top.set_xticks(x_positions)
ax_top.set_xticklabels(hap_labels, fontsize=9)

ax_top.legend(
    title="Population (Mutant/Samples)",
    bbox_to_anchor=(1.02, 1.0),
    loc="upper left",
    frameon=False,
    fontsize=8,
    title_fontsize=8.5,
)

# --- BOTTOM PANEL: Mutation Matrix ---
y_positions = np.arange(n_vars)[::-1]

for y_pos in y_positions:
    ax_bot.axhline(y_pos, color="#e5e5e5", linewidth=0.8, zorder=1)

for hap_idx in range(n_haps):
    for var_idx in range(n_vars):
        val = hap_matrices[hap_idx, var_idx]
        if val == 1:
            ax_bot.scatter(
                hap_idx,
                y_positions[var_idx],
                s=45,
                facecolor="#1f77b4",
                edgecolor="#1f77b4",
                linewidth=1,
                zorder=3,
            )
        else:
            ax_bot.scatter(
                hap_idx,
                y_positions[var_idx],
                s=45,
                facecolor="white",
                edgecolor="#555555",
                linewidth=1,
                zorder=3,
            )

ax_bot.set_yticks(y_positions)
ax_bot.set_yticklabels(variant_labels, fontsize=9)
ax_bot.set_ylabel("Amino Acid / Variant", fontweight="bold", fontsize=10)
ax_bot.set_xlabel("Haplotype", fontweight="bold", fontsize=10)
ax_bot.set_xticks(x_positions)
ax_bot.set_xticklabels(hap_labels, fontsize=9)
ax_bot.set_xlim(-0.6, n_haps - 0.4)
ax_bot.set_ylim(-0.5, n_vars - 0.5)

for spine in ax_bot.spines.values():
    spine.set_color("black")
    spine.set_linewidth(1.0)

legend_elements = [
    plt.Line2D(
        [0],
        [0],
        marker="o",
        color="w",
        label="Reference",
        markerfacecolor="white",
        markeredgecolor="#555555",
        markersize=6,
    ),
    plt.Line2D(
        [0],
        [0],
        marker="o",
        color="w",
        label="Alternative",
        markerfacecolor="#1f77b4",
        markeredgecolor="#1f77b4",
        markersize=6,
    ),
]
ax_bot.legend(
    handles=legend_elements,
    title="Genotype",
    bbox_to_anchor=(1.02, 0.98),
    loc="upper left",
    frameon=False,
    fontsize=8,
    title_fontsize=8.5,
)

plt.tight_layout()
plt.savefig("haplotype_matrix_plot.png", dpi=300, bbox_inches="tight")
plt.close()
print(f"Evaluated {n_vars} variants: {', '.join(variant_labels)}")
print("Figure saved as haplotype_matrix_plot.png")
EOF


################################################################################
# SUBSCRIPT 4: Sorted Rank Curves for Missingness & Heterozygosity
# Description: Calculates per-sample missing and heterozygous genotype counts
#              from P47.fixed.vcf.gz, sorts each metric independently across
#              samples, annotates counts at zero, and plots side-by-side rank
#              curves to help locate inflection points.
################################################################################

####
#find point of inflection
####

python3 << 'EOF'
import allel
import numpy as np
import matplotlib.pyplot as plt

vcf_path = "/mnt/storage9/amemon/Poc/P47/NEW/P47.fixed.vcf.gz"

# 1. Load Genotypes
callset = allel.read_vcf(vcf_path, fields=['samples', 'calldata/GT'])
samples = callset['samples']
gt = allel.GenotypeArray(callset['calldata/GT'])

n_samples = len(samples)

# 2. Count missing and het calls per sample
n_missing = np.sum(gt.is_missing(), axis=0)
n_het = np.sum(gt.is_het(), axis=0)

# Sort each independently from lowest to highest
sorted_missing = np.sort(n_missing)
sorted_het = np.sort(n_het)

sample_ranks = np.arange(1, n_samples + 1)

# 3. Create Side-by-Side Plots
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5.5))

# --- Panel 1: Missing Calls ---
ax1.plot(sample_ranks, sorted_missing, color='#1f77b4', lw=2.5)
ax1.fill_between(sample_ranks, sorted_missing, color='#1f77b4', alpha=0.15)
ax1.set_title("Missing Calls per Sample", fontweight="bold", fontsize=12)
ax1.set_xlabel("Sample Number (Sorted: Lowest to Highest)", fontweight="bold")
ax1.set_ylabel("Number of Missing Calls", fontweight="bold")
ax1.set_xlim(1, n_samples)
ax1.set_ylim(0, max(sorted_missing) + 1)
ax1.grid(True, linestyle=":", alpha=0.6)

# Annotate count of samples with 0 missing calls
zero_missing_count = np.sum(sorted_missing == 0)
ax1.annotate(f"{zero_missing_count} samples with 0 missing",
             xy=(zero_missing_count, 0),
             xytext=(zero_missing_count + 5, max(sorted_missing) * 0.15),
             arrowprops=dict(arrowstyle="->", color="black", lw=1),
             fontweight="bold")

# --- Panel 2: Heterozygous / Mixed Calls ---
ax2.plot(sample_ranks, sorted_het, color='#ff7f0e', lw=2.5)
ax2.fill_between(sample_ranks, sorted_het, color='#ff7f0e', alpha=0.15)
ax2.set_title("Heterozygous / Mixed Calls per Sample", fontweight="bold", fontsize=12)
ax2.set_xlabel("Sample Number (Sorted: Lowest to Highest)", fontweight="bold")
ax2.set_ylabel("Number of Heterozygous Calls", fontweight="bold")
ax2.set_xlim(1, n_samples)
ax2.set_ylim(0, max(sorted_het) + 1)
ax2.grid(True, linestyle=":", alpha=0.6)

# Annotate count of samples with 0 het calls (monoclonal)
zero_het_count = np.sum(sorted_het == 0)
ax2.annotate(f"{zero_het_count} samples with 0 het",
             xy=(zero_het_count, 0),
             xytext=(zero_het_count + 5, max(sorted_het) * 0.15),
             arrowprops=dict(arrowstyle="->", color="black", lw=1),
             fontweight="bold")

plt.tight_layout()
plt.savefig("sample_qc_sorted_rank.png", dpi=300)
plt.close()

print(f"Figure saved to 'sample_qc_sorted_rank.png'")
print(f"Total samples: {n_samples}")
print(f"Missing calls range: {sorted_missing[0]} to {sorted_missing[-1]}")
print(f"Het calls range:     {sorted_het[0]} to {sorted_het[-1]}")
EOF


################################################################################
# SUBSCRIPT 5: 2D Joint Distribution of Missingness vs. Heterozygosity
# Description: Plots per-sample missing calls (x-axis) against heterozygous
#              calls (y-axis), sizing and coloring points by sample density at
#              each coordinate, with reference lines for missing and het cutoffs.
################################################################################

python3 << 'EOF'
import allel
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

vcf_path = "/mnt/storage9/amemon/Poc/P47/NEW/P47.fixed.vcf.gz"

callset = allel.read_vcf(vcf_path, fields=['samples', 'calldata/GT'])
gt = allel.GenotypeArray(callset['calldata/GT'])

# 1. Calculate per-sample coordinates
n_missing = np.sum(gt.is_missing(), axis=0)
n_het = np.sum(gt.is_het(), axis=0)

df = pd.DataFrame({'sample': callset['samples'], 'missing': n_missing, 'het': n_het})

# Aggregate overlapping coordinates to scale point size by sample density
counts = df.groupby(['missing', 'het']).size().reset_index(name='n_samples')

# 2. Plot 2D Joint Distribution
fig, ax = plt.subplots(figsize=(9, 7))

scatter = ax.scatter(
    counts['missing'], counts['het'], 
    s=counts['n_samples'] * 12 + 30, 
    c=counts['n_samples'], 
    cmap='viridis', edgecolors='black', alpha=0.85, zorder=3
)

# Colorbar for sample density
cbar = plt.colorbar(scatter, ax=ax)
cbar.set_label('Number of Samples at Coordinate', fontweight='bold')

# Quadrant dividing lines (e.g. missing <= 2, het == 0)
ax.axvline(2, color='red', linestyle='--', lw=1.5, label='Proposed Missing Cutoff (≤ 2)')
ax.axhline(0, color='blue', linestyle='--', lw=1.5, label='Strict Clonal Cutoff (het = 0)')

ax.set_xlabel('Missing Calls per Sample (Technical Dropout)', fontweight="bold", fontsize=11)
ax.set_ylabel('Heterozygous Calls per Sample (Polyclonality)', fontweight="bold", fontsize=11)
ax.set_title('Joint Distribution of Missingness vs. Polyclonality', fontweight="bold", fontsize=12)
ax.grid(True, linestyle=':', alpha=0.6)
ax.legend(loc='upper right', frameon=True)

plt.tight_layout()
plt.savefig("joint_qc_distribution.png", dpi=300)
plt.close()

print("Saved figure as 'joint_qc_distribution.png'")
EOF


################################################################################
# SUBSCRIPT 6: Cutoff Combination Yield Heatmap
# Description: Evaluates sample retention across a grid of maximum allowed het
#              (0..15) and maximum allowed missing calls (0..14) and saves an
#              annotated heatmap showing how many samples pass each threshold pair.
################################################################################

python3 << 'EOF'
import allel
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

vcf_path = "/mnt/storage9/amemon/Poc/P47/P47.fixed.vcf.gz"
callset = allel.read_vcf(vcf_path, fields=['samples', 'calldata/GT'])
gt = allel.GenotypeArray(callset['calldata/GT'])

n_missing = np.sum(gt.is_missing(), axis=0)
n_het = np.sum(gt.is_het(), axis=0)
total_snps = gt.shape[0]

het_vals = np.arange(0, 16)
miss_vals = np.arange(0, 15)

yield_matrix = np.zeros((len(het_vals), len(miss_vals)), dtype=int)
for i, h in enumerate(het_vals):
    for j, m in enumerate(miss_vals):
        yield_matrix[i, j] = np.sum((n_het <= h) & (n_missing <= m))

plt.figure(figsize=(10, 7))
sns.heatmap(yield_matrix, annot=True, fmt="d", cmap="YlGnBu",
            xticklabels=[f"≤{m} ({m/total_snps:.1%})" for m in miss_vals],
            yticklabels=[f"≤{h}" for h in het_vals])

plt.title("Sample Retention Matrix Across Cutoff Combinations", fontweight="bold", fontsize=12)
plt.xlabel("Max Missing Sites Allowed (and % of 73 SNPs)", fontweight="bold")
plt.ylabel("Max Heterozygous / Mixed Sites Allowed", fontweight="bold")

plt.tight_layout()
plt.savefig("cutoff_combinations_heatmap.png", dpi=300)
plt.close()
print("Saved heatmap to 'cutoff_combinations_heatmap.png'")
EOF


################################################################################
# SUBSCRIPT 7: Haplotype Plot Using QC Cutoff, Mode Imputation & Pseudo-Haploidization
# Description: Filters samples to missing <= 4 and het <= 4, imputes missing
#              calls with the per-site mode, converts genotypes to binary
#              pseudo-haploid calls, groups samples by region into haplotypes,
#              and plots a stacked bar + mutation matrix figure.
################################################################################

#########
#plot using inflextion matrix
#########

python << 'EOF'
import allel
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Paths
vcf_path = "/mnt/storage9/amemon/Poc/P47/NEW/P47.fixed.vcf.gz"
metadata_path = "/mnt/storage9/amemon/Poc/P47/NEW/samples.meta.txt"

# 1. Load VCF
callset = allel.read_vcf(
    vcf_path,
    fields=[
        "samples",
        "variants/POS",
        "variants/REF",
        "variants/ALT",
        "calldata/GT",
    ],
)
samples = np.array(callset["samples"])
pos = callset["variants/POS"]
ref = callset["variants/REF"]
alt = callset["variants/ALT"][:, 0]
gt = allel.GenotypeArray(callset["calldata/GT"])

# 2. Filter Samples by QC: Missing <= 6 AND Het <= 11
n_missing = np.sum(gt.is_missing(), axis=0)
n_het = np.sum(gt.is_het(), axis=0)

qc_mask = (n_missing <= 4) & (n_het <= 4)
filtered_samples = samples[qc_mask]
filtered_gt = gt[:, qc_mask, :]

print(f"Retained {len(filtered_samples)} of {len(samples)} samples (missing <= 4 & het <= 4)")
# 3. Dosage Conversion & Pseudo-haploidization
# to_n_alt returns: 0 for 0/0, 1 for 0/1 (het), 2 for 1/1, -1 for missing
alt_counts = filtered_gt.to_n_alt(fill=-1)

# Impute missing calls (-1) using the site mode across available samples
for var_idx in range(alt_counts.shape[0]):
    site_vals = alt_counts[var_idx, :]
    called_vals = site_vals[site_vals >= 0]
    if len(called_vals) > 0:
        mode_val = pd.Series(called_vals).mode()[0]
        site_vals[site_vals == -1] = mode_val
    else:
        site_vals[site_vals == -1] = 0
    alt_counts[var_idx, :] = site_vals

# Convert to pure binary haploid calls:
# Homozygous ALT (2) -> 1
# Heterozygous (1) -> resolved to alternative allele if dominant, or 1/1 threshold
# Here, alt_counts >= 1 assigns any ALT presence as 1; adjust to > 1 for strict ref-dominant
X = (alt_counts >= 1).astype(int).T

# 4. Variant Labels
variant_labels = [f"{r}{p}{a}" for p, r, a in zip(pos, ref, alt)]

# 5. Load Metadata & Align Regions
meta = pd.read_csv(metadata_path, sep="\t").set_index("sample")
common_samples = [s for s in filtered_samples if s in meta.index]
sample_indices = [list(filtered_samples).index(s) for s in common_samples]

X = X[sample_indices, :]
regions = meta.loc[common_samples, "region"].values

# 6. Group Samples into Unique Haplotypes
df_haps = pd.DataFrame(X, columns=variant_labels)
df_haps["region"] = regions

unique_patterns = df_haps.drop(columns="region").drop_duplicates()
hap_sample_counts = []
hap_region_counts = []
hap_matrices = []

for idx, pattern in unique_patterns.iterrows():
    match = (df_haps.drop(columns="region") == pattern).all(axis=1)
    matched_regions = df_haps.loc[match, "region"]

    hap_sample_counts.append(len(matched_regions))
    hap_region_counts.append(matched_regions.value_counts())
    hap_matrices.append(pattern.values)

# Sort haplotypes by total sample count descending
sort_order = np.argsort(-np.array(hap_sample_counts))
hap_sample_counts = [hap_sample_counts[i] for i in sort_order]
hap_region_counts = [hap_region_counts[i] for i in sort_order]
hap_matrices = np.array([hap_matrices[i] for i in sort_order])
n_haps = len(hap_sample_counts)
hap_labels = [f"H{i+1}" for i in range(n_haps)]

# 7. Sort Regions from Largest to Smallest Sample Count
region_totals = df_haps["region"].value_counts()
ordered_regions = region_totals.index.tolist()

cmap = plt.get_cmap("tab10")
region_colors = {reg: cmap(i % 10) for i, reg in enumerate(ordered_regions)}

# 8. Plotting
fig, (ax_top, ax_bot) = plt.subplots(
    nrows=2,
    ncols=1,
    figsize=(max(12, n_haps * 0.45), 8),
    sharex=True,
    gridspec_kw={"height_ratios": [1, 2], "hspace": 0.08},
)

# --- TOP PANEL: Stacked Bar Chart ---
x_positions = np.arange(n_haps)
bar_width = 0.65
bottoms = np.zeros(n_haps)

for reg in ordered_regions:
    counts = [h_cnt.get(reg, 0) for h_cnt in hap_region_counts]
    total_reg = region_totals[reg]
    ax_top.bar(
        x_positions,
        counts,
        bottom=bottoms,
        width=bar_width,
        label=f"{reg} (n = {total_reg})",
        color=region_colors[reg],
        edgecolor="none",
    )
    bottoms += np.array(counts)

for x_idx, total_cnt in enumerate(hap_sample_counts):
    ax_top.text(
        x_idx,
        total_cnt + max(hap_sample_counts) * 0.02,
        f"n={total_cnt}",
        ha="center",
        va="bottom",
        fontsize=8,
    )

ax_top.set_ylabel("Sample count", fontweight="bold", fontsize=10)
ax_top.set_ylim(0, max(hap_sample_counts) * 1.18)
ax_top.spines["top"].set_visible(False)
ax_top.spines["right"].set_visible(False)
ax_top.tick_params(axis="x", bottom=True, labelbottom=True)
ax_top.set_xticks(x_positions)
ax_top.set_xticklabels(hap_labels, fontsize=9)

ax_top.legend(
    title="Population (Mutant/Samples)",
    bbox_to_anchor=(0.98, 1.05),
    loc="upper right",
    frameon=False,
    fontsize=8,
    title_fontsize=8.5,
)

# --- BOTTOM PANEL: Mutation Matrix ---
n_vars = len(variant_labels)
y_positions = np.arange(n_vars)[::-1]

for y_pos in y_positions:
    ax_bot.axhline(y_pos, color="#e5e5e5", linewidth=0.8, zorder=1)

for hap_idx in range(n_haps):
    for var_idx in range(n_vars):
        val = hap_matrices[hap_idx, var_idx]
        if val == 1:
            ax_bot.scatter(
                hap_idx,
                y_positions[var_idx],
                s=35,
                facecolor="#1f77b4",
                edgecolor="#1f77b4",
                linewidth=1,
                zorder=3,
            )
        else:
            ax_bot.scatter(
                hap_idx,
                y_positions[var_idx],
                s=35,
                facecolor="white",
                edgecolor="#555555",
                linewidth=1,
                zorder=3,
            )

ax_bot.set_yticks(y_positions)
ax_bot.set_yticklabels(variant_labels, fontsize=8)
ax_bot.set_ylabel("Nonsynonymous Mutation", fontweight="bold", fontsize=10)
ax_bot.set_xlabel("Haplotype", fontweight="bold", fontsize=10)
ax_bot.set_xticks(x_positions)
ax_bot.set_xticklabels(hap_labels, fontsize=9)
ax_bot.set_xlim(-0.6, n_haps - 0.4)

for spine in ax_bot.spines.values():
    spine.set_color("black")
    spine.set_linewidth(1.0)

legend_elements = [
    plt.Line2D([0], [0], marker="o", color="w", label="Reference",
               markerfacecolor="white", markeredgecolor="#555555", markersize=6),
    plt.Line2D([0], [0], marker="o", color="w", label="Alternative",
               markerfacecolor="#1f77b4", markeredgecolor="#1f77b4", markersize=6),
]
ax_bot.legend(
    handles=legend_elements,
    title="Genotype",
    bbox_to_anchor=(1.02, 0.98),
    loc="upper left",
    frameon=False,
    fontsize=8,
    title_fontsize=8.5,
)

plt.tight_layout()
plt.savefig("cutoff_haplotype_matrix_plot.png", dpi=300, bbox_inches="tight")
plt.close()
print("Figure saved as cutoff_haplotype_matrix_plot.png")
EOF


################################################################################
# SUBSCRIPT 8: Haplotype Diversity (Hd) on QC-Filtered & Mode-Imputed Isolates
# Description: Filters isolates to missing <= 6 and het <= 11, imputes missing
#              calls with the site mode, converts genotypes to binary pseudo-
#              haploid profiles, collapses unique haplotypes, and computes Nei's
#              haplotype diversity (Hd) and standard deviation.
################################################################################

python3 << 'EOF'
import allel
import numpy as np
import pandas as pd

# Load the uncurated multi-sample VCF containing all isolates
vcf_path = "/mnt/storage9/amemon/knowlesi/P47/NEW/P47_filtered_af0.132_samples.vcf.gz"

# 1. Load callset
callset = allel.read_vcf(vcf_path, fields=['samples', 'calldata/GT', 'variants/POS'])
samples = np.array(callset['samples'])
gt = allel.GenotypeArray(callset['calldata/GT'])

# 2. Filter isolates: Missing <= 6 AND Heterozygous <= 11
n_missing = np.sum(gt.is_missing(), axis=0)
n_het = np.sum(gt.is_het(), axis=0)

qc_mask = (n_missing <= 6) & (n_het <= 11)
filtered_samples = samples[qc_mask]
filtered_gt = gt[:, qc_mask, :]

# 3. Pseudo-haploid conversion & Mode Imputation
# to_n_alt returns: 0 for 0/0, 1 for 0/1 (het), 2 for 1/1, -1 for missing
alt_counts = filtered_gt.to_n_alt(fill=-1)

# Impute missing calls (-1) using site mode across retained samples
for var_idx in range(alt_counts.shape[0]):
    site_vals = alt_counts[var_idx, :]
    called_vals = site_vals[site_vals >= 0]
    if len(called_vals) > 0:
        mode_val = pd.Series(called_vals).mode()[0]
        site_vals[site_vals == -1] = mode_val
    else:
        site_vals[site_vals == -1] = 0
    alt_counts[var_idx, :] = site_vals

# Convert to discrete binary haploid profile (0 = REF, 1 = ALT)
# Transpose so shape is (n_samples, n_variants)
sample_profiles = (alt_counts >= 1).astype(int).T

n = sample_profiles.shape[0]
n_snps = sample_profiles.shape[1]

# 4. Collapse to unique haplotypes
hap_strings = ["".join(map(str, row)) for row in sample_profiles]
unique_haps, counts = np.unique(hap_strings, return_counts=True)
num_haplotypes = len(unique_haps)

# 5. Calculate Haplotype Diversity (Hd) and Variance (Nei 1987)
freqs = counts / n
hd = (n / (n - 1)) * (1.0 - np.sum(freqs ** 2))

sum_p2 = np.sum(freqs ** 2)
sum_p3 = np.sum(freqs ** 3)
var_hd = (2 / (n * (n - 1))) * (2 * (n - 2) * (sum_p3 - sum_p2**2) + sum_p2 - sum_p2**2)
sd_hd = np.sqrt(max(0, var_hd))

print("=" * 52)
print("QC Filter: missing <= 6  AND  het <= 11")
print("=" * 52)
print(f"Retained Isolates (n):        {n} (of {len(samples)})")
print(f"Total Polymorphic Sites:      {n_snps}")
print(f"Number of Haplotypes (h):     {num_haplotypes}")
print(f"Haplotype Diversity (Hd):     {hd:.4f} ± {sd_hd:.4f}")
print("=" * 52)

print("\nHaplotype Frequency Breakdown:")
sorted_indices = np.argsort(-counts)
for rank, idx in enumerate(sorted_indices, 1):
    c = counts[idx]
    pct = (c / n) * 100
    print(f"  H{rank:<2}: {c:>3} isolates ({pct:>6.2f}%)")
EOF


################################################################################
# SUBSCRIPT 9: Variant Allele Frequency & Functional Annotation Table
# Description: Computes alternative/reference allele frequencies and missingness
#              rates per variant, parses ANN or BCSQ annotations from the VCF,
#              writes an annotated TSV table, and prints the top 20 variants by
#              alternative allele frequency.
################################################################################

python3 << 'EOF'
import allel
import numpy as np
import pandas as pd
import gzip

vcf_path = "/mnt/storage9/amemon/knowlesi/P47/NEW/P47_at_least_one_homalt.vcf.gz"
output_path = "/mnt/storage9/amemon/knowlesi/P47/NEW/snp_frequencies_annotated.tsv"

# 1. Load callset
callset = allel.read_vcf(
    vcf_path,
    fields=['variants/CHROM', 'variants/POS', 'variants/REF', 'variants/ALT', 'calldata/GT']
)

chrom = callset['variants/CHROM']
pos = callset['variants/POS']
ref = callset['variants/REF']
alt = callset['variants/ALT'][:, 0]
gt = allel.GenotypeArray(callset['calldata/GT'])

total_samples = gt.shape[1]

# 2. Compute Allele Counts & Frequencies
ac = gt.count_alleles(max_allele=1)
ref_counts = ac[:, 0]
alt_counts = ac[:, 1]
total_called = ref_counts + alt_counts

aaf = np.where(total_called > 0, alt_counts / total_called, 0.0)
ref_freq = np.where(total_called > 0, ref_counts / total_called, 0.0)
missing_rate = np.sum(gt.is_missing(), axis=1) / total_samples

# 3. Parse Functional Annotations (ANN / BCSQ / CSQ) from VCF Header/Body
annotations = {}
with gzip.open(vcf_path, 'rt') as f:
    for line in f:
        if line.startswith('#'):
            continue
        parts = line.strip().split('\t')
        c, p, r, a = parts[0], int(parts[1]), parts[3], parts[4].split(',')[0]
        info = parts[7]
        
        consequence = "unknown"
        aa_change = "NA"
        
        # Check standard SnpEff/VEP 'ANN' field
        if "ANN=" in info:
            ann_field = [x for x in info.split(';') if x.startswith("ANN=")][0][4:]
            first_trans = ann_field.split(',')[0].split('|')
            if len(first_trans) > 10:
                consequence = first_trans[1]      # e.g., missense_variant, synonymous_variant
                aa_change = first_trans[10]       # e.g., p.Ser24Gly or p.S24G
        # Check bcftools csq 'BCSQ' field
        elif "BCSQ=" in info:
            csq_field = [x for x in info.split(';') if x.startswith("BCSQ=")][0][5:]
            first_trans = csq_field.split(',')[0].split('|')
            if len(first_trans) > 5:
                consequence = first_trans[0]
                aa_change = first_trans[5]
                
        # Simplify classification
        if "missense" in consequence.lower() or "nonsynonymous" in consequence.lower():
            mut_type = "missense"
        elif "synonymous" in consequence.lower():
            mut_type = "synonymous"
        else:
            mut_type = consequence
            
        annotations[(c, p, r, a)] = (aa_change, mut_type)

# 4. Compile into DataFrame
aa_list = []
type_list = []
for c, p, r, a in zip(chrom, pos, ref, alt):
    aa, mtype = annotations.get((c, p, r, a), ("NA", "unknown"))
    aa_list.append(aa)
    type_list.append(mtype)

df = pd.DataFrame({
    'CHROM': chrom,
    'POS': pos,
    'REF': ref,
    'ALT': alt,
    'DNA_MUTATION': [f"{r}{p}{a}" for r, p, a in zip(ref, pos, alt)],
    'AA_CHANGE': aa_list,
    'CONSEQUENCE': type_list,
    'ALT_COUNT': alt_counts,
    'TOTAL_CALLED': total_called,
    'ALT_FREQ': np.round(aaf, 4),
    'REF_FREQ': np.round(ref_freq, 4),
    'MISSING_RATE': np.round(missing_rate, 4)
})

# Save output
df.to_csv(output_path, sep="\t", index=False)

print(f"Results written to: {output_path}\n")
print(df[['DNA_MUTATION', 'AA_CHANGE', 'CONSEQUENCE', 'ALT_COUNT', 'TOTAL_CALLED', 'ALT_FREQ', 'MISSING_RATE']]
      .sort_values(by='ALT_FREQ', ascending=False)
      .head(20)
      .to_string(index=False))
EOF


################################################################################
# SUBSCRIPT 10: Sort SNP Frequency TSV & High-Frequency SNP Haplotypes Placeholder
# Description: Locates the ALT_FREQ or AF column in snp_frequencies_alt.tsv,
#              sorts rows numerically descending while keeping the header,
#              displays the top 20 entries formatted as columns, and marks the
#              placeholder section for high-frequency SNP haplotypes.
################################################################################

# Find the column index for ALT_FREQ or AF and sort descending numerically
tsv_path="/mnt/storage9/amemon/knowlesi/P47/NEW/snp_frequencies_alt.tsv"

col=$(head -n 1 "$tsv_path" | tr '\t' '\n' | grep -n -E "^(ALT_FREQ|AF)$" | cut -d: -f1)

(head -n 1 "$tsv_path" && tail -n +2 "$tsv_path" | sort -t$'\t' -k${col},${col}nr) \
    > /mnt/storage9/amemon/knowlesi/P47/NEW/snp_frequencies_alt_sorted.tsv

# Preview the header and top 20 sorted rows
head -n 21 /mnt/storage9/amemon/knowlesi/P47/NEW/snp_frequencies_alt_sorted.tsv | column -t

### haplotypes with high freq snps