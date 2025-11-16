#!/usr/bin/env python
# coding: utf-8

# In[50]:


def dna_to_protein(dna):
    """
    Translate a DNA sequence into a protein sequence.
    Non-standard bases are ignored; incomplete final codons are skipped.
    """

    # Standard genetic code
    codon_table = {
        "ATA":"I","ATC":"I","ATT":"I","ATG":"M",
        "ACA":"T","ACC":"T","ACG":"T","ACT":"T",
        "AAC":"N","AAT":"N","AAA":"K","AAG":"K",
        "AGC":"S","AGT":"S","AGA":"R","AGG":"R",
        "CTA":"L","CTC":"L","CTG":"L","CTT":"L",
        "CCA":"P","CCC":"P","CCG":"P","CCT":"P",
        "CAC":"H","CAT":"H","CAA":"Q","CAG":"Q",
        "CGA":"R","CGC":"R","CGG":"R","CGT":"R",
        "GTA":"V","GTC":"V","GTG":"V","GTT":"V",
        "GCA":"A","GCC":"A","GCG":"A","GCT":"A",
        "GAC":"D","GAT":"D","GAA":"E","GAG":"E",
        "GGA":"G","GGC":"G","GGG":"G","GGT":"G",
        "TCA":"S","TCC":"S","TCG":"S","TCT":"S",
        "TTC":"F","TTT":"F","TTA":"L","TTG":"L",
        "TAC":"Y","TAT":"Y","TAA":"*","TAG":"*",
        "TGC":"C","TGT":"C","TGA":"*","TGG":"W"
    }

    protein = ""
    dna = dna.upper()

    # Translate in codons of 3
    for i in range(0, len(dna), 3):
        codon = dna[i:i+3]
        if len(codon) < 3:
            break  # ignore incomplete codon
        aa = codon_table.get(codon, "")
        if aa == "*":  # stop codon
            break
        protein += aa

    return protein

dnaseq = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"
print(dna_to_protein(dnaseq))


# In[24]:


def hamming_distance(a, b, pad_char="_"):
    """
    Calculate the Hamming distance between two strings.
    If lengths differ, the shorter one is padded with `pad_char`.
    """

    # Pad the shorter string
    max_len = max(len(a), len(b))
    a = a.ljust(max_len, pad_char)
    b = b.ljust(max_len, pad_char)

    # Count differing characters
    distance = sum(1 for x, y in zip(a, b) if x != y)
    return distance


# Example using your usernames
slack = "rajeefa"
twitter = "rajeefa_rasheed"

print("Hamming distance =", hamming_distance(slack, twitter))


# In[28]:


import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# -----------------------------
# Load normalized gene expression data
# -----------------------------
data_source = "https://raw.githubusercontent.com/HackBio-Internship/2025_project_collection/refs/heads/main/Python/Dataset/hbr_uhr_top_deg_normalized_counts.csv"

df = pd.read_csv(data_source)

# -----------------------------
# Set gene column as index
# -----------------------------
df = df.set_index(df.columns[0])

# -----------------------------
# Plot clustered heatmap
# -----------------------------
sns.set(font_scale=1.0)

sns.clustermap(
    df,
    cmap="Blues",         # Color gradient
    linewidths=0.3,
    figsize=(12, 10),
    xticklabels=True,
    yticklabels=True
)

plt.show()


# In[48]:


import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.patches as mpatches

# Load dataset
data_source = "https://raw.githubusercontent.com/HackBio-Internship/2025_project_collection/refs/heads/main/Python/Dataset/hbr_uhr_deg_chr22_with_significance.csv"
df = pd.read_csv(data_source)

# Column names
log2fc_col = "log2FoldChange"
padj_col = "-log10PAdj"
sig_col = "significance"

# Color palette
palette = {
    "down": "#1f77b4",   # blue
    "ns": "#ff7f0e",     # orange
    "up": "#2ca02c"      # green
}

sns.set_style("white")  # clean minimal style

plt.figure(figsize=(4, 4), dpi=150)

# Seaborn scatterplot
sns.scatterplot(
    data=df,
    x=log2fc_col,
    y=padj_col,
    hue=sig_col,
    palette=palette,
    s=20,                
    edgecolor=None,
    alpha=0.9,
    legend=False         
)

# Vertical dashed lines at ±1
plt.axvline(x=-1, linestyle="--", color="gray", linewidth=1)
plt.axvline(x=1, linestyle="--", color="gray", linewidth=1)

# Horizontal dashed baseline
plt.axhline(y=0, linestyle="--", color="gray", linewidth=1)

# Labels matching example
plt.xlabel("log2FoldChange", fontsize=10)
plt.ylabel("-log10PAdj", fontsize=10)

# Manual legend (matches example exactly)
legend_items = [
    mpatches.Patch(color="#1f77b4", label="down"),
    mpatches.Patch(color="#ff7f0e", label="ns"),
    mpatches.Patch(color="#2ca02c", label="up")
]

plt.legend(
    handles=legend_items,
    title="significance",
    title_fontsize=9,
    fontsize=8,
    loc="upper right",
    frameon=True
)

plt.tight_layout()
plt.show()


# In[56]:


import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from scipy.stats import pearsonr
import numpy as np

# -----------------------------
# Load dataset
# -----------------------------
url = "https://raw.githubusercontent.com/HackBio-Internship/2025_project_collection/refs/heads/main/Python/Dataset/data-3.csv"
df = pd.read_csv(url)

# -----------------------------
# Part c: Scatter Plot (radius vs texture)
# -----------------------------
plt.figure(figsize=(6,5))
sns.scatterplot(data=df, x='radius_mean', y='texture_mean', hue='diagnosis', palette={'M':'#1f77b4','B':'#ff7f0e'})
plt.title('c. Scatter Plot: Texture vs Radius')
plt.xlabel('radius_mean')
plt.ylabel('texture_mean')
plt.legend(title='diagnosis')
plt.tight_layout()
plt.show()

# -----------------------------
# Part d: Correlation Heatmap using scipy
# -----------------------------
features = ['radius_mean', 'texture_mean', 'perimeter_mean', 'area_mean', 'smoothness_mean', 'compactness_mean']
corr_matrix = pd.DataFrame(index=features, columns=features, dtype=float)

for f1 in features:
    for f2 in features:
        corr, _ = pearsonr(df[f1], df[f2])
        corr_matrix.loc[f1, f2] = corr

plt.figure(figsize=(6,5))
sns.heatmap(corr_matrix.astype(float), annot=True, cmap='Blues', fmt=".2f")
plt.title('d. Correlation Heatmap')
plt.tight_layout()
plt.show()

# -----------------------------
# Part e: Scatter Plot (smoothness vs compactness)
# -----------------------------
plt.figure(figsize=(6,5))
sns.scatterplot(data=df, x='smoothness_mean', y='compactness_mean', hue='diagnosis', palette={'M':'#1f77b4','B':'#ff7f0e'})
plt.title('e. Scatter Plot: Compactness vs Smoothness')
plt.xlabel('smoothness_mean')
plt.ylabel('compactness_mean')
plt.grid(True)
plt.legend(title='diagnosis')
plt.tight_layout()
plt.show()

# -----------------------------
# Part f: Density Plot (area distribution)
# -----------------------------
plt.figure(figsize=(6,5))
sns.kdeplot(df[df['diagnosis']=='M']['area_mean'], label='M', fill=True, color='#1f77b4')
sns.kdeplot(df[df['diagnosis']=='B']['area_mean'], label='B', fill=True, color='#ff7f0e')
plt.title('f. Density Plot of Area Mean by Diagnosis')
plt.xlabel('area_mean')
plt.ylabel('Density')
plt.legend(title='diagnosis')
plt.tight_layout()
plt.show()


# In[ ]:




