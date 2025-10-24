# -*- coding: utf-8 -*-
"""
Created on Wed May 14 05:10:44 2025

@author: dbkontoh
"""

import pandas as pd
import numpy as np
from skbio.diversity import beta_diversity
from skbio.stats.ordination import pcoa
from skbio.stats.distance import permanova
import matplotlib.pyplot as plt
import seaborn as sns

# === File paths ===
abund_path = r"C:\Users\dbkontoh.RP0032302SCHQW3\Downloads\taxonomicdata_csvfiles_GenXproject\metagenomics_sarscov2project_files\raw_cleaned data_species abundnace2.xlsx"
viral_path = r"C:\Users\dbkontoh.RP0032302SCHQW3\Downloads\taxonomicdata_csvfiles_GenXproject\metagenomics_sarscov2project_files\Updated_Extracted_SARS-CoV-2_Viral_Load_Table.csv"
output_dir = r"C:\Users\dbkontoh.RP0032302SCHQW3\Downloads\taxonomicdata_csvfiles_GenXproject\metagenomics_sarscov2project_files\PASTE_YOUR_OUTPUT_FOLDER_PATH_HERE"

# === Load data ===
df = pd.read_excel(abund_path)
df.rename(columns={df.columns[0]: "Species"}, inplace=True)
df.set_index("Species", inplace=True)
df = df.T.fillna(0)

viral_df = pd.read_csv(viral_path)
sample_name_map = {
    'HAL_03_23_2021': 'HAL_03_23_2021',
    'HAL_04_13_2021': 'HAL_04_13_2021',
    'HAL_08_13_2021': 'HAL_08_17_2021',
    'HAL_08_25_2021': 'HAL_08_25_2021',
    'HAL_01_06_2022': 'HAL_01_06_2022',
    'HAL_01_11_2022': 'HAL_01_11_2022',
    'HAL_08_24_2022': 'HAL_08_24_2022',
    'HAL_11_28_2022': 'HAL_11_28_2022',
    'HAL_01_29_2023': 'HAL_01_24_2023',
    'HAL_04_17_2023': 'HAL_04_17_2023'
}
reverse_map = {v: k for k, v in sample_name_map.items()}
viral_df['Mapped_Sample'] = viral_df['Sample'].map(reverse_map)
viral_df = viral_df.set_index('Mapped_Sample').loc[df.index]
viral_df['log10_viral_load'] = np.log10(viral_df['SARS_CoV2_Load'] + 1)
viral_df['Group'] = ['High' if x > viral_df['log10_viral_load'].median() else 'Low' for x in viral_df['log10_viral_load']]

# === Beta diversity ===
bc_matrix = beta_diversity("braycurtis", df, ids=df.index)
pcoa_results = pcoa(bc_matrix)
pcoa_df = pcoa_results.samples
pcoa_df['Group'] = viral_df['Group'].values

# === PERMANOVA ===
permanova_result = permanova(bc_matrix, viral_df, column='Group')

# === Plot PCoA ===
plt.figure(figsize=(8,6))
sns.scatterplot(data=pcoa_df, x='PC1', y='PC2', hue='Group', s=100, edgecolor='k')
plt.title(f"PCoA (Bray-Curtis) - PERMANOVA p = {permanova_result['p-value']:.3f}")
plt.xlabel(f"PC1 ({pcoa_results.proportion_explained[0]*100:.1f}%)")
plt.ylabel(f"PC2 ({pcoa_results.proportion_explained[1]*100:.1f}%)")
plt.tight_layout()
plt.savefig(output_dir + r"\PCoA_BrayCurtis_ViralLoad.png", dpi=300)

print("✅ Beta diversity analysis complete.")
print("PERMANOVA results:")
print(permanova_result)
