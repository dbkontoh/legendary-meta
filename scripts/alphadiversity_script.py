# -*- coding: utf-8 -*-
"""
Created on Wed May 14 05:08:59 2025

@author: dbkontoh
"""

import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu
from skbio.diversity.alpha import shannon, simpson

# === File paths ===
abund_path = r"C:\Users\dbkontoh.RP0032302SCHQW3\Downloads\taxonomicdata_csvfiles_GenXproject\metagenomics_sarscov2project_files\raw_cleaned data_species abundnace2.xlsx"
viral_path = r"C:\Users\dbkontoh.RP0032302SCHQW3\Downloads\taxonomicdata_csvfiles_GenXproject\metagenomics_sarscov2project_files\Updated_Extracted_SARS-CoV-2_Viral_Load_Table.csv"
output_dir = r"C:\Users\dbkontoh.RP0032302SCHQW3\Downloads\taxonomicdata_csvfiles_GenXproject\metagenomics_sarscov2project_files\PASTE_YOUR_OUTPUT_FOLDER_PATH_HERE"

# === Load abundance table ===
df = pd.read_excel(abund_path)
df.rename(columns={df.columns[0]: "Species"}, inplace=True)
df.set_index("Species", inplace=True)
df = df.T.fillna(0)  # samples x species

# === Load viral load data ===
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

# === Calculate diversity indices ===
shannon_div = df.apply(shannon, axis=1)
simpson_div = df.apply(simpson, axis=1)

# === Group by median viral load ===
median_val = viral_df['log10_viral_load'].median()
group = viral_df['log10_viral_load'] > median_val

# === Statistical tests ===
shannon_p = mannwhitneyu(shannon_div[group], shannon_div[~group])[1]
simpson_p = mannwhitneyu(simpson_div[group], simpson_div[~group])[1]

# === Export results ===
alpha_df = pd.DataFrame({
    'Sample': df.index,
    'Shannon': shannon_div.values,
    'Simpson': simpson_div.values,
    'log10_Viral_Load': viral_df['log10_viral_load'].values,
    'Group': ['High' if x else 'Low' for x in group]
})
alpha_df.to_excel(output_dir + r"\Alpha_Diversity_Results.xlsx", index=False)

print("✅ Alpha diversity analysis complete.")
print("Shannon p-value:", shannon_p)
print("Simpson p-value:", simpson_p)








