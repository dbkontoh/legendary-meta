# -*- coding: utf-8 -*-
"""
Created on Tue Apr 29 11:25:09 2025

@author: dbkontoh
"""

# ---------------------------------------------------------------------------
# CLR Normalization and Cleaning Script
# Author: Derrick B. Kontoh
# Description: This script performs data cleaning and CLR normalization
#              on microbial abundance data for SARS-CoV-2 wastewater samples.
# ---------------------------------------------------------------------------

import pandas as pd
import numpy as np
import os

# Step 0: Define input file path
input_file_path = r"C:\Users\dbkontoh.RP0032302SCHQW3\metagenomics_sarscov2project_files\ca-2021-2023_2024_11_25_02_26 copy.xlsx"

# Load dataset
df = pd.read_excel(input_file_path, header=0)
df.rename(columns={df.columns[0]: 'Species'}, inplace=True)
df = df.dropna(axis=1, how='all')  # Drop completely empty columns

# Identify sample columns (based on your structure)
sample_columns = df.columns[8:28]
sample_columns_to_use = list(sample_columns[:10])  # Use only first 10 valid samples

# Step 1: Extract abundance only
species_abundance_df = df[['Species'] + sample_columns_to_use]
species_only_abundance = species_abundance_df[sample_columns_to_use].copy()

# Step 2: Convert to numeric and fill NaNs
species_only_abundance = species_only_abundance.apply(pd.to_numeric, errors='coerce').fillna(1e-6)

# Step 3: Remove species (rows) where all values are near-zero or zero
species_only_abundance = species_only_abundance[~(species_only_abundance <= 1e-6).all(axis=1)]

# Step 4: Define CLR transformation function
def clr_transformation(df):
    df = df.replace(0, 1e-6)
    log_df = np.log(df)
    geometric_mean = np.exp(log_df.mean(axis=1))
    clr_df = log_df.subtract(np.log(geometric_mean), axis=0)
    return clr_df

# Step 5: Apply CLR transformation
clr_df = clr_transformation(species_only_abundance)

# Step 6: Remove rows with inf or NaN (if any remain)
clr_df.replace([np.inf, -np.inf], np.nan, inplace=True)
clr_df.dropna(inplace=True)

# Step 7: Add back the species names
clr_df.insert(0, 'Species', species_abundance_df['Species'].loc[clr_df.index])

output_dir = 'C:/Users/dbkontoh.RP0032302SCHQW3/metagenomics_sarscov2project_files'
os.makedirs(output_dir, exist_ok=True)  # Ensure folder exists
output_file_path = os.path.join(output_dir, 'CLR_Normalized_CLEAN2.xlsx')

clr_df.to_excel(output_file_path, index=False)

# Confirmation
print("Clean CLR-normalized data saved to:")
print(output_file_path)
print(" Table shape:", clr_df.shape)
