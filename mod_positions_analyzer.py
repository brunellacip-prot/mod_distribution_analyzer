"""
MaxQuant Modification Position Distribution Analysis
====================================================

This script analyzes the spatial distribution of post-translational modifications 
along protein sequences using MaxQuant evidence files.

Version: 1.0
"""

# ============================================================================
# IMPORT LIBRARIES
# ============================================================================

import pandas as pd 
import numpy as np
import re
import os
from collections import Counter

print("=" * 70)
print("MaxQuant Modification Position Distribution Analysis")
print("=" * 70)


# ============================================================================
# CONFIGURATION - USER INPUT PARAMETERS
# ============================================================================

print("\n📋 STEP 1: Loading Configuration Parameters")
print("-" * 70)

# File paths
evidence_file = "evidence_test.txt"
output_dir = "results_directory"
config_file = "Input_mod_positions_MQ.xlsx"

# Target amino acids (modify based on your analysis)
target_aa = ["N", "Q", "M", "S", "T"]

print(f"✓ Evidence file: {evidence_file}")
print(f"✓ Output directory: {output_dir}")
print(f"✓ Configuration file: {config_file}")
print(f"✓ Target amino acids: {target_aa}")


# ============================================================================
# STEP 1: LOAD INPUT FILES
# ============================================================================

print("\n📂 STEP 2: Loading Input Files")
print("-" * 70)

# Load MaxQuant evidence file
def load_evidence_file(file_path):
    """Load MaxQuant evidence file - supports both Excel (.xlsx) and Tab-delimited (.txt) formats"""
    file_extension = os.path.splitext(file_path)[1].lower()
    
    if file_extension == '.xlsx':
        df = pd.read_excel(file_path)
        print(f"  🔹 Excel file loaded successfully ({len(df)} rows)")
    elif file_extension == '.txt':
        df = pd.read_csv(file_path, sep='\t', low_memory=False)
        print(f"  🔹 TXT file loaded successfully ({len(df)} rows)")
    else:
        raise ValueError("Unsupported file format. Please use .xlsx or .txt files.")
    
    return df

evidence_df = load_evidence_file(evidence_file)

# Load configuration file
print(f"\n  Loading configuration from: {config_file}")
input_mod_file_MQ = pd.read_excel(config_file)

# Extract configuration parameters
uniprot_id = input_mod_file_MQ["uniprot_ids"].dropna().tolist()
protein_sequences = input_mod_file_MQ["protein_sequences"].dropna().tolist()
modification_labels = input_mod_file_MQ["modification_labels"].dropna().tolist()

print(f"  🔹 Loaded {len(uniprot_id)} UniProt IDs")
print(f"  🔹 Loaded {len(protein_sequences)} protein sequences")
print(f"  🔹 Loaded {len(modification_labels)} modification labels")


# ============================================================================
# STEP 2: EXTRACT UNIPROT IDs (if not provided)
# ============================================================================

print("\n🔍 STEP 3: Processing Protein Identifiers")
print("-" * 70)

def extract_uniprot_ids_from_proteins(df):
    """
    Extract UniProt IDs from the 'Proteins' column.
    Handles formats like 'sp|P81265|PIGR_BOVIN' and extracts 'P81265'
    """
    all_proteins = df['Proteins'].dropna().unique()
    uniprot_ids = set()
    
    for protein_entry in all_proteins:
        protein_list = str(protein_entry).split(';')
        
        for protein in protein_list:
            protein = protein.strip()
            
            # Pattern 1: sp|P81265|PIGR_BOVIN -> extract P81265
            if '|' in protein:
                parts = protein.split('|')
                if len(parts) >= 2:
                    potential_id = parts[1]
                    if len(potential_id) == 6 and potential_id[0].isalnum():
                        uniprot_ids.add(potential_id)
            else:
                # Pattern 2: Direct UniProt ID (P81265)
                if len(protein) == 6 and protein[0].isalnum():
                    uniprot_ids.add(protein)
    
    return sorted(list(uniprot_ids))

# If uniprot_id is empty, extract all UniProt IDs from the data
if not uniprot_id:
    uniprot_id = extract_uniprot_ids_from_proteins(evidence_df)
    print(f"  🔹 Extracted {len(uniprot_id)} UniProt IDs from evidence file")
    print(f"  🔹 Sample IDs: {uniprot_id[:5]}{'...' if len(uniprot_id) > 5 else ''}")
else:
    print(f"  🔹 Using {len(uniprot_id)} UniProt IDs from config file")
    print(f"  🔹 IDs: {uniprot_id}")

# Create protein dictionary
protein_dict = dict(zip(uniprot_id, protein_sequences))
print(f"  ✓ Created protein dictionary with {len(protein_dict)} entries")


# ============================================================================
# STEP 3: ADD PROTEIN INFORMATION TO DATAFRAME
# ============================================================================

print("\n🔗 STEP 4: Mapping Protein Sequences to Peptides")
print("-" * 70)

def add_protein_columns(df, protein_dict, verbose=True):
    """
    Add protein-related columns to the DataFrame:
    1. Sample Group: Extract from 'Experiment' column
    2. Protein_ID: Extract from 'Proteins' column
    3. Protein sequence: Map from protein_dict
    """
    df_copy = df.copy()
    
    if verbose:
        print(f"  Starting with {len(df_copy)} rows")
    
    # Extract Sample Group from Experiment column (remove _REP suffix)
    df_copy['Sample Group'] = df_copy['Experiment'].str.replace(r'_REP.*$', '', regex=True)
    
    # Extract Protein_ID from Proteins column
    df_copy['Protein_ID'] = df_copy['Proteins'].astype(str)
    df_copy['Protein_ID'] = df_copy['Protein_ID'].str.split(';').str[0].str.strip()
    
    if verbose:
        unique_protein_ids = df_copy['Protein_ID'].nunique()
        print(f"  🔹 Found {unique_protein_ids} unique Protein IDs")
    
    # Map Protein_ID to protein sequences
    df_copy['Protein sequence'] = df_copy['Protein_ID'].map(protein_dict)
    
    if verbose:
        mapped_proteins = df_copy['Protein sequence'].notna().sum()
        unmapped_proteins = df_copy['Protein sequence'].isnull().sum()
        print(f"  🔹 Mapped sequences: {mapped_proteins} rows")
        print(f"  🔹 Unmapped sequences: {unmapped_proteins} rows")
        
        if unmapped_proteins > 0:
            unmapped_examples = df_copy[df_copy['Protein sequence'].isnull()]['Protein_ID'].unique()[:3]
            print(f"  ⚠️  Sample unmapped IDs: {unmapped_examples.tolist()}")
    
    # Filter out rows without protein sequences
    initial_count = len(df_copy)
    df_filtered = df_copy[df_copy['Protein sequence'].notna() & (df_copy['Protein sequence'] != '')]
    final_count = len(df_filtered)
    
    if verbose:
        print(f"  ✓ Filtering complete: {final_count} rows retained ({100*final_count/initial_count:.1f}%)")
    
    return df_filtered

evidence_df_with_sequences = add_protein_columns(evidence_df, protein_dict)


# ============================================================================
# STEP 4: FIND PEPTIDE POSITIONS IN PROTEIN SEQUENCES
# ============================================================================

print("\n📍 STEP 5: Finding Peptide Positions in Protein Sequences")
print("-" * 70)

def find_peptide_positions(df):
    """Find start and end positions of peptides within protein sequences"""
    df_copy = df.copy()
    
    def get_peptide_position(row):
        peptide = row['Sequence']
        protein = row['Protein sequence']
        
        if pd.isna(peptide) or pd.isna(protein):
            return None, None
        
        peptide = str(peptide).strip()
        protein = str(protein).strip()
        
        start_pos = protein.find(peptide)
        
        if start_pos != -1:
            start_pos += 1  # Convert to 1-indexed
            end_pos = start_pos + len(peptide) - 1
            return start_pos, end_pos
        else:
            return None, None
    
    positions = df_copy.apply(get_peptide_position, axis=1)
    df_copy['Start_Position'] = positions.apply(lambda x: x[0])
    df_copy['End_Position'] = positions.apply(lambda x: x[1])
    
    # Count successful mappings
    mapped_count = df_copy['Start_Position'].notna().sum()
    total_count = len(df_copy)
    
    print(f"  🔹 Successfully mapped {mapped_count}/{total_count} peptides ({100*mapped_count/total_count:.1f}%)")
    
    return df_copy

evidence_df_with_positions = find_peptide_positions(evidence_df_with_sequences)


# ============================================================================
# STEP 5: IDENTIFY MODIFICATION POSITIONS IN PEPTIDES
# ============================================================================

print("\n🎯 STEP 6: Identifying Modification Positions")
print("-" * 70)

def find_modification_positions_detailed(df, modification_labels, max_modifications=10, 
                                       report_stats=True, include_modification_type=True):
    """
    Find positions and types of modifications within peptides.
    Returns positions relative to the amino acid sequence.
    """
    df_copy = df.copy()
    
    def find_all_modifications_with_types(sequence, mod_labels):
        if pd.isna(sequence):
            return []
        
        sequence = str(sequence)
        sequence_cleaned = sequence.lstrip('_')
        
        # Find all modifications and their positions
        modifications = []
        for mod_label in mod_labels:
            start = 0
            while True:
                pos = sequence_cleaned.find(mod_label, start)
                if pos == -1:
                    break
                modifications.append((pos, mod_label))
                start = pos + 1
        
        modifications.sort()
        
        # Calculate amino acid positions
        result_modifications = []
        for pos, mod_label in modifications:
            amino_acid_position = 0
            i = 0
            
            while i < pos:
                char = sequence_cleaned[i]
                is_in_modification = False
                
                for prev_pos, prev_mod in modifications:
                    if prev_pos < pos and prev_pos <= i < prev_pos + len(prev_mod):
                        if i == prev_pos:
                            amino_acid_position += 1
                        i = prev_pos + len(prev_mod)
                        is_in_modification = True
                        break
                
                if not is_in_modification:
                    if char.isalpha() and char != '_':
                        amino_acid_position += 1
                    i += 1
            
            result_modifications.append((amino_acid_position + 1, mod_label))
        
        return result_modifications
    
    # Find all modifications
    df_copy['_mod_details'] = df_copy['Modified sequence'].apply(
        lambda x: find_all_modifications_with_types(x, modification_labels)
    )
    
    # Create position columns
    for i in range(1, max_modifications + 1):
        ordinal = f"{i}{'st' if i == 1 else 'nd' if i == 2 else 'rd' if i == 3 else 'th'}"
        
        pos_col = f"{ordinal}_Modified_Position"
        df_copy[pos_col] = df_copy['_mod_details'].apply(
            lambda mods: mods[i-1][0] if len(mods) >= i else None
        )
        
        if include_modification_type:
            type_col = f"{ordinal}_Modification_Type"
            df_copy[type_col] = df_copy['_mod_details'].apply(
                lambda mods: mods[i-1][1] if len(mods) >= i else None
            )
    
    # Report statistics
    if report_stats:
        total_sequences = len(df_copy)
        sequences_with_mods = len(df_copy[df_copy['_mod_details'].apply(len) > 0])
        
        print(f"  📊 Modification Statistics:")
        print(f"     • Total sequences: {total_sequences}")
        print(f"     • Sequences with modifications: {sequences_with_mods} ({100*sequences_with_mods/total_sequences:.1f}%)")
        print(f"     • Sequences without modifications: {total_sequences - sequences_with_mods}")
        
        # Count by type
        all_mod_types = []
        for mod_list in df_copy['_mod_details']:
            for _, mod_type in mod_list:
                all_mod_types.append(mod_type)
        
        if all_mod_types:
            mod_counts = Counter(all_mod_types)
            print(f"\n  📈 Modification counts by type:")
            for mod, count in mod_counts.most_common():
                print(f"     • {mod}: {count}")
    
    df_copy = df_copy.drop('_mod_details', axis=1)
    return df_copy

evidence_df_with_mod_positions = find_modification_positions_detailed(
    evidence_df_with_positions, 
    modification_labels, 
    max_modifications=5,
    report_stats=True,
    include_modification_type=True
)


# ============================================================================
# STEP 6: CONVERT PEPTIDE POSITIONS TO PROTEIN POSITIONS
# ============================================================================

print("\n🔄 STEP 7: Converting Peptide Positions to Protein Positions")
print("-" * 70)

def calculate_protein_modification_positions(df, max_modifications=5):
    """
    Calculate actual positions of modifications in the protein sequence.
    Formula: Protein Position = (Start_Position + Peptide_Modified_Position) - 1
    """
    df_copy = df.copy()
    
    # Find all modification position columns
    mod_position_cols = []
    for i in range(1, max_modifications + 1):
        ordinal = f"{i}{'st' if i == 1 else 'nd' if i == 2 else 'rd' if i == 3 else 'th'}"
        col_name = f"{ordinal}_Modified_Position"
        if col_name in df_copy.columns:
            mod_position_cols.append(col_name)
    
    print(f"  🔹 Processing {len(mod_position_cols)} modification position columns")
    
    # Calculate protein positions
    for mod_col in mod_position_cols:
        protein_col = mod_col.replace('_Modified_Position', '_Modified_Position_in_Protein')
        
        def calculate_protein_position(row):
            start_pos = row.get('Start_Position')
            mod_pos = row.get(mod_col)
            
            if pd.notna(start_pos) and pd.notna(mod_pos):
                return int(start_pos) + int(mod_pos) - 1
            else:
                return None
        
        df_copy[protein_col] = df_copy.apply(calculate_protein_position, axis=1)
    
    print(f"  ✓ Protein positions calculated successfully")
    
    return df_copy

evidence_df_protein_positions = calculate_protein_modification_positions(
    evidence_df_with_mod_positions, 
    max_modifications=5
)


# ============================================================================
# STEP 7: CREATE NORMALIZED DATAFRAME WITH MS/MS COUNTS
# ============================================================================

print("\n📊 STEP 8: Creating Normalized Modification Dataset")
print("-" * 70)

# Detect modification columns
mod_pos_cols = sorted(
    [col for col in evidence_df_protein_positions.columns if "Modified" in col and "in_Protein" in col],
    key=lambda x: int(x[0])
)
mod_type_cols = sorted(
    [col for col in evidence_df_protein_positions.columns if "Modification_Type" in col],
    key=lambda x: int(x[0])
)

print(f"  🔹 Found {len(mod_pos_cols)} modification position columns")
print(f"  🔹 Found {len(mod_type_cols)} modification type columns")

# Check for MS/MS count column
ms_count_col = None
possible_ms_count_names = ["MS/MS count", "MS/MS Count", "MSMS count", "MSMS Count", "MS MS count"]

for name in possible_ms_count_names:
    if name in evidence_df_protein_positions.columns:
        ms_count_col = name
        break

if ms_count_col is None:
    raise ValueError("MS/MS count column not found in the dataframe")

print(f"  🔹 Using MS/MS count column: '{ms_count_col}'")

# Build normalized records
print(f"  🔄 Building normalized records...")
records = []

for _, row in evidence_df_protein_positions.iterrows():
    for i in range(len(mod_pos_cols)):
        mod_pos = row[mod_pos_cols[i]]
        mod_type = row[mod_type_cols[i]]

        if pd.notna(mod_pos):
            record = {
                "Sample Group": row["Sample Group"],
                "Experiment": row["Experiment"],
                "Modification_Index": f"{i+1}{'st' if i == 0 else 'nd' if i == 1 else 'rd' if i == 2 else 'th'}",
                ("Modification_Position", ""): mod_pos,
                ("Protein_ID", ""): row["Protein_ID"],
                ("Modification_Type", ""): mod_type,
                ("MS/MS_Count", ""): row[ms_count_col]
            }
            records.append(record)

df_normalized = pd.DataFrame(records)
df_normalized.set_index(["Sample Group", "Experiment", "Modification_Index"], inplace=True)
df_normalized.columns = pd.MultiIndex.from_tuples(df_normalized.columns)
df_normalized.sort_index(inplace=True)

print(f"  ✓ Created normalized dataset with {len(df_normalized)} modification records")


# ============================================================================
# STEP 8: ORGANIZE EXPERIMENTS BY SAMPLE GROUP
# ============================================================================

print("\n🗂️  STEP 9: Organizing Experiments by Sample Group")
print("-" * 70)

def read_and_sort_experiments(df):
    """Read and sort experiments in alphabetical order"""
    return sorted(df["Experiment"].unique())

def group_experiments_by_sample(experiments_list):
    """Group experiments by sample name (removes _REP suffix)"""
    from collections import defaultdict
    sample_groups = defaultdict(list)

    for exp in experiments_list:
        sample_name = exp.split('_REP')[0]
        sample_groups[sample_name].append(exp)
    
    return dict(sample_groups)

experiments_list = read_and_sort_experiments(evidence_df)
sample_groups = group_experiments_by_sample(experiments_list)

print(f"  🔹 Found {len(sample_groups)} sample groups:")
for group, replicates in sample_groups.items():
    print(f"     • {group}: {len(replicates)} replicates")


# ============================================================================
# STEP 9: FILTER AND ORDER BY SAMPLE GROUP AND PROTEIN
# ============================================================================

print("\n🔍 STEP 10: Filtering Data by Sample Groups and Proteins")
print("-" * 70)

def filter_and_order_by_sample_group_protein(df, sample_groups, uniprot_id):
    """Filter and order DataFrame by sample group and protein"""
    filtered_data = {}

    for group_name, replicates in sample_groups.items():
        replicate_pattern = '|'.join(re.escape(rep) for rep in replicates)

        for protein_id in uniprot_id:
            df_protein = df[df["Proteins"].str.contains(protein_id, na=False, regex=False)]

            if not df_protein.empty:
                df_filtered = df_protein[df_protein["Experiment"].str.contains(replicate_pattern, na=False, regex=True)]
                
                if not df_filtered.empty:
                    df_filtered = df_filtered.copy()
                    df_filtered['Sample_Group'] = group_name
                    df_filtered['Protein_ID'] = protein_id
                    filtered_data[(group_name, protein_id)] = df_filtered
                    
    if filtered_data:
        combined_df = pd.concat(filtered_data.values(), ignore_index=True)
        ordered_df = combined_df.sort_values(by=['Sample_Group', 'Protein_ID'], ascending=[True, True])
        ordered_df = ordered_df.reset_index(drop=True)
        
        print(f"  ✓ Filtered dataset: {len(ordered_df)} rows")
        print(f"  🔹 Sample groups: {ordered_df['Sample_Group'].nunique()}")
        print(f"  🔹 Proteins: {ordered_df['Protein_ID'].nunique()}")
        
        return ordered_df
    else:
        print("  ⚠️  No matching data found")
        return pd.DataFrame(columns=df.columns.tolist() + ['Sample_Group', 'Protein_ID'])

evidence_df_filtered = filter_and_order_by_sample_group_protein(
    evidence_df, 
    sample_groups,
    uniprot_id
)


# ============================================================================
# STEP 10: COMPUTE TARGETABLE SITES MATRIX
# ============================================================================

print("\n🎯 STEP 11: Computing Targetable Sites Matrix")
print("-" * 70)

def compute_targetable_sites_SP(df, target_aa, return_individual=False):
    """Compute targetable sites from MS/MS counts and amino acid counts"""
    MSMS_count = df["MS/MS count"]
    results = {}
    
    for aa in target_aa:
        target_aa_count = df["Sequence"].str.count(aa)
        product_target_aa_MSMS = target_aa_count * MSMS_count
        results[aa] = product_target_aa_MSMS.sum()
    
    if return_individual:
        return results
    else:
        return sum(results.values())

def create_matrix_targetable_sites_SP(df, target_aa, sample_groups=None, uniprot_id=None):
    """Create matrix of targetable sites with experiments as rows and proteins/amino acids as columns"""
    results = {}
    
    for sample_group, experiments in sample_groups.items():
        for experiment in experiments:
            exp_data = df[df['Experiment'].str.contains(experiment, na=False)]
            if exp_data.empty:
                continue
                
            for protein_id in uniprot_id:
                filtered_df = df[
                    (df['Sample_Group'] == sample_group) & 
                    (df['Experiment'].str.contains(experiment, na=False)) &
                    (df['Protein_ID'] == protein_id)
                ]
                
                if not filtered_df.empty:
                    aa_results = compute_targetable_sites_SP(filtered_df, target_aa, return_individual=True)
                    for aa, value in aa_results.items():
                        results[(experiment, sample_group, protein_id, aa)] = value
                else:
                    for aa in target_aa:
                        results[(experiment, sample_group, protein_id, aa)] = 0
    
    if not results:
        print("  ⚠️  No data found for the specified combinations")
        return pd.DataFrame()
    
    # Build matrix structure
    exp_sample_combinations = sorted(list(set((exp, sg) for (exp, sg, _, _) in results)))
    column_combinations = [(pid, aa) for pid in sorted(uniprot_id) for aa in sorted(target_aa)]
    
    data_matrix = []
    row_indices = []
    
    for exp, sample_group in exp_sample_combinations:
        row_indices.append((exp, sample_group))
        row_data = [results.get((exp, sample_group, pid, aa), 0) for pid, aa in column_combinations]
        data_matrix.append(row_data)
    
    row_multi_index = pd.MultiIndex.from_tuples(row_indices, names=['Experiment', 'Sample_Group'])
    col_multi_index = pd.MultiIndex.from_tuples(column_combinations, names=['Protein_ID', 'Target_Amino_Acid'])
    
    result_df = pd.DataFrame(data_matrix, index=row_multi_index, columns=col_multi_index)
    
    print(f"  ✓ Targetable sites matrix created")
    print(f"  🔹 Matrix shape: {result_df.shape[0]} rows × {result_df.shape[1]} columns")
    
    return result_df

matrix_targetable_sites = create_matrix_targetable_sites_SP(
    evidence_df_filtered, 
    target_aa,
    sample_groups=sample_groups,
    uniprot_id=uniprot_id
)


# ============================================================================
# STEP 11: COMPUTE MODIFICATION FREQUENCIES WITH STATISTICS
# ============================================================================

print("\n📈 STEP 12: Computing Modification Frequencies and Statistics")
print("-" * 70)

def compute_modification_frequencies_with_stats(df_mods, matrix_targetable_sites):
    """
    Compute mean, std, and SEM of modification frequencies.
    Excludes positions seen in only one experiment.
    Computes ratio of frequency to targetable sites.
    """
    
    # Flatten MultiIndex columns if needed
    df_flat = df_mods.copy()
    if isinstance(df_flat.columns, pd.MultiIndex):
        df_flat.columns = [col[0] if isinstance(col, tuple) else col for col in df_flat.columns]
    
    df_flat = df_flat.reset_index()
    
    # Find MS/MS count column
    ms_count_column = None
    possible_names = ["MS/MS count", "MS/MS Count", "MSMS count", "MSMS Count", "MS MS count", "MS/MS_Count"]
    
    for name in possible_names:
        if name in df_flat.columns:
            ms_count_column = name
            break
    
    if ms_count_column is None:
        raise ValueError(f"MS/MS count column not found. Available: {df_flat.columns.tolist()}")
    
    print(f"  🔹 Using column: '{ms_count_column}'")
    
    # Group and compute frequencies
    freq_df = df_flat.groupby(
        ["Sample Group", "Experiment", "Protein_ID", "Modification_Type", "Modification_Position"]
    )[ms_count_column].sum().reset_index(name="Frequency")
    
    group_cols = ["Sample Group", "Protein_ID", "Modification_Type", "Modification_Position"]
    
    # Count experiments per group
    exp_counts = freq_df.groupby(group_cols)["Experiment"].nunique()
    valid_keys = exp_counts[exp_counts >= 2].index
    
    filtered_df = freq_df.set_index(group_cols).loc[valid_keys].reset_index()
    
    print(f"  🔹 Positions before filtering: {freq_df[group_cols].drop_duplicates().shape[0]}")
    print(f"  🔹 Positions after filtering (≥2 experiments): {len(valid_keys)}")
    
    # Extract target amino acid from modification type
    filtered_df['Target_Amino_Acid'] = filtered_df['Modification_Type'].str.split('(').str[0]
    
    # Flatten targetable sites matrix
    matrix_flat = matrix_targetable_sites.copy()
    if isinstance(matrix_flat.index, pd.MultiIndex):
        matrix_flat = matrix_flat.reset_index()
    
    # Get targetable sites
    def get_targetable_sites(row):
        try:
            experiment = row['Experiment']
            protein_id = row['Protein_ID']
            target_aa = row['Target_Amino_Acid']
            
            mask = matrix_flat['Experiment'] == experiment
            
            if (protein_id, target_aa) in matrix_targetable_sites.columns and mask.any():
                value = matrix_flat.loc[mask, (protein_id, target_aa)].values
                if len(value) > 0:
                    return value[0]
            return np.nan
        except:
            return np.nan
    
    filtered_df['Targetable_Sites_Count'] = filtered_df.apply(get_targetable_sites, axis=1)
    
    matched_count = filtered_df['Targetable_Sites_Count'].notna().sum()
    total_count = len(filtered_df)
    print(f"  🔹 Targetable sites matched: {matched_count}/{total_count} ({100*matched_count/total_count:.1f}%)")
    
    # Compute frequency ratios
    filtered_df['Frequency_Ratio'] = filtered_df['Frequency'] / filtered_df['Targetable_Sites_Count']
    filtered_df['Frequency_Ratio'] = filtered_df['Frequency_Ratio'].replace([np.inf, -np.inf], np.nan)
    
    # Compute statistics for frequency
    summary_df = (
        filtered_df
        .groupby(group_cols)['Frequency']
        .agg([
            ('Mean_Frequency', 'mean'),
            ('Std_Dev', 'std'),
            ('SEM', lambda x: x.std(ddof=1) / np.sqrt(x.count()))
        ])
        .reset_index()
    )
    
    # Compute statistics for frequency ratio
    ratio_stats = (
        filtered_df
        .groupby(group_cols)['Frequency_Ratio']
        .agg([
            ('Mean_Frequency_Ratio', 'mean'),
            ('Std_Dev_Ratio', 'std'),
            ('SEM_Ratio', lambda x: x.std(ddof=1) / np.sqrt(x.count()))
        ])
        .reset_index()
    )
    
    # Get targetable sites counts
    targetable_counts = (
        filtered_df
        .groupby(group_cols)['Targetable_Sites_Count']
        .first()
        .reset_index()
    )
    
    # Merge all statistics
    summary_df = summary_df.merge(ratio_stats, on=group_cols, how='left')
    summary_df = summary_df.merge(targetable_counts, on=group_cols, how='left')
    
    print(f"  ✓ Statistics computed for {len(summary_df)} unique modification positions")
    
    return summary_df

df_modification_frequencies = compute_modification_frequencies_with_stats(
    df_normalized, 
    matrix_targetable_sites
)


# ============================================================================
# STEP 12: EXPORT RESULTS
# ============================================================================

print("\n💾 STEP 13: Exporting Results")
print("-" * 70)

# Create output directory if it doesn't exist
os.makedirs(output_dir, exist_ok=True)

output_file = os.path.join(output_dir, "df_average_counts_normalized.xlsx")

try:
    df_modification_frequencies.to_excel(output_file, index=False)
    print(f"  ✓ Results exported successfully!")
    print(f"  📁 File location: {output_file}")
    print(f"  📊 Total rows exported: {len(df_modification_frequencies)}")
    
    # Summary statistics
    print(f"\n  📈 Export Summary:")
    print(f"     • Sample groups: {df_modification_frequencies['Sample Group'].nunique()}")
    print(f"     • Proteins: {df_modification_frequencies['Protein_ID'].nunique()}")
    print(f"     • Modification types: {df_modification_frequencies['Modification_Type'].nunique()}")
    print(f"     • Unique positions: {df_modification_frequencies['Modification_Position'].nunique()}")
    
except Exception as e:
    print(f"  ❌ Error exporting results: {str(e)}")
    raise

print("✅ ANALYSIS COMPLETE!")