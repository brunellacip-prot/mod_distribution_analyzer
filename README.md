# MaxQuant Modification Position Distribution Analysis - User Guide

## Overview

This script analyzes MaxQuant evidence files to map and quantify chemical modifications along protein sequences. It provides position-specific modification frequencies normalized by targetable sites.

### What This Script Does

- **Maps modifications to protein positions**: Identifies exactly where each modification occurs
- **Calculates frequencies**: Counts how often each position is modified (weighted by MS/MS counts)
- **Normalizes by targetable sites**: Adjusts frequencies relative to amino acid abundance
- **Provides statistics**: Computes mean, standard deviation, and SEM across replicates
- **Filters quality data**: Excludes single-replicate observations for statistical validity

---

## Quick Start Guide

### Prerequisites

```bash
pip install pandas numpy matplotlib seaborn openpyxl
```

### Input Files Needed

1. **Evidence file** (`evidence_test.txt` or `.xlsx`) - MaxQuant output
2. **Configuration file** (`Input_mod_positions_MQ.xlsx`) - Your analysis parameters

### Basic Workflow

```text
1. Configure file paths in script
2. Prepare configuration Excel file
3. Run the script
4. Review output Excel file
5. Visualize results
```

---

## Detailed Setup Instructions

### Step 1: Configure File Paths

Edit these lines at the top of the script:

```python
evidence_file = "evidence_test.txt"        # Your MaxQuant evidence file
output_dir = "results_directory"           # Where to save results
config_file = "Input_mod_positions_MQ.xlsx"  # Your configuration file
target_aa = ["N", "Q", "M", "S", "T"]      # Amino acids that can be modified
```

### Step 2: Prepare Configuration File

Create an Excel file named `Input_mod_positions_MQ.xlsx` with these columns:

#### Column Structure

| uniprot_ids | protein_sequences | modification_labels |
|-------------|------------------|---------------------|
| P02662 | RELEELNVPGEIVE... | N(Deamidation (NQ)) |
| P02662 | RELEELNVPGEIVE... | Q(Deamidation (NQ)) |
| P02663 | MKLLILTCLVAVAL... | M(Oxidation (M)) |
| P02666 | RELEELNVPGEIVE... | S(Phospho (ST)) |

#### Important Notes

- **One row per modification type per protein**
- UniProt IDs must match your evidence file format
- Protein sequences must be complete and accurate
- Modification labels must exactly match MaxQuant's format
- Leave `uniprot_ids` column empty to analyze all proteins

#### Example Configuration

For analyzing deamidation in β-casein:

| uniprot_ids | protein_sequences | modification_labels |
|-------------|------------------|---------------------|
| P02662 | RELEELNVPGEIVESLSSSEESITR... | N(Deamidation (NQ)) |
| P02662 | RELEELNVPGEIVESLSSSEESITR... | Q(Deamidation (NQ)) |

### Step 3: Verify Experiment Names

Your experiments must follow this naming pattern:

```text
SAMPLE_NAME_REP1
SAMPLE_NAME_REP2
SAMPLE_NAME_REP3
```

**Examples**:

- ✅ `FRESH_REP1`, `FRESH_REP2`, `FRESH_REP3`
- ✅ `AGED_REP1`, `AGED_REP2`
- ❌ `FRESH-1`, `FRESH-2` (wrong separator)
- ❌ `FRESH_1`, `FRESH_2` (missing REP)

---

## Understanding the Script Workflow

### STEP 1-2: Loading Data

```text
📋 Loading Configuration Parameters
📂 Loading Input Files
```

- Reads evidence file (supports .txt and .xlsx)
- Loads configuration parameters
- Validates file formats

### STEP 3: Processing Protein IDs

```text
🔍 Processing Protein Identifiers
```

- Extracts UniProt IDs from evidence file
- Handles different protein ID formats:
  - `sp|P02662|CASB_BOVIN` → extracts `P02662`
  - `P02662` → uses directly
- Creates protein sequence dictionary

### STEP 4: Mapping Sequences

```text
🔗 Mapping Protein Sequences to Peptides
```

- Adds `Sample Group` column (removes `_REP` suffix)
- Adds `Protein_ID` column
- Maps protein sequences to peptides
- Filters out unmapped peptides

**Console Output Example**:

```text
  Starting with 45000 rows
  🔹 Found 4 unique Protein IDs
  🔹 Mapped sequences: 38500 rows
  🔹 Unmapped sequences: 6500 rows
  ✓ Filtering complete: 38500 rows retained (85.6%)
```

### STEP 5: Finding Peptide Positions

```text
📍 Finding Peptide Positions in Protein Sequences
```

Locates each peptide within its protein sequence:

```text
Protein: MKLLILTCLVAVALARPKHPIKHQGLPQE...
Peptide:         VAVALARPK
         Start position: 10
         End position: 18
```

**Console Output Example**:

```text
  🔹 Successfully mapped 38200/38500 peptides (99.2%)
```

### STEP 6: Identifying Modifications

```text
🎯 Identifying Modification Positions
```

Extracts modification positions from `Modified sequence` column:

```text
Modified Sequence: _KYKVPQ(Deamidation (NQ))LEIVPN(Deamidation (NQ))SAEER_

Detected:
- Position 6: Q(Deamidation (NQ))
- Position 12: N(Deamidation (NQ))
```

**Console Output Example**:

```text
  📊 Modification Statistics:
     • Total sequences: 38200
     • Sequences with modifications: 12450 (32.6%)
     • Sequences without modifications: 25750

  📈 Modification counts by type:
     • N(Deamidation (NQ)): 8920
     • Q(Deamidation (NQ)): 3530
```

### STEP 7: Converting to Protein Positions

```text
🔄 Converting Peptide Positions to Protein Positions
```

Calculates absolute positions in protein sequence:

```text
Peptide starts at position 50 in protein
Modification at peptide position 6
→ Protein position = 50 + 6 - 1 = 55
```

### STEP 8: Creating Normalized Dataset

```text
📊 Creating Normalized Modification Dataset
```

Reorganizes data with one row per modification occurrence, including MS/MS counts for weighting.

### STEP 9-10: Organizing and Filtering

```text
🗂️  Organizing Experiments by Sample Group
🔍 Filtering Data by Sample Groups and Proteins
```

Groups experiments by sample name and filters data for target proteins.

**Console Output Example**:

```text
  🔹 Found 2 sample groups:
     • FRESH: 3 replicates
     • AGED: 3 replicates

  ✓ Filtered dataset: 35800 rows
  🔹 Sample groups: 2
  🔹 Proteins: 4
```

### STEP 11: Computing Targetable Sites

```text
🎯 Computing Targetable Sites Matrix
```

Calculates how many targetable amino acids exist for each experiment and protein:

```text
Targetable Sites = Σ(amino acid count × MS/MS count)
```

**Console Output Example**:

```text
  ✓ Targetable sites matrix created
  🔹 Matrix shape: 6 rows × 20 columns
```

### STEP 12: Computing Statistics

```text
📈 Computing Modification Frequencies and Statistics
```

For each position:

1. Sums MS/MS counts across peptides with modification
2. Divides by targetable sites count (normalization)
3. Computes mean, std dev, and SEM across replicates
4. Excludes positions seen in only one experiment

**Console Output Example**:

```text
  🔹 Using column: 'MS/MS count'
  🔹 Positions before filtering: 487
  🔹 Positions after filtering (≥2 experiments): 352
  🔹 Targetable sites matched: 2108/2112 (99.8%)
  ✓ Statistics computed for 352 unique modification positions
```

### STEP 13: Exporting Results

```text
💾 Exporting Results
```

Saves results to Excel file with summary statistics.

**Console Output Example**:

```text
  ✓ Results exported successfully!
  📁 File location: results_directory/df_average_counts_normalized.xlsx
  📊 Total rows exported: 352

  📈 Export Summary:
     • Sample groups: 2
     • Proteins: 4
     • Modification types: 2
     • Unique positions: 176
```

---

## Output File Structure

### Excel File: `df_average_counts_normalized.xlsx`

One row per unique combination of Sample Group, Protein, Modification Type, and Position.

#### Column Descriptions

| Column Name | Description | Example Value |
|------------|-------------|---------------|
| `Sample Group` | Sample name (without REP suffix) | FRESH |
| `Protein_ID` | UniProt identifier | P02662 |
| `Modification_Type` | Full modification label from MaxQuant | N(Deamidation (NQ)) |
| `Modification_Position` | Position in protein sequence (1-indexed) | 47 |
| `Mean_Frequency` | Average MS/MS-weighted frequency | 245.3 |
| `Std_Dev` | Standard deviation of frequency | 18.2 |
| `SEM` | Standard error of the mean | 10.5 |
| `Mean_Frequency_Ratio` | Normalized ratio (frequency/targetable sites) | 0.182 |
| `Std_Dev_Ratio` | Standard deviation of ratio | 0.015 |
| `SEM_Ratio` | Standard error of ratio | 0.008 |
| `Targetable_Sites_Count` | Number of targetable amino acids | 1348 |

#### Example Data

| Sample Group | Protein_ID | Modification_Type | Modification_Position | Mean_Frequency | Mean_Frequency_Ratio | SEM_Ratio |
|-------------|-----------|------------------|---------------------|---------------|---------------------|-----------|
| FRESH | P02662 | N(Deamidation (NQ)) | 47 | 125.3 | 0.093 | 0.005 |
| FRESH | P02662 | N(Deamidation (NQ)) | 88 | 98.7 | 0.073 | 0.008 |
| AGED | P02662 | N(Deamidation (NQ)) | 47 | 312.8 | 0.232 | 0.012 |
| AGED | P02662 | N(Deamidation (NQ)) | 88 | 267.4 | 0.198 | 0.015 |

---

## Interpreting Your Results

### Understanding Frequency Values

**Mean_Frequency**: Raw count of modifications (weighted by MS/MS count)

- **Low (< 100)**: Rarely modified position
- **Medium (100-300)**: Moderately modified position
- **High (> 300)**: Frequently modified position

> **Note**: Absolute values depend on overall MS/MS counts in your dataset

### Understanding Frequency Ratios

**Mean_Frequency_Ratio**: Normalized modification level (0 to 1)

- **< 0.05**: Rarely modified (< 5% of observations)
- **0.05-0.15**: Occasionally modified (5-15%)
- **0.15-0.30**: Frequently modified (15-30%)
- **> 0.30**: Modification hotspot (> 30%)

> **This is the most important metric** for comparing across positions and samples

### Using Standard Error (SEM)

**SEM_Ratio**: Indicates measurement reliability

- **Low SEM (< 0.01)**: Consistent across replicates, reliable measurement
- **High SEM (> 0.05)**: Variable across replicates, less reliable

**Comparing positions**:

```text
If |Mean_Ratio_A - Mean_Ratio_B| > 2 × √(SEM_A² + SEM_B²)
→ Positions are significantly different
```

### Identifying Modification Hotspots

Look for positions with:

1. High `Mean_Frequency_Ratio` (> 0.20)
2. Low `SEM_Ratio` (< 0.02)
3. Consistent across multiple modification types

These represent structurally exposed or highly reactive sites.

---

## Visualization Examples

### Plot Modification Profile Along Protein

```python
import pandas as pd
import matplotlib.pyplot as plt

# Load results
df = pd.read_excel("results_directory/df_average_counts_normalized.xlsx")

# Filter for one protein and sample group
data = df[(df['Protein_ID'] == 'P02662') & (df['Sample Group'] == 'FRESH')]

# Plot each modification type
fig, ax = plt.subplots(figsize=(14, 6))

for mod_type in data['Modification_Type'].unique():
    mod_data = data[data['Modification_Type'] == mod_type]
    
    ax.errorbar(
        mod_data['Modification_Position'],
        mod_data['Mean_Frequency_Ratio'],
        yerr=mod_data['SEM_Ratio'],
        fmt='o-',
        capsize=5,
        label=mod_type,
        alpha=0.7
    )

ax.set_xlabel('Position in Protein Sequence', fontsize=12)
ax.set_ylabel('Modification Frequency Ratio', fontsize=12)
ax.set_title('Modification Profile - P02662 (FRESH)', fontsize=14, fontweight='bold')
ax.legend()
ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()
```

### Compare Two Sample Groups

```python
import seaborn as sns

# Filter for comparison
fresh_data = df[(df['Protein_ID'] == 'P02662') & (df['Sample Group'] == 'FRESH')]
aged_data = df[(df['Protein_ID'] == 'P02662') & (df['Sample Group'] == 'AGED')]

# Merge on position
comparison = fresh_data.merge(
    aged_data,
    on=['Protein_ID', 'Modification_Type', 'Modification_Position'],
    suffixes=('_FRESH', '_AGED')
)

# Scatter plot
plt.figure(figsize=(10, 8))
plt.scatter(
    comparison['Mean_Frequency_Ratio_FRESH'],
    comparison['Mean_Frequency_Ratio_AGED'],
    alpha=0.6,
    s=100
)

# Add diagonal line
max_val = max(comparison['Mean_Frequency_Ratio_FRESH'].max(),
              comparison['Mean_Frequency_Ratio_AGED'].max())
plt.plot([0, max_val], [0, max_val], 'k--', alpha=0.3, label='Equal modification')

plt.xlabel('Modification Ratio (FRESH)', fontsize=12)
plt.ylabel('Modification Ratio (AGED)', fontsize=12)
plt.title('Modification Level Comparison', fontsize=14, fontweight='bold')
plt.legend()
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()
```

### Heatmap of Modification Positions

```python
# Pivot for heatmap
heatmap_data = df.pivot_table(
    index='Modification_Position',
    columns='Sample Group',
    values='Mean_Frequency_Ratio',
    aggfunc='mean'
)

plt.figure(figsize=(8, 12))
sns.heatmap(
    heatmap_data,
    cmap='YlOrRd',
    cbar_kws={'label': 'Modification Frequency Ratio'},
    linewidths=0.5
)
plt.title('Modification Distribution Heatmap', fontsize=14, fontweight='bold')
plt.ylabel('Position in Protein', fontsize=12)
plt.xlabel('Sample Group', fontsize=12)
plt.tight_layout()
plt.show()
```

---

## Common Issues and Solutions

### Issue: "MS/MS count column not found"

**Symptoms**: Script crashes during STEP 8

**Solutions**:

- Check your evidence file has a column named "MS/MS count"
- The script tries these variations: "MS/MS count", "MS/MS Count", "MSMS count"
- If your column has a different name, add it to the `possible_ms_count_names` list

### Issue: "Successfully mapped 0/X peptides"

**Symptoms**: 0% peptides mapped in STEP 5

**Solutions**:

- Verify protein sequences in config file are correct
- Check you're using the right protein version/isoform
- Ensure sequences have no line breaks or special characters
- Confirm peptides actually come from the proteins you specified

### Issue: Low targetable sites matching percentage

**Symptoms**: "Targetable sites matched: 234/2500 (9.4%)"

**Solutions**:

- Check that `target_aa` list includes all relevant amino acids
- Verify protein IDs in config match those in evidence file exactly
- Review the amino acid extracted from modification labels
- Check for inconsistencies in protein ID formats

### Issue: "Positions after filtering: 0"

**Symptoms**: No positions in final output

**Solutions**:

- Verify modifications appear in ≥2 replicates (single-replicate data is excluded)
- Check experiment naming follows `SAMPLE_REP#` format
- Confirm modification labels in config match MaxQuant exactly
- Review console output for warnings about unmapped sequences

### Issue: All ratios are very small (< 0.01)

**Symptoms**: Mean_Frequency_Ratio values all near zero

**Solutions**:

- This might be normal if modifications are rare
- Check that targetable sites calculation is correct
- Verify MS/MS counts are being read properly
- Review raw frequency values - if those are also low, it's real data

### Issue: Some proteins have no results

**Symptoms**: Certain proteins missing from output

**Solutions**:

- Check that protein appears in evidence file
- Verify peptides from that protein were successfully mapped
- Ensure modifications for that protein exist in the data
- Review filtering steps - protein might be excluded during filtering

---

## Best Practices

### Before Running the Script

- [ ] **Validate protein sequences**: Check against UniProt database
- [ ] **Test with one protein first**: Easier to troubleshoot
- [ ] **Check modification labels**: Manually inspect Modified sequence column
- [ ] **Verify experiment names**: Must follow naming convention
- [ ] **Back up your data**: Keep original files safe

### While Running

- [ ] **Monitor console output**: Watch for warnings and errors
- [ ] **Check percentages**: Mapping success rates should be >90%
- [ ] **Review statistics**: Note how many positions are filtered out
- [ ] **Validate counts**: Ensure numbers make sense

### After Running

- [ ] **Spot-check results**: Manually verify a few positions
- [ ] **Review SEM values**: High values indicate poor reproducibility
- [ ] **Compare replicates**: Check consistency before interpretation
- [ ] **Visualize data**: Plots reveal patterns not obvious in tables
- [ ] **Document parameters**: Note which proteins/samples/modifications analyzed

---

## Data Quality Indicators

### Good Quality Data

✅ **High mapping success**:

```text
🔹 Successfully mapped 45200/45800 peptides (98.7%)
🔹 Targetable sites matched: 2847/2912 (97.8%)
```

✅ **Reasonable filtering**:

```text
🔹 Positions before filtering: 487
🔹 Positions after filtering (≥2 experiments): 452
```
(Most positions kept = good replication)

✅ **Low SEM values**:
```text
SEM_Ratio typically < 0.02
```
(Consistent across replicates)

### Poor Quality Data

❌ **Low mapping success**:

```text
🔹 Successfully mapped 15200/45800 peptides (33.2%)
```
(Check protein sequences)

❌ **Excessive filtering**:

```text
🔹 Positions before filtering: 487
🔹 Positions after filtering (≥2 experiments): 45
```
(Most positions lost = poor replication or rare modifications)

❌ **High SEM values**:

```text
SEM_Ratio typically > 0.1
```
(Inconsistent across replicates - check technical quality)

---

## Advanced Tips

### Analyzing Specific Regions

Filter output by position range to focus on domains:

```python
df = pd.read_excel("results_directory/df_average_counts_normalized.xlsx")

# Filter for positions 100-150
region_data = df[(df['Modification_Position'] >= 100) & 
                 (df['Modification_Position'] <= 150)]
```

### Combining Multiple Modification Types

Sum frequencies for related modifications:

```python
# Combine N and Q deamidation
deamidation_data = df[df['Modification_Type'].str.contains('Deamidation')]
total_deam = deamidation_data.groupby(
    ['Sample Group', 'Protein_ID', 'Modification_Position']
)['Mean_Frequency'].sum()
```

### Identifying Differentially Modified Positions

Find positions with significant differences between sample groups:

```python
import scipy.stats as stats

# Get data for two groups
group1 = df[df['Sample Group'] == 'FRESH']
group2 = df[df['Sample Group'] == 'AGED']

# Merge on position
comparison = group1.merge(
    group2,
    on=['Protein_ID', 'Modification_Type', 'Modification_Position'],
    suffixes=('_1', '_2')
)

# Calculate significance
comparison['Ratio_Difference'] = (
    comparison['Mean_Frequency_Ratio_2'] - 
    comparison['Mean_Frequency_Ratio_1']
)

comparison['Combined_SEM'] = np.sqrt(
    comparison['SEM_Ratio_1']**2 + 
    comparison['SEM_Ratio_2']**2
)

comparison['Significant'] = (
    abs(comparison['Ratio_Difference']) > 
    2 * comparison['Combined_SEM']
)

# Filter significant positions
significant_positions = comparison[comparison['Significant']]
```

---

## Troubleshooting Checklist

When things go wrong, check these in order:

### 1. File Paths

- [ ] Evidence file exists and path is correct
- [ ] Config file exists and path is correct
- [ ] Output directory can be created/written to

### 2. Configuration File

- [ ] Has three columns: uniprot_ids, protein_sequences, modification_labels
- [ ] Protein sequences are complete (no truncation)
- [ ] Modification labels exactly match MaxQuant format
- [ ] No empty rows in the middle of data

### 3. Evidence File

- [ ] Contains required columns: Experiment, Proteins, Sequence, Modified sequence, MS/MS count
- [ ] Experiment names follow SAMPLE_REP# format
- [ ] Modified sequence column contains modification annotations
- [ ] MS/MS count column contains numeric values

### 4. Data Matching

- [ ] Protein IDs in config appear in evidence file
- [ ] Peptide sequences can be found in protein sequences
- [ ] Modification labels appear in Modified sequence column
- [ ] Target amino acids match those in modification labels

### 5. Console Output

- [ ] No error messages in red
- [ ] Mapping success rates >80%
- [ ] Reasonable number of positions after filtering
- [ ] Targetable sites matching >80%

---

## Script Output Reference

### Console Indicators

| Symbol | Meaning |
|--------|---------|
| ✓ | Step completed successfully |
| 🔹 | Information or statistic |
| ⚠️ | Warning (review but may be OK) |
| ❌ | Error (must fix) |
| 📋 📂 🔍 🔗 📍 🎯 etc. | Step category icons |

### Progress Through Steps

```text
STEP 1: Configuration loading
STEP 2: File loading  
STEP 3: Protein ID extraction
STEP 4: Sequence mapping
STEP 5: Peptide position finding
STEP 6: Modification identification
STEP 7: Position conversion
STEP 8: Dataset normalization
STEP 9: Experiment grouping
STEP 10: Data filtering
STEP 11: Targetable sites calculation
STEP 12: Statistics computation
STEP 13: Results export
```

Each step provides feedback on success/failure and key statistics.

---

## Support and Further Help

### Getting Help

1. **Review console output**: Error messages usually indicate the problem
2. **Check this guide**: Most issues covered in troubleshooting section
3. **Validate your data**: Ensure input files are formatted correctly
4. **Test with subset**: Try with 1-2 proteins first

### Reporting Issues

When seeking help, provide:

- Full error message from console
- Screenshot of config file structure
- Sample of evidence file (first few rows)
- Console output up to the error
- Python and package versions

---

## Summary

This script provides a comprehensive analysis of PTM position distributions with proper statistical treatment and normalization. Key features:

- ✅ Handles complex MaxQuant modified sequence format
- ✅ Maps positions accurately from peptides to proteins
- ✅ Normalizes by targetable sites for fair comparison
- ✅ Provides meaningful statistics across replicates
- ✅ Filters low-quality single-replicate data
- ✅ Exports visualization-ready results

**Remember**: The `Mean_Frequency_Ratio` is your key metric for comparing modification levels across positions and sample groups!

---

**Version**: 1.0  
**Last Updated**: 2024  
**Script Type**: Position-specific PTM analysis with statistical normalization