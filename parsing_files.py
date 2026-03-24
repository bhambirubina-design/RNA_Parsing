import sys
import subprocess
subprocess.check_call([sys.executable, "-m", "pip", "install", "pandas"])

import pandas as pd

# List of files
files = [
    'A001_SR01.genes.results',
    'A002_SR02.genes.results',
    'A003_SR03.genes.results',
    'A004_SR04.genes.results',
    'A008_SR05.genes.results'
]

def create_gene_row_matrix(file_list, output_filename):
    master_df = None
    sample_names = []
    
    # Establish a standard gene order from the first file to keep 'Gene 1' consistent
    first_df = pd.read_csv(file_list[0], sep='\t')
    standard_gene_ids = first_df['gene_id'].tolist()
    
    for file in file_list:
        # Create sample labels (A001, A002, etc.)
        sample_label = file.split('_')[0]
        sample_names.append(sample_label)
        
        # Load and align data to the standard gene order
        df = pd.read_csv(file, sep='\t')
        df_aligned = df.set_index('gene_id').reindex(standard_gene_ids).reset_index()
        
        # Select the counts and rename them to the Sample ID
        df_subset = df_aligned[['gene_id', 'expected_count']].rename(columns={'expected_count': sample_label})
        
        # Merge samples side-by-side
        if master_df is None:
            master_df = df_subset
        else:
            master_df = pd.merge(master_df, df_subset, on='gene_id', how='outer')

    # Round counts to integers and fill any missing data with 0
    for name in sample_names:
        master_df[name] = master_df[name].fillna(0).round().astype(int)

    # Create the generic ID labels (Gene 1, Gene 2, etc.)
    master_df.insert(0, 'ID', ['Gene ' + str(i+1) for i in range(len(master_df))])
    
    # Drop the original Ensembl ID column to keep only the generic labels
    final_df = master_df.drop(columns=['gene_id'])
    
    # Export to a spreadsheet
    final_df.to_csv(output_filename, index=False)
    
    return final_df

# Generate and save the spreadsheet
final_table = create_gene_row_matrix(files, 'gene_expression_swapped.csv')

print(f"File saved: gene_expression_swapped.csv")
print(final_table.head())


files = ['A001_SR01.genes.results', 'A002_SR02.genes.results', 'A003_SR03.genes.results', 'A004_SR04.genes.results', 'A008_SR05.genes.results']

# Create the skeleton
base = pd.read_csv(files[0], sep='\t')
final = pd.DataFrame()
final['ID'] = [f"Gene {i+1}" for i in range(len(base))]
final['Gene Name'] = base['gene_id'].apply(lambda x: x.split(':')[-1].split('_')[0])

# Add the counts
for f in files:
    sample = f.split('_')[0]
    data = pd.read_csv(f, sep='\t')
    final[sample] = data['expected_count'].round().astype(int)

# Save the full list
final.to_csv('Full_58735_Gene_List.csv', index=False)