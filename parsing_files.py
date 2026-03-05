import sys
import subprocess
subprocess.check_call([sys.executable, "-m", "pip", "install", "pandas"])

import pandas as pd

# List of your specific files
files = [
    'A001_SR01.genes.results', 
    'A002_SR02.genes.results', 
    'A003_SR03.genes.results', 
    'A004_SR04.genes.results', 
    'A008_SR05.genes.results'
]

def create_and_export_matrix(file_list, output_filename):
    master_df = None
    sample_names = []

    for file in file_list:
        # 1. Create simple sample label (A001, A002, etc.)
        sample_label = file.split('_')[0]
        sample_names.append(sample_label)

        # 2. Load the file
        df = pd.read_csv(file, sep='\t')

        # 3. Clean Gene Name: Extract the symbol (e.g., TSPAN6)
        df['Gene Name'] = df['gene_id'].apply(lambda x: x.split(':')[-1].split('_')[0])

        # 4. Sum expected counts for duplicate Gene Names
        df_subset = df.groupby('Gene Name')['expected_count'].sum().reset_index()
        df_subset = df_subset.rename(columns={'expected_count': sample_label})

        # 5. Merge into the master table
        if master_df is None:
            master_df = df_subset
        else:
            master_df = pd.merge(master_df, df_subset, on='Gene Name', how='outer')

    # 6. Fill missing values with 0 and sort alphabetically
    master_df = master_df.sort_values(by='Gene Name').fillna(0).reset_index(drop=True)

    # 7. Round all sample columns to the nearest integer
    for name in sample_names:
        master_df[name] = master_df[name].round().astype(int)

    # 8. Create the generic ID column (Gene 1, Gene 2, etc.)
    master_df['ID'] = ['Gene ' + str(i+1) for i in range(len(master_df))]

    # 9. Final selection: ID first, then samples (Removes the "Gene Name" column)
    final_df = master_df[['ID'] + sample_names]

    # 10. Export to a spreadsheet
    final_df.to_csv(output_filename, index=False)
    print(f"Spreadsheet saved successfully as: {output_filename}")
    
    return final_df

# Execute the code
final_table = create_and_export_matrix(files, 'gene_expression_matrix.csv')

# Show the first few rows of the result
print(final_table.head())