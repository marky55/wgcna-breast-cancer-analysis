import pandas as pd
import gzip
import csv
import pickle
import PyWGCNA
import scipy.cluster.hierarchy as sch
import matplotlib.pyplot as plt
from sklearn import svm
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import train_test_split
from sklearn.metrics import classification_report, accuracy_score
from sklearn.model_selection import LeaveOneOut

def parse_gse_gene_info(file_path):
    open_file = gzip.open if file_path.endswith(".gz") else open
    gene_info = []
    gene_index = []
    with open_file(file_path, "rt") as f:
        reader = csv.reader(f, delimiter="\t")  # Handles quoted fields
        for row in reader:
            if row and not row[0].startswith("#"):
                gene_info.append(row[1:])
                gene_index.append(row[0])

    gene_info_df = pd.DataFrame(gene_info[1:], columns=gene_info[0], index=gene_index[1:])
    return gene_info_df

def parse_gse_series_matrix(file_path):
    """
    Parse a GEO Series Matrix TXT file with quoted strings.

    Args:
        file_path (str): Path to the GEO Series Matrix file (.txt or .gz).

    Returns:
        metadata (dict): Dictionary containing metadata from the file.
        sample_info (pd.DataFrame): DataFrame containing sample annotations.
        expression_data (pd.DataFrame): DataFrame containing gene expression data.
    """
    open_file = gzip.open if file_path.endswith(".gz") else open

    metadata = {}
    sample_info = []
    expression_rows = []
    expression_headers = []
    sample_annot = []
    gene_ids = []
    in_expression_data = False

    with open_file(file_path, "rt") as f:
        reader = csv.reader(f, delimiter="\t", quotechar='"')  # Handles quoted fields
        for row in reader:
            if not row:
                continue
            
            line = row[0]
            
            if line.startswith("!Sample"):
                sample_annot.append(line[1:])
                sample_info.append(row[1:])
            
            elif line.startswith("!"):
                metadata[line] = row[1:]

            # Expression Data: Begins with "ID_REF"
            elif line.startswith("ID_REF"):
                in_expression_data = True
                expression_headers = row[1:]
            
            elif in_expression_data:
                if line == "!series_matrix_table_end":
                    in_expression_data = False
                else:
                    gene_ids.append(row[0])
                    new_row = list(map(float,row[1:]))
                    expression_rows.append(new_row)
    
    # Convert Sample Info to DataFrame
    sample_info_df = pd.DataFrame(sample_info, index=["Sample_id"] + sample_annot[1:], columns=expression_headers)
    
    # Convert Expression Data to DataFrame
    expression_data_df = None
    if expression_rows:
        expression_data_df = pd.DataFrame(expression_rows, columns=expression_headers, index=gene_ids)
    
    return metadata, sample_info_df.transpose(), expression_data_df.transpose()

def save_object(obj, filename):
    with open(filename, 'wb') as outp:  # Overwrites any existing file.
        pickle.dump(obj, outp, pickle.HIGHEST_PROTOCOL)

file_path = "./data/GSE15852_series_matrix.txt"
gene_info_path = "./data/GPL96.txt"
metadata, sample_info, expression_data = parse_gse_series_matrix(file_path)
gene_info = parse_gse_gene_info(gene_info_path)
sample_info = sample_info[["Sample_source_name_ch1"]]

gene_info = gene_info[["Gene Title", "Gene Symbol"]].rename(columns={'Gene Title': 'gene_name'})

net = None
if (True):
    net = PyWGCNA.wgcna.WGCNA(geneExp=expression_data, 
                            save=True, 
                            outputPath="./figs/",
                            species='homo sapiens',
                            name="BC",
                            figureType="jpg")
    net.updateSampleInfo(sampleInfo=sample_info)
    net.updateGeneInfo(gene_info)
    net.setMetadataColor('Sample_source_name_ch1', {'normal breast tissue': 'green',
                                                'breast tumor tissue': 'red'})
    net.preprocess()
    net.findModules()
    save_object(net, 'net.pkl')
else:
    with open('net.pkl', 'rb') as inp:
        net = pickle.load(inp)

#net.analyseWGCNA()
#print(net.top_n_hub_genes(moduleName="coral", n=10))


def custom_dendrogram(*args, min_y=0.0, **kwargs):
    """
    Custom dendrogram function that removes all lines below a certain y-threshold.

    Args:
        *args: Arguments for scipy dendrogram.
        min_y (float): Minimum y-axis value to keep lines visible.
        **kwargs: Keyword arguments for scipy dendrogram.
    """
    # Generate the dendrogram's data but do not plot it directly
    ddata = sch.dendrogram(*args, no_plot=True, **kwargs)
    ax = plt.gca()

    # Iterate through the line segments
    for dcoord, icoord in zip(ddata['dcoord'], ddata['icoord']):
        # Check if any part of the line segment dips below the threshold
        if min(dcoord) > min_y:
            ax.plot(icoord, dcoord, color='black')

    return ddata

def get_dendro():
    dendo = pickle.load(open("dendo.pkl", "rb"))
    print("hh")
    plt.figure(figsize=(10, 7))
    dendrogram = custom_dendrogram(dendo, p=50, truncate_mode="level", no_labels=True, distance_sort=True,
                                show_contracted=True)
    plt.title("Hierarchical Clustering Dendrogram")
    plt.xlabel("Samples")
    plt.ylabel("Distance")
    #plt.ylim(bottom=1)
    plt.show()

def network():
    net.CalculateSignedKME()
    modules = net.datExpr.var.moduleColors.unique().tolist()
    net.CoexpressionModulePlot(modules=modules, numGenes=100, numConnections=500, minTOM=0, file_name="all")
    net.CoexpressionModulePlot(modules=["firebrick"], file_name="firebrick")

module_colors = net.datExpr.var.moduleColors
#pd.set_option('display.max_rows', None)
#pd.set_option('display.max_columns', None)
modules = {}
for index, value in module_colors.items():
    if modules.get(value):
        modules[value].append(index)
    else:
        modules[value] = [index]

for i in modules:
    print(i, len(modules[i]))



firebrick_expression = expression_data[modules["firebrick"]]
normal_tissue = firebrick_expression.iloc[::2]
cancer_tissue = firebrick_expression.iloc[1::2] 

overall_avg = firebrick_expression.mean(axis=0).sort_values(ascending=False)
normal_avg = normal_tissue.mean(axis=0).reindex(overall_avg.index)
cancer_avg = cancer_tissue.mean(axis=0).reindex(overall_avg.index)

print(overall_avg)

plt.figure(figsize=(10, 6))

plt.plot(normal_avg.index, normal_avg.values, label='Average Expression Normal', color='green')
plt.plot(cancer_avg.index, cancer_avg.values, label='Average Expression Cancer', color='red')
plt.plot(overall_avg.index, overall_avg.values, label='Average Expression Total', color='grey')


# Customize the plot
plt.title('Gene Expression Across Samples')
plt.xlabel('Samples')
plt.ylabel('Gene Expression')
plt.legend(title='Genes', bbox_to_anchor=(1.05, 1), loc='upper left')
plt.grid(True)
plt.tight_layout()

# Show the plot
plt.show()


normal_tissue['Label'] = 1
cancer_tissue['Label'] = 0

data_df = pd.concat([cancer_tissue, normal_tissue], axis=0)
X = data_df.drop('Label', axis=1)
y = data_df['Label'].values

scaler = StandardScaler()
X_scaled = scaler.fit_transform(X)
svm_model = svm.SVC(kernel='linear', random_state=5456)

loo = LeaveOneOut()

# Lists to store results
y_true = []
y_pred = []

# Perform Leave-One-Out Cross-Validation
print(len(X_scaled))
for train_index, test_index in loo.split(X_scaled):
    # Split data into training and test sets for this iteration
    print(test_index)
    X_train, X_test = X_scaled[train_index], X_scaled[test_index]
    y_train, y_test = y[train_index], y[test_index]

    # Train the model on the training set
    svm_model.fit(X_train, y_train)

    # Make prediction on the test set
    y_pred.append(svm_model.predict(X_test)[0])
    y_true.append(y_test[0])

# Calculate the accuracy and classification report
accuracy = accuracy_score(y_true, y_pred)
print(f'Accuracy: {accuracy * 100:.2f}%')

# Classification report (precision, recall, F1-score)
print(classification_report(y_true, y_pred))
