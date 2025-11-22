\# WGCNA Breast Cancer Analysis



This project implements Weighted Gene Co-Expression Network Analysis (\*\*WGCNA\*\*) to identify gene modules associated with breast cancer using the expression dataset \*\*GSE15852\*\*.  

A Support Vector Machine (\*\*SVM\*\*) classifier is then trained on module eigengenes to distinguish:



\- \*\*Normal breast tissue\*\* vs.  

\- \*\*Breast tumor tissue\*\*



The workflow follows the instructions from \*Introduction to network analysis in systems biology\* :contentReference\[oaicite:2]{index=2}.



---



\## Summary of the Project



\### \*\*1. Data Parsing\*\*

Gene expression data and metadata are loaded from:

\- `GSE15852\_series\_matrix.txt`

\- `GPL96.txt`



The custom parser handles:

\- Expression matrix extraction  

\- Sample annotation  

\- Gene IDs and gene symbols



\### 2. WGCNA Pipeline

Using \*\*PyWGCNA\*\*, the workflow performs:



\- Preprocessing (filtering genes, removing low-expression markers)

\- Hierarchical clustering of genes  

\- Construction of co-expression modules

\- Calculation of module eigengenes

\- Visualization:

&nbsp; - Module dendrograms  

&nbsp; - Heatmaps  

&nbsp; - Eigengene bar plots  

&nbsp; - Co-expression network graphs



Modules such as \*\*firebrick\*\*, \*\*black\*\*, \*\*brown\*\*, etc. are identified and analyzed.



---



\## Biological Insight



Modules show distinct expression patterns between:



\- \*\*Normal breast tissue (green)\*\*  

\- \*\*Breast tumor tissue (red)\*\*  



For example:

\- The \*\*firebrick\*\* and \*\*black\*\* modules display strong differential expression.

\- Expression heatmaps highlight up- or down-regulation of genes within each module.

\- Module–trait correlation plots show which modules are most associated with cancer.



---



\## Machine Learning Classification



To evaluate predictive value:



1\. Module expression values are combined into a dataset  

2\. Labels are assigned:

&nbsp;  - \*\*1 = normal tissue\*\*

&nbsp;  - \*\*0 = cancer tissue\*\*

3\. Features are standardized with `StandardScaler`

4\. A \*\*linear SVM\*\* classifier is trained

5\. \*\*Leave-One-Out Cross-Validation (LOO)\*\* is used for evaluation



\### Example Output Metrics:

\- Accuracy  

\- Precision  

\- Recall  

\- F1 score  

\- Full classification report  



---



\## How to Run



```bash

python main.py



