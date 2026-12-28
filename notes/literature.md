1. Wang et al., 2005, The Lancet
What they did: They profiled tumours from 286 lymph-node-negative patients who had not received adjuvant treatment, using Affymetrix U133a arrays. A 115-tumour training set produced a 76-gene signature, which was tested on 171 independent patients. ihes
What they found: The signature predicted whether distant metastasis occurred within 5 years. It had 93% sensitivity but only 48% specificity on the test set. ihes

2. Bastani et al., 2013, PLoS ONE 
What they did: They trained a machine-learning classifier on microarray data from 176 frozen breast tumours, with ER status taken from standardised immunohistochemistry. doaj
What they found: Only three genes were needed, with a cross-validation accuracy of about 93%, and over 90% accuracy on independent validation sets, some on different platforms. doaj
 
3. Kalousis, Prados and Hilario, 2007, Knowledge and Information Systems
What they did: They measured how sensitive feature-selection algorithms are to changes in the training set, using several stability measures on proteomics datasets. archive-ouverte.unige.ch
What they found: Stability differs between algorithms, so it can be profiled and compared. Different training samples can give different feature sets that still predict equally well, especially when features are highly redundant. typeset
 
4. SHAP reliability 
What they did: An arXiv paper on explanation multiplicity studied how SHAP explanations change across runs and settings. It found that magnitude-based metrics can look stable while the identity and ordering of top features are not. Another preprint argues that with correlated features, SHAP-based importance rankings in gradient boosting can become unstable. arxiv arxiv
 