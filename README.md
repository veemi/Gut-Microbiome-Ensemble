This repository contains the code used to create an ensemble-based classifier for gut health that is based on relative abundance of species and metabolic functions found within the human gut.
The original data was provided through the [2025 CAMDA Gut Microbiome challenge](https://bipress.boku.ac.at/camda2025/the-camda-contest-challenges/).

Workflow:
1) datacleaning.R to process the raw txt into R objects 
2) select_features_by_ks_cliff.R for feature selection
3) ensemble_model.R to create the ensemble model
4) analysis.R to create the graphs and tables
