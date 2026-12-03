# PeiYCat

## Introduction
The PeiYCat is a Python package for predicting enzyme kcat values using a multi-modal graph-based deep learning model. The repository provides a complete pipeline to encode protein sequences and pockets with ESM-2 embeddings, represent reactions using atom-mapped substrates and products, integrate pH and temperature conditions, and train the ReactionModel for accurate kcat prediction.

## Required software
- Python v3.9
- PyTorch (GPU recommended)
- torch-geometric
- fair-esm
- scikit-learn v1.6.0
- pandas v1.5.3
- SciPy v1.10.1
- NumPy v1.26.3
- Biopython v1.85
- RDKit 2024.9.4
- DeepChem
- seaborn v0.13.2
- Matplotlib v3.9.2

## Data collection and preprocessing
### Data collection and preprocessing from the SABIO-RK database
run sabio_download.py to download SABIO-RK kinetic data by EC number
run sabio_data_to_json.py to extract reactions with complete stoichiometry and valid kinetic parameters and convert the data into JSON format
run sabio_filter_kcat.py to filter kcat values and unify all units to s⁻¹
run sabio_split_uniprot.py to resolve enzyme complexes and assign a single representative UniProt identifier
run sabio_get_sub_pro_clean_ion.py to separate substrates and products, clean stoichiometric coefficients, and remove ubiquitous ions
run expand_smile_sabio.py to retrieve canonical SMILES for SABIO-RK compounds

### Data collection and preprocessing from the BRENDA database
run brenda_download_ec.py to download BRENDA data by EC number
run brenda_filter_ec_data.py to parse and filter downloaded EC-specific CSV files
run brenda_download_reaction.py to retrieve reaction information
run brenda_filter_reaction_data.py to parse reaction text files and generate unique reaction entries
run brenda_match_ec_reaction.py to assign a unique reaction to each EC number
run brenda_match_pH_temperature.py to extract pH and temperature information
run brenda_split_uniprot.py to resolve enzyme complexes and assign representative UniProt identifiers
run brenda_get_sub_pro_clean_ion.py to clean substrates and products, remove ions, and correct reaction stoichiometric coefficients

### Data merging
run merge_brenda_sabio.py to merge the curated BRENDA and SABIO-RK datasets
run expand_seq.py to retrieve protein sequences from UniProt based on UniProt identifiers
run match_mutant_find_chain.py to match enzyme chains and annotate mutation information
run cut_duplication.py to remove duplicate entries between databases
run expand_smile.py to retrieve canonical SMILES for substrates and products
run expand_smile_remaining.py to retrieve SMILES for the remaining unresolved compounds
run merge_smile_sources.py to merge SMILES retrieved from all sources
run atomic_conservation.py to perform atomic mass conservation checks on reactions

## Reaction representation, feature construction, and model training
### For reaction representation and feature construction:
run reaction_mapper.py to perform local atom mapping for reaction equations
run reaction_indice.py to extract atom-mapping indices for downstream processing
run reaction_feature.py to generate DeepChem-based features for substrates and products in each reaction
run combined_reactions.py to merge reaction features into unified reaction representations

### For protein and pocket feature preparation:
run prepare_input_esm_pH_temp.py to encode protein sequences using the ESM-2 model
run linux_align_pocket_esm.py and pocket_edge.py to extract protein pocket features with ESM-2 embeddings and build pocket graphs

### For model training:
run train.py to train the deep learning model using GPU acceleration

## Model architecture

`code/train/model.py` defines the `ReactionModel`, which fuses four complementary feature sources:

- **Reaction module**: a two-layer GCN over atom-mapped reactant and product molecular graphs, with focused pooling on reaction-center atoms plus global pooling, and a product-minus-reactant difference stream.
- **Pocket module**: an E(3)-equivariant graph neural network (EGNN) over 3D pocket atom coordinates with ESM-2-derived node features and attention pooling.
- **Enzyme module**: ESM-2 sequence embeddings (1280-d).
- **Condition module**: learnable pH and temperature embeddings.

The fused features pass through a fully connected head (2048 → 1024 → 512 → 128 → 1) that outputs log10(kcat). Fusion modes (`all`, `no_esm`, `no_reaction`, `no_diff`, `no_pocket`, `esm_only`, `reaction_only`, `diff_only`, `pocket_only`, `reaction_diff`, `esm_pocket`, `esm_pocket_reaction`) support ablation studies of each module. Training runs 200 epochs (batch size 64, learning rate 1e-4) across multiple seeds.



