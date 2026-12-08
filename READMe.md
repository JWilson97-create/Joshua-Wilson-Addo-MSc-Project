printf '%s  Rfam.seed.gz\n' '41f014f4ab5628620935f089b1bb77987ebc162fda7c72bff368a32c9cccabac' | sha256sum -c -
```

The checksum command should print `Rfam.seed.gz: OK`.
The checksum command should print 'Rfam.seed.gz: OK'.
If the repository includes 'scripts.sha256', use 'sha256sum -c scripts.sha256' to verify the two original Khardi files. 


### 2. Run the evaluation

Use this command when '2ndscore' is available on your PATH.

'''bash
python3 -u run_hermes.py Rfam.seed.gz
```

If '2ndscore' is installed elsewhere, pass its path as the second argument. This was the path used on Hermes. 

```bash
python3 -u run_hermes.py Rfam.seed.gz "$HOME/transtermhp/usr/bin/2ndscore"
```

If the repository includes `sample_alignments.sto`, you can use it in place of `Rfam.seed.gz` to start directly from the 100 selected sequences and their Rfam consensus structures.

### 3. Generate the figures

Install NumPy and Matplotlib in the Python environment used for plotting, then run the plotting script.

```bash
python3 -m pip install numpy matplotlib
python3 plot_hermes_results.py
```

## Outputs

The scripts write to `results/`.

- `sample_manifest.csv` records the selected sequences and their folds.
- `predictions.csv`, `family_metrics.csv` and `confusion_matrix.csv` record the held-out assignments and summaries.
- `pair_scores.csv` and `pair_thresholds.csv` record the cross-fold Jaccard scores and threshold results.
- `structure_and_graph_summary.csv` and `secondary_structure_pairs.csv` record the stem-graph details, path strings and projected Rfam base pairs.
- `runs/` contains the FASTA, forward `2ndscore` output and original fingerprint output for each sequence.
- `pair_score_distributions.png`, `correct_match.png`, `wrong_family_match.png`, `wrong_pair_candidate_graphs.png` and `tied_match.png` are the five Results figures.

The Hermes run produced **12 correct assignments, 13 incorrect assignments and 75 ties**. The pairwise ROC AUC was **0.530427**. All **394 exact fingerprint matches between families** already shared the same sets of path strings before hashing.

## Earlier reconstruction

The [first-draft notes](earlier-reconstruction/README.md) document the earlier Method 2 reconstruction and the SAM-I versus SAM-I/IV comparison that gave a Jaccard score of **12/13 = 0.923**.

## Credits

- Abdulvahab Khardi (2018) wrote the supplied `fingerprint.py` and `data_mining.py` scripts. Both are used in their original form.
- Ontiveros-Palacios et al. (2025) describe the Rfam database. [Rfam 15 paper](https://doi.org/10.1093/nar/gkae1023)
- Kingsford, Ayanbule and Salzberg (2007) describe TransTermHP. [TransTermHP paper](https://doi.org/10.1186/gb-2007-8-2-r22)