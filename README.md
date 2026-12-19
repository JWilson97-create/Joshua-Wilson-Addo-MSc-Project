# Joshua-Wilson-Addo-MSc-Project
Evaluating RNa Fingerpints across four families

For my MSc project I tested how well Abdul Kharadis topological fingerprinting method could distinguish four riboswitch families. 

The method starts with candidate RNA stems, represents their relationships as a graph, and builds a fingerprint from the paths through that graph. I compared tbe fingerprints using Jaccard similarity and checked tbe resulting family arrangements against the Rfam labels.

Data and Selection
I used 100 sequences from the Rfam 15.1 seed alignments, with 25 sequences per family. 

Riboswitch family / Recall %

SAM-I (RF00162) / 28%

Purine (RF00167) / 12%

Glycine (RF00504) / 8%

c-di-GMP-I (RF01051) / 0%


Results

Of the 100 sequences, 12 were assigned correctly, 13 incorrectly, and the remaining (the majority) were left unassigned because of ties.

My results gave 25% coverage, 48% accuracy among the sequences that received an assignment and 12% balanced accuracy across the four families. 

The pairwise ROC AUC was 0.530427. All 394 exact fingerprint matches already shared the same set of path strings before hashing.

I used the candidate stem graphs and secondary structure annotations, to look more closely at examples of correct, incorrect and tied assignments.


Files

run_hermes.py
Runs the four-family evaluation. The complete runner loads the sequences, assigns folds, runs 2ndscore and the original fingerprinting script, and saves the comparisons and assignments.

plot_hermes_results.py
Generates the figures in the results chapter

data_mining.py
Kharadis parser for 2ndscore output, used by fingerprint.py

fingerprint.py
kharadis original fingerprinting script
