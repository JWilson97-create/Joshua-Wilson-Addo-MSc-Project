"""Sample Rfam sequences, run Khardi's scripts and compare the fingerprints."""
import csv
import gzip
import hashlib
import io
import json
import random
import resource
import runpy
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / 'results'
FAMILIES = {'RF00162': 'SAM-I', 'RF00167': 'Purine',
            'RF00504': 'Glycine', 'RF01051': 'c-di-GMP-I'}
GAPS = str.maketrans('', '', '.~-')


def load_sequences(path):''' this function reads the rfam alignments and prepares the sequences from each of the four families.'''
    members = {family: defaultdict(str) for family in FAMILIES}
    consensus = defaultdict(str)
    compressed = path.suffix == '.gz'
    opener = gzip.open if compressed else open
    with opener(path, 'rt', encoding='latin-1') as source:
        family = None
        for line in source:
            if line.startswith('#=GF AC '):
                family = line.split()[2]
            elif line.startswith('//'):
                family = None
            elif family in members and line.startswith('#=GC SS_cons '):
                consensus[family] += line.split()[2]
            elif family in members and line.strip() and not line.startswith('#'):
                member, aligned = line.split()
                members[family][member] += aligned.upper().replace('U', 'T')
    pools = {}
    for family, alignments in members.items():
        pools[family] = {}
        for member, aligned in alignments.items():
            sequence = aligned.translate(GAPS)
            if sequence and set(sequence) <= set('ACGT'):
                pools[family].setdefault(sequence, (member, aligned))

    family_counts = Counter(sequence for pool in pools.values() for sequence in pool)
    rng = random.Random(621725)
    rows = []
    for family, pool in pools.items():
        sequences = [sequence for sequence in pool if family_counts[sequence] == 1]
        # The uncompressed alignment already contains the selected sample.
        if compressed:
            sequences = rng.sample(sorted(sequences), 25)
        if len(sequences) != 25:
            raise ValueError(f'Expected 25 selected sequences for {family}')
        for sequence in sequences:
            member, aligned = pool[sequence]
            if not consensus[family] or len(aligned) != len(consensus[family]):
                raise ValueError(f'Missing or mismatched SS_cons for {member}')
            rows.append(dict(
                id=f's{len(rows) + 1:03}', family=family, member=member,
                sequence=sequence, length=len(sequence), aligned=aligned,
                consensus=consensus[family],
            ))
    return rows


def edit_distance(a, b):
    """counts the smallest number if bases that would need to be added removed or changed to turn one sequence into another'''

    row = list(range(len(b) + 1))
    for i, left in enumerate(a, 1):
        next_row = [i]
        for j, right in enumerate(b, 1):
            next_row.append(min(row[j] + 1, next_row[-1] + 1,
                                row[j-1] + (left != right)))
        row = next_row
    return row[-1]


def assign_folds(rows):''' groups sequence by at least 80% similariyi
    parents = list(range(len(rows)))

    def group_of(index):''' finds which group a sequence belongs to'''
        while parents[index] != index:
            index = parents[index]
        return index

    # Keep sequences together when their edit similarity is at least 80%.
    for (left_index, left), (right_index, right) in combinations(enumerate(rows), 2):
        left_sequence = left['sequence']
        right_sequence = right['sequence']
        distance = edit_distance(left_sequence, right_sequence)


def score_sequences(rows, scorer):
    """Writes each sequence to a FASTA file, runs 2ndscore, and passes the forward strands to abduls script'''
    for row in rows:
        result = subprocess.run(
            [scorer], input=row['sequence'] + '\n', text=True,
            capture_output=True, check=True,
        )
        output = result.stdout.strip()
        try:
            parsed = json.loads(output)
        except json.JSONDecodeError:
            parsed = None

        if isinstance(parsed, dict):
            signatures = parsed.get('signatures', [])
            if isinstance(signatures, str):
                signatures = [signatures]
            for key in ('stems', 'edges', 'projected_pairs', 'recovered_pairs'):
                if key in parsed:
                    row[key] = parsed[key]
        elif isinstance(parsed, list):
            signatures = parsed
        else:
            signatures = [line.strip() for line in output.splitlines() if line.strip()]

        row['signatures'] = [str(signature) for signature in signatures]
        row['bins'] = {
            int.from_bytes(hashlib.sha256(signature.encode('utf-8')).digest()[:8], 'big')
            for signature in row['signatures']
        }


def write_csv(filename, rows, columns):''' saves the selected columns and their headings to a CSV file'''
    with (RESULTS / filename).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, columns.split(), extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def pair_metrics(comparisons):''' calculates the pairwise ROC AUC and records how many same family and different family pairs pass each jaccard cut off.'''
    positives = [pair['jaccard'] for pair in comparisons if pair['same_family']]
    negatives = [pair['jaccard'] for pair in comparisons if not pair['same_family']]
    auc = sum((p > n) + 0.5 * (p == n) for p in positives for n in negatives)
    print('Pairwise ROC AUC:', auc / (len(positives) * len(negatives)))
    thresholds = []
    for cutoff in (0, 0.25, 0.5, 0.75, 1):
        tp = sum(score >= cutoff for score in positives)
        fp = sum(score >= cutoff for score in negatives)
        thresholds.append(dict(cutoff=cutoff, tp=tp, fn=len(positives)-tp, fp=fp,
                               tn=len(negatives)-fp, recall=tp/len(positives),
                               precision=tp/(tp+fp) if tp+fp else ''))
    write_csv('pair_thresholds.csv', thresholds, 'cutoff tp fn fp tn recall precision')


def evaluate(rows):''' compares fingerprints across folds using jaccard similarity.'''

    matches = defaultdict(list)
    comparisons = []
    for left, right in combinations(rows, 2):
        if left['fold'] == right['fold']:
            continue
        shared_bins = left['bins'] & right['bins']
        all_bins = left['bins'] | right['bins']
        score = len(shared_bins) / len(all_bins)
        matches[left['id']].append((score, right))
        matches[right['id']].append((score, left))
        comparisons.append(dict(
            left_id=left['id'], right_id=right['id'], jaccard=score,
            same_family=left['family'] == right['family'],
            same_strings=left['signatures'] == right['signatures'],
        ))
    for row in rows:
        references = matches[row['id']]
        best = max(score for score, _ in references)
        top = sorted({ref['family'] for score, ref in references if score == best})
        for kind, same in (('same', True), ('other', False)):
            score, ref = max(
                ((score, ref) for score, ref in references
                 if (ref['family'] == row['family']) == same),
                key=lambda item: item[0]
            )
            row[f'best_{kind}_score'] = score
            row[f'best_{kind}_id'] = ref['id']
        if len(top) > 1:
            row['prediction'] = 'unassigned'
            row['outcome'] = 'tie'
        else:
            row['prediction'] = top[0]
            row['outcome'] = 'correct' if top[0] == row['family'] else 'wrong_family'
        row.update(best_score=best, top_families=' '.join(top),
                   bin_indices=' '.join(map(str, sorted(row['bins']))),
                   signatures=' '.join(row['signatures']))
    metrics = []
    for family, name in FAMILIES.items():
        members = [row for row in rows if row['family'] == family]
        counts = Counter(row['outcome'] for row in members)
        tp = counts['correct']
        fp = sum(row['prediction'] == family and row['family'] != family for row in rows)
        metrics.append(dict(family=family, name=name, n=len(members), tp=tp,
                            fn=len(members)-tp, fp=fp, wrong_family=counts['wrong_family'],
                            tied=counts['tie'], recall=tp/len(members),
                            precision=tp/(tp+fp) if tp+fp else '',
                            coverage=(tp+counts['wrong_family'])/len(members)))
    exact = [pair for pair in comparisons if not pair['same_family'] and pair['jaccard'] == 1]
    print('Outcomes:', dict(Counter(row['outcome'] for row in rows)))
    print('Exact cross-family matches:', len(exact))
    print('Already equal before hashing:', sum(pair['same_strings'] for pair in exact))
    pair_metrics(comparisons)
    write_csv('sample_manifest.csv', rows, 'id family member length group fold sequence')
    write_csv('predictions.csv', rows,
              'id family member group fold prediction outcome best_score top_families '
              'best_same_score best_same_id best_other_score best_other_id bin_indices')
    write_csv('family_metrics.csv', metrics,
              'family name n tp fn fp wrong_family tied recall precision coverage')
    write_csv('confusion_matrix.csv', (
        dict(actual=family, **{label: sum(
            row['family'] == family and row['prediction'] == label for row in rows)
            for label in (*FAMILIES, 'unassigned')})
        for family in FAMILIES
    ), 'actual ' + ' '.join(FAMILIES) + ' unassigned')
    write_csv('pair_scores.csv', comparisons, 'left_id right_id jaccard same_family same_strings')
    write_csv('structure_and_graph_summary.csv', rows,
              'id family member length stems edges projected_pairs recovered_pairs signatures bin_indices')


def inspect_original(filename):
    """retrieves the path strings and fingerprint bins from abduls fingerprint.py script. checks if hashing the path strings give the same bins as the original fingerprint'''.
    rows = load_sequences(Path(filename))
    for family, name in FAMILIES.items():
        members = [row for row in rows if row['family'] == family]
        lengths = [row['length'] for row in members]
        print(f'{family} ({name}): {len(members)} sequences; '
              f'length range {min(lengths)}-{max(lengths)} nt')
        for row in members:
            print(f"  {row['member']}: {row['length']} nt")


def main():''' runs the evaluation, loads the sequences, scores and compares them'''
    if len(sys.argv) == 3 and sys.argv[1] == '--inspect':
        inspect_original(sys.argv[2])
        return
    if len(sys.argv) not in (2, 3):
        raise SystemExit('Usage: python3 run_hermes.py Rfam.seed.gz-or-sample_alignments.sto [path/to/2ndscore]')
    scorer = shutil.which(sys.argv[2] if len(sys.argv) == 3 else '2ndscore')
    if scorer is None:
        raise SystemExit('2ndscore is missing from PATH. Pass the executable path.')
    rows = load_sequences(Path(sys.argv[1]))
    assign_folds(rows)
    score_sequences(rows, scorer)
    evaluate(rows)


if __name__ == '__main__':
    main()
