"""Make the five dissertation figures from the files in results/."""
from collections import defaultdict
import csv

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, PathPatch
from matplotlib.path import Path as DrawPath

from run_hermes import FAMILIES, RESULTS as ROOT, graph_edges, read_original

INK = '#152635'
TEAL = '#087768'
ORANGE = '#ae5420'
GREY = '#8794a1'
PURPLE = '#62418c'
PAPER = '#ffffff'

CASES = [
    ('correct_match', 'Correct SAM-I assignment',
     'Same-family Jaccard 1.00 · Best other-family Jaccard 0.71',
     ['s001', 's018']),
    ('wrong_family_match', 'SAM-I assigned to c-di-GMP-I',
     'Best SAM-I match 0.90 · c-di-GMP-I match 1.00',
     ['s012', 's020', 's083']),
    ('tied_match', 'Purine query with tied best matches',
     'Purine and glycine examples each scored 1.00 against the query',
     ['s045', 's028', 's061']),
]


def read_rows(name): """ This function saves the results to a csv file."""
    with (ROOT / name).open() as handle:
        return list(csv.DictReader(handle))


def clean_axes(axis):""" This function tidies the plot by removing the top and right borders, and formatting the remaining tick labels"""
    for which in ('right', 'top'):
        axis.spines[which].set_visible(False)
    for which in ('left', 'bottom'):
        axis.spines[which].set_color('#bac3cb')
    axis.tick_params(colors=INK, labelsize=10)


def plot_pair_distribution():""" this function plots the Jaccard similarity scores for pairs from the same family and pairs from diiferent families."""
    rows = read_rows('pair_scores.csv')
    same_family_scores = [float(row['jaccard']) for row in rows if row['same_family'] == 'True']
    different_family_scores = [float(row['jaccard']) for row in rows if row['same_family'] == 'False']
    fig, axis = plt.subplots(figsize=(8.2, 3.8))
    fig.patch.set_facecolor(PAPER)
    bins = [x / 20 for x in range(21)]
    groups = [
        (same_family_scores, 'Same family (1,000 pairs)', TEAL),
        (different_family_scores, 'Different families (3,000 pairs)', ORANGE),
    ]
    for scores, label, color in groups:
        # Use percentages because the two groups contain different numbers of pairs.
        weights = [100 / len(scores)] * len(scores)
        axis.hist(scores, bins, weights=weights,
                  histtype='step', linewidth=2.2, label=label, color=color)
    clean_axes(axis)
    axis.set_xlim(0, 1.015)
    axis.set_xlabel('Jaccard similarity', fontsize=11, color=INK)
    axis.set_ylabel('Pairs in each score bin (%)', fontsize=11, color=INK)
    axis.set_xticks([0, 0.25, 0.50, 0.75, 1.0])
    axis.grid(axis='y', linewidth=.7, color='#e4e9ed')
    axis.set_axisbelow(True)
    axis.legend(frameon=False, loc='lower left', bbox_to_anchor=(0, 1.015),
                ncol=2, borderaxespad=0, fontsize=10.5)
    fig.subplots_adjust(left=.13, right=.97, top=.83, bottom=.19)
    fig.savefig(ROOT / 'pair_score_distributions.png', dpi=230)
    plt.close(fig)


def plot_case(stem, title, subtitle, ids, summaries, annotated):""" This function draws the annotated base pairs as arcs. the colours show which non pseudoknot pairs were found in the candidate stems, and the dashed arcs represent pseudoknot pairs. """
    fig, axes = plt.subplots(len(ids), 1, sharex=True, figsize=(8.5, 2.0 + 1.25*len(ids)))
    fig.patch.set_facecolor(PAPER)
    longest_sequence = max(int(summaries[sample_id]['length']) for sample_id in ids)
    for position, (axis, sample_id) in enumerate(zip(axes, ids)):
        summary = summaries[sample_id]
        sequence_length = int(summary['length'])
        axis.hlines(0, 1, sequence_length, linewidth=1.0, color='#b9c1cb', zorder=2)
        pairs = sorted(annotated[sample_id], key=lambda row: (row['found_in_candidate'], row['pseudoknot']))
        for row in pairs:
            left, right = int(row['left_nt']), int(row['right_nt'])
            is_pseudoknot = row['pseudoknot'] == 'True'
            was_found = row['found_in_candidate'] == 'True'
            height = 1.18*(right-left)**.56
            curve = DrawPath([(left, 0), ((left+right)/2, height), (right, 0)],
                             [DrawPath.MOVETO, DrawPath.CURVE3, DrawPath.CURVE3])
            color = PURPLE if is_pseudoknot else (TEAL if was_found else GREY)
            axis.add_patch(PathPatch(curve, facecolor='none', edgecolor=color,
                                     linestyle=(0, (4, 2)) if is_pseudoknot else '-',
                                     linewidth=1.15 if is_pseudoknot or was_found else 0.78,
                                     alpha=.95, zorder=4 if is_pseudoknot or was_found else 3))
        label = 'Query' if position == 0 else 'Reference'
        family = FAMILIES[summary['family']]
        axis.text(.002, .91, f'{label}  {family} ({sample_id})', transform=axis.transAxes,
                  ha='left', va='top', fontsize=11, color=INK, fontweight='bold')
        axis.text(.998, .91,
                  f"{summary['recovered_pairs']}/{summary['projected_pairs']} annotated pairs in candidates",
                  transform=axis.transAxes, ha='right', va='top', fontsize=9.7, color=INK)
        axis.set_ylim(-.8, .7*(longest_sequence**.56)+4.4)
        axis.set_yticks([])
        for which in ('right', 'top', 'left'):
            axis.spines[which].set_visible(False)
        axis.spines['bottom'].set_color('#c2cbd2')
        axis.spines['bottom'].set_visible(position == len(ids)-1)
        axis.tick_params(axis='x', bottom=position == len(ids)-1, labelsize=9.5, colors=INK)
    axes[-1].set_xlim(0, longest_sequence + 2)
    axes[-1].set_xticks([1] + list(range(20, longest_sequence, 20)))
    axes[-1].set_xlabel('Position in ungapped aptamer (5′ to 3′)', fontsize=10, color=INK)
    fig.text(.085, .965, title, fontweight='bold', fontsize=16, va='top', color=INK)
    fig.text(.085, .907, subtitle, fontsize=10.8, va='top', color=INK)
    handles = [Line2D([0], [0], color=TEAL, lw=1.6, label='Annotated and found in candidate'),
               Line2D([0], [0], color=GREY, lw=1.6, label='Annotated only')]
    if any(row['pseudoknot'] == 'True' for name in ids for row in annotated[name]):
        handles.append(Line2D([0], [0], color=PURPLE, linestyle=(0, (4, 2)), lw=1.6,
                              label='Pseudoknot annotation'))
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.5,.025),
               ncol=len(handles), frameon=False, fontsize=9.5)
    fig.subplots_adjust(left=.085, right=.95, top=.84, bottom=.19 if len(ids)==2 else .155, hspace=.25)
    fig.savefig(ROOT / f'{stem}.png', dpi=235)
    plt.close(fig)


def plot_wrong_pair_graphs():""" this puts the candidate stem graphs for s012 and s083 on the same scale"""
    samples = [('s012', 'SAM-I'), ('s083', 'c-di-GMP-I')]
    fig, axes = plt.subplots(1, 2, figsize=(8.7, 5.5))
    palette = ['#eef1f4', TEAL, ORANGE, PAPER]
    for axis, (sample, family) in zip(axes, samples):
        state, _ = read_original(ROOT / 'runs' / f'{sample}.out')
        edges = graph_edges(state)
        stem_count = len(state['palindrome'])
        # Both panels use the same scale. White cells sit outside the smaller graph.
        image = np.full((46, 46), 3)
        image[:stem_count, :stem_count] = 0
        for (source, target), label in edges.items():
            image[source, target] = {'S': 1, 'O': 2}[label]
        axis.imshow(image, cmap=ListedColormap(palette), vmin=0, vmax=3, interpolation='none')
        last_cell = stem_count - .5
        axis.plot([-.5, last_cell, last_cell, -.5, -.5],
                  [-.5, -.5, last_cell, last_cell, -.5], color='#a3afb9', lw=.85)
        for (source, target), label in edges.items():
            if label == 'O':
                axis.scatter(target, source, s=29, facecolors='none', edgecolors=ORANGE, linewidths=1.4)
        ticks = [0] + [x-1 for x in range(10, stem_count+1, 10)]
        axis.set_xticks(ticks, [str(x+1) for x in ticks])
        axis.set_yticks(ticks, [str(x+1) for x in ticks])
        axis.set_xlabel('Target candidate stem', fontsize=10)
        axis.set_ylabel('Source candidate stem', fontsize=10)
        axis.set_title(f'{family} ({sample})\n{stem_count} stems · {len(edges)} edges',
                       loc='left', fontsize=11, pad=8)
        axis.tick_params(length=0, labelsize=9)
        for spine in axis.spines.values():
            spine.set_visible(False)
    fig.text(.085, .96, 'Candidate-stem graphs for the incorrect match',
             color=INK, fontsize=16, fontweight='bold', va='top')
    fig.text(.085, .905, 'Both graphs produce the same set of path strings.',
             color=INK, fontsize=10.8, va='top')
    fig.legend(handles=[Patch(color=TEAL, label='Serial edge (S)'),
                        Patch(color=ORANGE, label='Overlap edge (O)'),
                        Patch(color=palette[0], label='No edge')],
               loc='lower center', bbox_to_anchor=(.5, .048), ncol=3, frameon=False, fontsize=10)
    fig.subplots_adjust(left=.085, right=.95, top=.77, bottom=.18, wspace=.35)
    fig.savefig(ROOT / 'wrong_pair_candidate_graphs.png', dpi=230)
    plt.close(fig)



def main():"""This reads the sequence summaries and groups the annotated base pairs by sample ID."""
    summaries = {row['id']: row for row in read_rows('structure_and_graph_summary.csv')}
    annotated = defaultdict(list)
    for row in read_rows('secondary_structure_pairs.csv'):
        annotated[row['id']].append(row)
    plot_pair_distribution()
    plot_wrong_pair_graphs()
    for stem, title, subtitle, ids in CASES:
        plot_case(stem, title, subtitle, ids, summaries, annotated)


if __name__ == '__main__':
    main()

