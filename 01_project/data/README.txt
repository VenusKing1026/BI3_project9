Project 9 | Simulated longitudinal TCR repertoires
==================================================

Use these data to evaluate whether a detector can identify changes in the
relative abundance of T-cell receptor (TCR) clonotypes across repeated visits.
The simulation supplies both sampled cell counts and the underlying truth.

Getting started
---------------

From the repository root, extract the supplied archive with

    python -m zipfile -e 01_project/data/simulated_data.zip 01_project/data

This creates 01_project/data/simulated/train/ and .../simulated/test/.
Each directory contains the five TSV files described below. Use a fresh
destination if a previous simulation is already present.

To reproduce the data from scratch, run these commands from the repository
root with Python 3 and the reference NumPy version.

    python -m pip install numpy==2.2.4
    python 01_project/data/generate_simulated_data.py --output reproduced/simulated --split both

The generator creates train/ and test/ inside the specified output directory.
Use --split train or --split test for one cohort. Existing split directories
are protected against overwriting. The generator embeds the nine reference
depths and requires no external data download.

Cohorts and units of analysis
-----------------------------

Split     Scenarios    Repeats per scenario    Subject records    Trajectories
train         11                  8                    88              88,000
test          11                 20                   220             220,000

Each subject record contains 1,000 clonotypes and nine scheduled visits.
For example, train_mixed_ctms_01 through train_mixed_ctms_08 are the eight
training repeats of the complete, CTMS1-depth mixed scenario.

Training and test use distinct repertoire and sampling seeds. Within a split,
records sharing a pair_id reuse the same underlying repertoire. For example,
train_mixed_ctms_01 and train_missing_two_01 share train_mixed_01. Their
observations agree at all retained visits. Treat these as paired conditions
when comparing scenarios or estimating uncertainty.

The final data use train_ and test_ identifiers. The final benchmark reads
the extracted directories and uses the split and condition fields in the
manifest. Earlier scripts that filter for dev_ or validation_ identifiers
or expect a "simulated data/" ZIP prefix require the updated benchmark code.

Detector inputs and evaluation tables
-------------------------------------

The detector reads the first two tables. Join them on sample_id and order
visits by visit_order. A trajectory is identified by the combination of
subject_id, cdr3_nt, v_gene and j_gene. The clonotype keys are synthetic
placeholders and recur across subjects.

1. samples.tsv
   One row per planned visit. Records subject_id, sample_id, visit_order,
   status, sample_total and simulated_day. The sampling depth sample_total
   is the number of cells sampled at that visit.

2. clonotype_counts.tsv
   One row per clonotype per sampled visit. Counts sum to sample_total.
   A count of zero means the visit was sampled and the clonotype was
   undetected. A missing visit has status=missing and sample_total=NA in
   samples.tsv, with no corresponding count rows.

3. truth.tsv
   One row per clonotype per planned visit, including missing visits.
   The scenario field gives the clone's response type. true_frequency is
   its underlying proportion. change_from_previous_visit compares adjacent
   planned visits. absolute_cells is populated in the compositional scenario.

4. change_points.tsv
   Each row covers an interval between consecutive sampled visits that
   contains at least one underlying change. planned_change_visits lists the
   original change positions. observable_net_change means the endpoint
   frequencies differ. hidden_return means the trajectory changed and
   returned to its starting frequency during the gap. For example, a pulse
   confined to a missing visit 5 is hidden between visits 4 and 6. Exclude
   hidden returns from observable change-point counts.

5. benchmark_manifest.tsv
   One row per subject record. The condition field identifies the sampling
   or simulation scenario. Use subject_id to join tables and pair_id to
   match scenarios. The manifest also records split, random seeds, depth
   scheme, missing visits, sampling model and clone count.

How the simulation works
------------------------

Sampling depths are either 7,500 cells at every visit or the retained cell
counts from the nine visits of subject CTMS1 (GEO GSE222011), in order

    9,822  7,513  9,516  7,961  6,681  2,571  8,304  8,473  7,332

CTMS1 supplies the depth profile. Response patterns, baseline proportions,
effect sizes, visit days and clonotype identities are simulation settings.

Each mixed repertoire contains 54 focal clonotypes. The generator crosses
six patterns with three reference frequencies (0.004%, 0.022%, 0.12%) and
three effect multipliers m (1.5, 2.5, 5). Each focal clone has its own scale
b, obtained by multiplying the reference frequency by a uniform draw from
0.85 to 1.15. The abundance band records this design assignment throughout
the trajectory. For emergent clones the pre-response frequency is zero.

Response type     True frequency by planned visit
sustained_up      b at 1-4, then b*m at 5-9
sustained_down    b at 1-4, then b/m at 5-9
emergent          0 at 1-4, then b*m at 5-9
short_pulse       b*m at 5 only, b elsewhere
long_pulse        b*m at 3-6, b elsewhere
repeated          b*m at 3-4 and 8-9, b elsewhere

Background weights follow a log-normal distribution with log-scale mean 0
and standard deviation 1.65. The 896 stable background clones share 70% of
the repertoire in fixed proportions. The remaining 50 background clones
divide the residual frequency after accounting for focal and stable clones.
Their frequencies can shift as focal clones change. All frequencies sum to
one at every visit.

At each visit the generator draws the 1,000 counts jointly from a multinomial
distribution with the specified depth and frequency vector. In the
overdispersed condition it first draws a visit-specific probability vector
from a Dirichlet distribution with concentration 2,000 and mean equal to
the underlying positive frequencies. Zero-frequency clones stay at zero.
This gives Dirichlet-multinomial counts. Missingness is applied after sampling.

The 11 scenarios
----------------

null_fixed          Constant frequencies, fixed depth.
null_ctms           Constant frequencies, CTMS1 depths.
mixed_fixed         Six focal response patterns, fixed depth.
mixed_ctms          Same mixed repertoire, CTMS1 depths, complete visits.
missing_one         Mask visit 5 of mixed_ctms.
missing_two         Mask visits 5 and 6 of mixed_ctms.
missing_one_varied  Mask one interior visit, with positions varying by repeat.
missing_two_varied  Mask two consecutive interior visits, varying by repeat.
irregular           Reuse mixed_ctms counts at unevenly spaced visit days.
overdispersed       Use Dirichlet-multinomial sampling at CTMS1 depths.
compositional       Increase one clone's absolute count fivefold from visit 5.

For the varied conditions, train uses the fixed assignments in TRAIN_MISSING.
Test uses balanced, shuffled assignments over visits 2-8 for one missing
visit and start visits 2-7 for two. Visits 1 and 9 are always retained.
The usual schedule is every seven days from day 0. The irregular days are
0, 4, 13, 19, 35, 41, 66, 90 and 127. Visit order is identical across these
schedules, so a detector using only visit order sees the same count series.

In the compositional scenario, the initially largest clone expands while
all other absolute counts stay fixed. Normalising by the new total reduces
the relative frequencies of the remaining clones.

How the final benchmark uses the data
-------------------------------------

Training evaluates 16 DP configurations across all 88 records. The primary
ranking uses clone-level F1 for sustained expansion in mixed_ctms. Its eight
repeats contain 72 sustained_up positives (nine per repeat). Ties are broken
by higher precision, lower pure-null false-positive rate, preference for
Fisher's exact test and then filename. The two null scenarios provide 16,000
negative trajectories for estimating false positives and calibrating the
adjacent fold-change and CloneTrack-style thresholds.

best_DP_selection.csv reports the primary ranking. overall_dp_metrics.csv
summarises each configuration across all 11 training scenarios. The selected
configuration uses Fisher's exact test, a linear penalty with c = 1 and a
Benjamini-Hochberg threshold of 0.05.

The independent test benchmark applies the frozen settings to all 220 test
records and compares DP, brute force, adjacent fold change and CloneTrack-style
detection. The classification target is the sustained_up label in truth.tsv.
For DP and brute force, any significant boundary flags a clone. A clone can
therefore count as detected even if its boundary is misplaced. A separate
analysis uses change_points.tsv to assess observable change counts and
locations. The multiple-change-point figure uses the mixed_ctms test records.
