CTMS1 TCR Change-Point Simulation Dataset

The archive simulated_data.zip contains simulated/train/ and simulated/test/. Each folder contains five tab-separated files covering the same eleven simulation conditions. Each simulated subject has 1,000 clonotypes and nine planned visits.

Training and testing

Each condition has eight training repeats (88 subjects in total) and 20 independent test repeats (220 subjects in total). For example, mixed_ctms contains train_mixed_ctms_01 through train_mixed_ctms_08 and test_mixed_ctms_01 through test_mixed_ctms_20. The two sets use different random seeds.

All eleven training conditions are used to assess performance. DP configurations are ranked primarily by F1 for sustained expansion in mixed_ctms. The two null conditions provide false-positive rates for tie-breaking and are used to calibrate baseline thresholds. The independent test set is reserved for benchmarking with these settings fixed.

How the data were generated

1. Build the true clonotype trajectories. Each mixed repertoire contains 54 focal clonotypes, one for each combination of six trajectories, three reference abundance levels (0.004%, 0.022%, and 0.12%), and three effect multipliers (1.5, 2.5, and 5). For each focal clone, multiply its reference abundance by a random factor drawn uniformly from 0.85 to 1.15. Call the resulting frequency b and the effect multiplier m.

   Focal trajectories by planned visit:
   - Sustained expansion: b at visits 1–4 and b × m at visits 5–9.
   - Sustained contraction: b at visits 1–4 and b / m at visits 5–9.
   - Emergence: zero at visits 1–4 and b × m at visits 5–9.
   - One-visit pulse: b × m at visit 5 and b at all other visits.
   - Longer pulse: b × m at visits 3–6 and b at all other visits.
   - Repeated expansion: b × m at visits 3–4 and 8–9, and b at all other visits.

   Background weights come from a log-normal distribution. The 896 stable background clones divide 70% of the repertoire in proportion to their weights, with each frequency held constant across visits. At each visit, the 50 balancing background clones divide the frequency remaining after accounting for the stable and focal clones. Each balancing clone receives a fixed share of that remainder, so its relative frequency can change as the focal clones expand or contract. Frequencies sum to 100% at every visit.

2. At each visit, draw the 1,000 clonotype counts jointly from a multinomial distribution using the true frequencies and sampling depth. The counts sum to the sampling depth, which is either fixed at 7,500 cells or taken from the nine processed visits of subject CTMS1 (GEO GSE222011). The nine depths are 9,822, 7,513, 9,516, 7,961, 6,681, 2,571, 8,304, 8,473, and 7,332. CTMS1 supplies only the depths. The simulation sets the abundances, effect sizes, response timing, visit dates, and clonotype keys.

3. In the missing-visit conditions, the designated visits are removed from the observed counts. Those visits remain in the sample and truth tables. A count of 0 means that a clonotype was undetected in a sampled visit. A missing visit has sample_total = NA and no count rows.

Simulation conditions

- null_fixed / null_ctms: All clonotype frequencies stay constant, with fixed or CTMS1-based depth.
- mixed_fixed / mixed_ctms: The same underlying mixed trajectories are sampled at fixed or CTMS1-based depth.
- missing_one / missing_two: The mixed_ctms counts are reused with visit 5 or visits 5 and 6 removed. The one-visit pulse occurs at visit 5.
- missing_one_varied / missing_two_varied: Remove one visit (2–8) or two consecutive visits (starting at 2–7) from mixed_ctms. Training uses predefined positions for each repeat. Test positions are balanced as evenly as possible across repeats and shuffled with a fixed seed. Visits 1 and 9 are always retained.
- irregular: The mixed_ctms counts are reused with unevenly spaced simulated visit days. Other conditions use seven-day intervals.
- overdispersed: At each visit, the positive frequencies first fluctuate according to a Dirichlet draw with concentration 2,000, then counts are drawn from a multinomial distribution. Clonotypes with a true frequency of zero stay at zero.
- compositional: One clonotype's simulated absolute cell count increases fivefold starting at visit 5. All other absolute counts stay fixed. Their relative frequencies decrease when the total increases.

Files in train/ and test/

- samples.tsv: One row per planned visit. It records subject_id, sample_id, visit_order, sampling status, sample_total, and simulated_day.
- clonotype_counts.tsv: One row per clonotype per sampled visit. Join to samples.tsv by sample_id to obtain the count and sample_total for each visit. Identify a clonotype within a subject using cdr3_nt, v_gene, and j_gene.
- truth.tsv: The response type and true frequency at each planned visit, including missing visits. change_from_previous_visit = 1 marks a change relative to the preceding planned visit. absolute_cells contains simulated absolute counts in the compositional condition.
- change_points.tsv: Change intervals bounded by consecutive sampled visits. observable_net_change marks an interval whose endpoints have different true frequencies. hidden_return marks a change followed by a return to the original frequency within the interval. planned_change_visits preserves the visit numbers of the underlying changes.
- benchmark_manifest.tsv: One row per simulated subject, with its split, condition, pairing ID, and random seeds. Subjects with the same pair_id share the underlying repertoire and are paired versions of the simulation.

Run the detector on samples.tsv and clonotype_counts.tsv. Use truth.tsv and change_points.tsv after fitting to evaluate the results, and use benchmark_manifest.tsv to summarize performance by condition. If a sustained change starts at visit 5 and only visit 5 is missing, the adjacent sampled visits 4 and 6 define its scoring interval. Report hidden_return events separately because the two observed endpoints have the same true frequency.
