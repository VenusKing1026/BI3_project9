CTMS1 TCR Change-Point Simulation Dataset

The train/ folder contains five tab-separated files covering eleven simulation conditions with 16 repeats per condition (176 simulated subjects). Each subject has 1,000 clonotypes and nine planned visits.

Development and validation within train/

Each condition has eight development repeats and eight validation repeats. For example, mixed_ctms contains dev_mixed_ctms_01 through dev_mixed_ctms_08 and validation_mixed_ctms_01 through validation_mixed_ctms_08. Both batches are stored in train/ and have split=train in benchmark_manifest.tsv. The subject_id prefix identifies the batch. Development and validation use the same simulation design with different random seeds. In the benchmark, the development batch is used to select the DP configuration and calibrate baseline thresholds. The validation batch is used to compare the fixed methods. When splitting the data, keep all conditions with the same pair_id together.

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

2. At each sampled visit, counts are drawn by sequential conditional binomial sampling, which yields a multinomial joint distribution using the visit's sampling depth and the true clonotype frequencies. The counts sum to the sampling depth. Depth is either fixed at 7,500 or equal to the numbers of cells retained after preprocessing the nine real CTMS1 visits: 9,822, 7,513, 9,516, 7,961, 6,681, 2,571, 8,304, 8,473, and 7,332. CTMS1 supplies these nine depth values. The reference abundances, effect multipliers, response timing, visit dates, and clonotype keys are set by the simulation. The same clonotype key can appear in multiple subjects, so track clonotypes within each subject.
3. In the missing-visit conditions, the designated visits are removed from the observed counts. Those visits remain in the sample and truth tables. A count of 0 means that a clonotype was undetected in a sampled visit. A missing visit has sample_total = NA and no count rows.

Simulation conditions

- null_fixed / null_ctms: All clonotype frequencies stay constant, with fixed or CTMS1-based depth.
- mixed_fixed / mixed_ctms: The same underlying mixed trajectories are sampled at fixed or CTMS1-based depth.
- missing_one / missing_two: The mixed_ctms counts are reused with visit 5 or visits 5 and 6 removed. The one-visit pulse occurs at visit 5.
- missing_one_varied / missing_two_varied: The mixed_ctms counts are reused with one visit (visits 2 to 8) or two consecutive visits (starting at visits 2 to 7) removed. Each position occurs as evenly as possible across repeats. Assignment is shuffled with a fixed seed (20261201, with a separate offset for each condition). The first and last visits remain sampled. These variants assess performance across missing positions. The fixed missing conditions target the change period.
- irregular: The mixed_ctms counts are reused with unevenly spaced simulated visit days. Other conditions use seven-day intervals.
- overdispersed: At each visit, the positive frequencies first fluctuate according to a Dirichlet draw with concentration 2,000, then counts are drawn by sequential conditional binomial sampling. Clonotypes with a true frequency of zero stay at zero.
- compositional: One clonotype's simulated absolute cell count increases fivefold starting at visit 5. All other absolute counts stay fixed. Their relative frequencies decrease when the total increases.

Files in train/

- samples.tsv: One row per planned visit. It records subject_id, sample_id, visit_order, sampling status, sample_total, and simulated_day.
- clonotype_counts.tsv: One row per clonotype per sampled visit. Join to samples.tsv by sample_id to obtain the count and sample_total for each visit. Identify a clonotype within a subject using cdr3_nt, v_gene, and j_gene.
- truth.tsv: The true frequency at each planned visit, including missing visits. change_from_previous_visit = 1 marks a change relative to the preceding planned visit. absolute_cells contains simulated absolute counts in the compositional condition.
- change_points.tsv: Change intervals bounded by consecutive sampled visits. observable_net_change marks an interval whose endpoints have different true frequencies. hidden_return marks a change followed by a return to the original frequency within the interval. planned_change_visits preserves the visit numbers of the underlying changes.
- benchmark_manifest.tsv: One row per simulated subject, with its condition, pairing ID, and random seeds. Subjects with the same pair_id share the underlying repertoire and are paired versions of the simulation.

Run the detector on samples.tsv and clonotype_counts.tsv. Use truth.tsv and change_points.tsv after fitting to evaluate the results, and use benchmark_manifest.tsv to summarize performance by condition. If a change starts at visit 5 and visit 5 is missing, the adjacent sampled visits 4 and 6 define its scoring interval. Report hidden_return events separately because the two observed endpoints have the same true frequency.
