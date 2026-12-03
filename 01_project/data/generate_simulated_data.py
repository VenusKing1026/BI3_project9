"""Reproduce the published Project 9 synthetic TCR training and test tables.

Requires Python 3 and NumPy 2.2.4 (the version used for the published data).
No GEO download is needed; only the nine reference sample depths are embedded.

Install: python -m pip install numpy==2.2.4
Run:     python generate_simulated_data.py --output ./simulated_data
One set: python generate_simulated_data.py --output ./simulated_data --split test

Each split contains samples.tsv, clonotype_counts.tsv, truth.tsv,
change_points.tsv, and benchmark_manifest.tsv. Simulated clonotype keys
are deterministic placeholders. Use subject_id as part of the clone key.
"""

import argparse
import csv
import random
import shutil
import tempfile
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path

import numpy as np


N_CLONES = 1000
N_VISITS = 9
MASTER_SEED = 20261126
DEPTH = [9822, 7513, 9516, 7961, 6681, 2571, 8304, 8473, 7332]
# Historical seed batches preserve the IDs and draws of the published data.
SEED_BATCHES = {
    "train": ((1, "dev", 8), (2, "validation", 8)),
    "test": ((3, "test", 20),),
}
EXPECTED_REPEATS = {"train": 16, "test": 20}
MISSING_SEED = 20261201
MISSING_PLANS = {
    "missing_one_varied": [(visit,) for visit in range(2, 9)],
    "missing_two_varied": [(visit, visit + 1) for visit in range(2, 8)],
}
ARMS = [
    ("null_fixed", "null", "fixed", (), False, False),
    ("null_ctms", "null", "ctms", (), False, False),
    ("mixed_fixed", "mixed", "fixed", (), False, False),
    ("mixed_ctms", "mixed", "ctms", (), False, False),
    ("missing_one", "mixed", "ctms", (4,), False, False),
    ("missing_two", "mixed", "ctms", (4, 5), False, False),
    ("irregular", "mixed", "ctms", (), True, False),
    ("overdispersed", "mixed", "ctms", (), False, True),
    ("compositional", "compositional", "ctms", (), False, False),
]
PATTERNS = ["sustained_up", "sustained_down", "emergent", "short_pulse", "long_pulse", "repeated"]
PROFILES = {
    "sustained_up": [0,0,0,0,1,1,1,1,1],
    "sustained_down": [0,0,0,0,1,1,1,1,1],
    "emergent": [0,0,0,0,1,1,1,1,1],
    "short_pulse": [0,0,0,0,1,0,0,0,0],
    "long_pulse": [0,0,1,1,1,1,0,0,0],
    "repeated": [0,0,1,1,0,0,0,1,1],
}
BANDS = [("rare", 0.00004), ("middle", 0.00022), ("higher", 0.0012)]
MAGNITUDES = [("weak", 1.5), ("moderate", 2.5), ("strong", 5.0)]
IRREGULAR_DAYS = [0, 4, 13, 19, 35, 41, 66, 90, 127]
KEYS = [
    ("TGTGCC" + "".join("ACGT"[(i >> shift) & 3] for shift in range(26, -1, -2)) + "TTC", "TRBV19", "TRBJ2-6")
    for i in range(N_CLONES)
]
HEADERS = {
    "samples": ["subject_id","sample_id","visit_order","status","sample_total","simulated_day"],
    "clonotype_counts": ["sample_id","cdr3_nt","v_gene","j_gene","count"],
    "truth": ["subject_id","sample_id","visit_order","cdr3_nt","v_gene","j_gene","scenario",
              "abundance_band","effect_band","true_frequency","absolute_cells","change_from_previous_visit"],
    "change_points": ["subject_id","cdr3_nt","v_gene","j_gene","left_visit","right_visit",
                      "planned_change_visits","n_planned_changes","left_frequency","right_frequency","direction","status"],
    "benchmark_manifest": ["subject_id","split","condition","pair_id","repertoire_seed","sampling_seed",
                           "depth_scheme","missing_visits","sampling_model","clone_count"],
}

def repertoire(family, seed):
    """Create the latent frequency profiles, labels, and optional absolute counts."""
    rng = np.random.default_rng(seed)
    first = rng.lognormal(0, 1.65, N_CLONES)
    first /= first.sum()
    labels = [("stable_background", "", "")] * N_CLONES
    frequencies = np.repeat(first[None, :], N_VISITS, axis=0)
    if family == "null":
        return frequencies, labels, None
    if family == "compositional":
        absolute = np.maximum(1, np.rint(first * 100000)).astype(int)
        driver = int(np.argmax(absolute))
        levels = np.repeat(absolute[None, :], N_VISITS, axis=0)
        levels[4:, driver] *= 5
        labels = [("compositional_shift", "", "")] * N_CLONES
        labels[driver] = ("absolute_expansion", "", "fivefold_absolute")
        return levels / levels.sum(axis=1, keepdims=True), labels, levels

    focal = []
    for pattern in PATTERNS:
        for band, base in BANDS:
            for strength, multiplier in MAGNITUDES:
                low = base * rng.uniform(0.85, 1.15)
                before, after = low, low * multiplier
                if pattern == "sustained_down":
                    after = low / multiplier
                if pattern == "emergent":
                    before = 0.0
                focal.append(np.where(PROFILES[pattern], after, before))
                labels[len(focal) - 1] = (pattern, band, strength)

    n = len(focal)
    fixed = first[n:-50]
    frequencies[:, :n] = np.asarray(focal).T
    frequencies[:, n:-50] = fixed / fixed.sum() * 0.70
    reserve = 1 - frequencies[:, :-50].sum(axis=1)
    assert np.all(reserve > 0)
    frequencies[:, -50:] = reserve[:, None] * (first[-50:] / first[-50:].sum())
    labels[-50:] = [("balancing_background", "", "")] * 50
    return frequencies, labels, None

def draw(freq, seed, depths, dispersed):
    """Sample each visit with sequential binomial draws, optionally overdispersed."""
    rng = np.random.default_rng(seed)
    observed = []
    for p, n in zip(freq, depths):
        if dispersed:
            positive = p > 0
            fluctuating = np.zeros_like(p)
            fluctuating[positive] = rng.dirichlet(p[positive] * 2000)
            p = fluctuating
        # Sequential conditional binomials preserve the fixed visit total while
        # yielding the same joint count model as multinomial sampling.
        counts = np.zeros_like(p, dtype=int)
        remaining = n
        remaining_probability = 1.0
        for i, probability in enumerate(p[:-1]):
            conditional_probability = (probability / remaining_probability
                                       if remaining_probability > 0 else 0.0)
            counts[i] = rng.binomial(remaining, conditional_probability)
            remaining -= counts[i]
            remaining_probability -= probability
        counts[-1] = remaining
        assert counts.sum() == n and np.all(counts[p == 0] == 0)
        observed.append(counts)
    return observed

def write_subject(w, split, subject, arm, pair, seed, draw_seed, data):
    """Write the sample, observation, and truth rows for a base condition."""
    name, family, depth_mode, missing, irregular, dispersed = arm
    frequencies, labels, absolute = data
    assert np.all(frequencies >= 0) and np.allclose(frequencies.sum(axis=1), 1)
    depths = [7500] * N_VISITS if depth_mode == "fixed" else DEPTH
    observed = draw(frequencies, draw_seed, depths, dispersed)
    days = IRREGULAR_DAYS if irregular else list(range(0, 63, 7))
    w["benchmark_manifest"].writerow([subject, split, name, pair, seed, draw_seed, depth_mode,
                                      ",".join(str(i+1) for i in missing),
                                      "dirichlet_multinomial_c2000" if dispersed else "binomial_sequential", N_CLONES])
    changes = np.vstack([np.zeros(N_CLONES, dtype=bool), np.abs(np.diff(frequencies, axis=0)) > 1e-12])
    assert np.all(~changes[:, [i for i, label in enumerate(labels) if label[0] == "stable_background"]])
    usable = [i for i in range(N_VISITS) if i not in missing]
    for i in range(N_VISITS):
        sample = f"{subject}_V{i+1:02}"
        valid = i in usable
        w["samples"].writerow([subject, sample, i+1, "sampled" if valid else "missing",
                               depths[i] if valid else "NA", days[i]])
        if valid:
            w["clonotype_counts"].writerows((sample, *key, n) for key, n in zip(KEYS, observed[i]))
        w["truth"].writerows((subject, sample, i+1, *key, *labels[j], format(p, ".16g"),
                              absolute[i,j] if absolute is not None else "NA", int(changes[i,j]))
                             for j, (key, p) in enumerate(zip(KEYS, frequencies[i])))
    for left, right in zip(usable, usable[1:]):
        for j in np.flatnonzero(np.any(changes[left+1:right+1], axis=0)):
            events = np.flatnonzero(changes[left+1:right+1,j]) + left+2
            p, q = frequencies[left,j], frequencies[right,j]
            direction = "up" if q-p > 1e-12 else "down" if p-q > 1e-12 else "none"
            status = "observable_net_change" if direction != "none" else "hidden_return"
            w["change_points"].writerow([subject, *KEYS[j], left+1, right+1,
                ",".join(map(str, events)), len(events), format(p,".16g"), format(q,".16g"), direction, status])
    assert usable[0] == 0 and usable[-1] == 8

def lines(folder, name):
    with (folder / (name + ".tsv")).open(encoding="utf8") as f:
        yield from csv.DictReader(f, delimiter="\t")

def append(folder, name, rows):
    # Some row generators read the base table. Finish those reads before
    # appending so they never encounter their own newly generated rows.
    with tempfile.TemporaryFile(mode="w+t", encoding="utf-8", newline="") as pending:
        csv.writer(pending, delimiter="\t", lineterminator="\n").writerows(rows)
        pending.seek(0)
        with (folder / (name + ".tsv")).open("a", encoding="utf-8", newline="") as table:
            shutil.copyfileobj(pending, table)


def append_varied_missing(folder, split):
    """Mask balanced visit positions in paired copies of the complete observations.

    The three source tables are read at their original length before appending
    to the same files. Each lookup selects only the original complete cases.
    """
    repeats = EXPECTED_REPEATS[split]
    offset = int(split == "test")
    base = {r["subject_id"]: r for r in lines(folder, "benchmark_manifest") if r["condition"] == "mixed_ctms"}
    assert len(base) == repeats
    specs = defaultdict(list)
    metadata = []
    for arm_id, (condition, options) in enumerate(MISSING_PLANS.items()):
        rng = random.Random(MISSING_SEED + offset * 100 + arm_id)
        available = options.copy()
        rng.shuffle(available)
        assignments = (available * (repeats // len(available) + 1))[:repeats]
        rng.shuffle(assignments)
        frequencies = Counter(assignments)
        assert len(frequencies) == len(options) and max(frequencies.values()) - min(frequencies.values()) <= 1
        print(split, condition, sorted(frequencies.items()), flush=True)
        for old, gap in zip(sorted(base), assignments):
            new = old.replace("mixed_ctms", condition)
            specs[old].append((new, gap))
            record = base[old].copy()
            record.update(subject_id=new, condition=condition, missing_visits=",".join(map(str,gap)))
            metadata.append(record.values())
    append(folder, "benchmark_manifest", metadata)

    lookup = {}
    depths = {}
    sample_rows = []
    for row in lines(folder, "samples"):
        if row["subject_id"] not in specs:
            continue
        visit = int(row["visit_order"])
        assert row["status"] == "sampled"
        for new, gap in specs[row["subject_id"]]:
            sample = f"{new}_V{visit:02}"
            missing = visit in gap
            record = row.copy()
            record.update(subject_id=new, sample_id=sample, status="missing" if missing else "sampled",
                          sample_total="NA" if missing else row["sample_total"])
            sample_rows.append(record.values())
            if not missing:
                lookup.setdefault(row["sample_id"], []).append(sample)
                depths[sample] = int(row["sample_total"])
    assert len(sample_rows) == repeats * 18 and len(depths) == repeats * 15
    append(folder, "samples", sample_rows)

    nrows, totals = Counter(), Counter()
    def copied_counts():
        for row in lines(folder, "clonotype_counts"):
            for new_sample in lookup.get(row["sample_id"], ()):
                record = row.copy()
                record["sample_id"] = new_sample
                nrows[new_sample] += 1
                totals[new_sample] += int(row["count"])
                yield record.values()
    append(folder, "clonotype_counts", copied_counts())
    assert totals == depths and set(nrows.values()) == {N_CLONES}

    true_frequencies = defaultdict(lambda: defaultdict(dict))
    def copied_truth():
        for row in lines(folder, "truth"):
            old = row["subject_id"]
            if old not in specs:
                continue
            visit = int(row["visit_order"])
            key = tuple(row[f] for f in ("cdr3_nt", "v_gene", "j_gene"))
            values = true_frequencies[old][key]
            assert visit not in values
            values[visit] = (row["true_frequency"], row["change_from_previous_visit"] == "1")
            for new, _ in specs[old]:
                record = row.copy()
                record.update(subject_id=new, sample_id=f"{new}_V{visit:02}")
                yield record.values()
    append(folder, "truth", copied_truth())
    assert len(true_frequencies) == repeats
    cp_counts = Counter()
    def change_intervals():
        for old, clones in true_frequencies.items():
            assert len(clones) == N_CLONES
            for new, gap in specs[old]:
                observed = [i for i in range(1, N_VISITS + 1) if i not in gap]
                for key, trajectory in clones.items():
                    assert len(trajectory) == N_VISITS
                    for left, right in zip(observed, observed[1:]):
                        events = [i for i in range(left+1,right+1) if trajectory[i][1]]
                        if not events:
                            continue
                        p, q = trajectory[left][0], trajectory[right][0]
                        delta = float(q) - float(p)
                        direction = "up" if delta > 1e-12 else "down" if delta < -1e-12 else "none"
                        status = "hidden_return" if direction == "none" else "observable_net_change"
                        cp_counts[status] += 1
                        yield [new, *key, left, right, ",".join(map(str,events)), len(events), p,q,direction,status]
    append(folder, "change_points", change_intervals())
    print(split, "added", len(metadata), "valid", len(depths), "missing", len(sample_rows)-len(depths), dict(cp_counts), flush=True)


def write_base_tables(folder, split):
    """Generate the nine original conditions in their published row order."""
    with ExitStack() as stack:
        writers = {}
        for name, header in HEADERS.items():
            stream = stack.enter_context(
                (folder / (name + ".tsv")).open("w", newline="", encoding="utf-8")
            )
            writers[name] = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writers[name].writerow(header)

        for batch_id, label, repeats in SEED_BATCHES[split]:
            for repeat in range(1, repeats + 1):
                batch_seed = MASTER_SEED + batch_id * 1_000_000 + repeat * 1_000
                families = {}
                for index, family in enumerate(("null", "mixed", "compositional"), start=1):
                    seed = batch_seed + index * 100
                    families[family] = seed, repertoire(family, seed)
                for arm in ARMS:
                    name, family, depth_mode, _, _, dispersed = arm
                    seed, data = families[family]
                    sampling_offset = 3 if dispersed else 2 if depth_mode == "ctms" else 1
                    write_subject(
                        writers, split, f"{label}_{name}_{repeat:02}", arm,
                        f"{label}_{family}_{repeat:02}", seed, seed + sampling_offset, data,
                    )


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output", type=Path, required=True, help="Directory for the generated TSVs")
    parser.add_argument("--split", choices=("train", "test", "both"), default="both")
    args = parser.parse_args()

    splits = ("train", "test") if args.split == "both" else (args.split,)
    for split in splits:
        if (args.output / split).exists():
            parser.error(f"{args.output / split} already exists. Choose a fresh output directory.")
    args.output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".simulation-", dir=args.output) as staging:
        for split in splits:
            folder = Path(staging) / split
            folder.mkdir()
            write_base_tables(folder, split)
            append_varied_missing(folder, split)
        for split in splits:
            (Path(staging) / split).rename(args.output / split)
            print(f"Wrote {args.output / split}")


if __name__ == "__main__":
    main()
