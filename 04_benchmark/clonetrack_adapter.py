"""Use the pinned CloneTrack implementation on normalized count data."""
from numbers import Integral


def clonetrack_pvalues(sample_counts, sample_totals, *, clone_ids=None):
    """Return adjusted p-values for one subject, using the first observed sample.

    Use prepare_clonetrack and score_clonetrack to time conversion separately.
    """
    tracker, clone_ids = prepare_clonetrack(sample_counts, sample_totals, clone_ids=clone_ids)
    return score_clonetrack(tracker, clone_ids)


def prepare_clonetrack(sample_counts, sample_totals, *, clone_ids=None):
    """Convert one subject's observed samples to CloneTrack's count containers.

    Pass chronologically ordered mappings of clone IDs to integer counts.
    Totals represent all eligible counts. Include background clones in the
    mappings so CloneTrack corrects for its original pairwise clone universe.
    """
    if len(sample_counts) != len(sample_totals) or len(sample_counts) < 2:
        raise ValueError("CloneTrack requires at least two observed samples")
    cleaned = []
    for counts, total in zip(sample_counts, sample_totals):
        if not isinstance(total, Integral) or total <= 0:
            raise ValueError("Sample total must be a positive integer")
        if any(not isinstance(count, Integral) or count < 0 for count in counts.values()):
            raise ValueError("Clone counts must be nonnegative integers")
        positive = {clone: int(count) for clone, count in counts.items() if count > 0}
        if sum(positive.values()) != total:
            raise ValueError("Sample counts must cover the complete eligible repertoire")
        cleaned.append(positive)
    if sample_totals[0] < 2:
        raise ValueError("CloneTrack's rescaled baseline total would be zero")

    from CloneTrack.clonetrack.CloneTrack import CloneTrack, ClonesAndCounts

    class CountSample(ClonesAndCounts):
        def get_clones_and_counts(self):
            return self

    tracker = CloneTrack()
    tracker.sample_order = list(range(len(cleaned)))
    tracker.samples = {index: CountSample(counts) for index, counts in enumerate(cleaned)}
    if clone_ids is None:
        clone_ids = dict.fromkeys(clone for counts in sample_counts for clone in counts)
    return tracker, tuple(clone_ids)


def score_clonetrack(tracker, clone_ids):
    tracker.add_expansion_p_value("expansion", baseline_sample=0)
    pvalues = tracker.pvalues["expansion"]
    # Index by clone ID: upstream items() exposes only the significant subset.
    return {clone: float(pvalues[clone]) for clone in clone_ids}
from functools import lru_cache


@lru_cache(maxsize=65536)
def raw_fisher(x, y, baseline, later):
    from scipy.stats import fisher_exact
    return float(fisher_exact([[x, baseline-x], [y, later-y]]).pvalue)


def pairwise_raw(record):
    """Yield eligible raw Fisher comparisons and the observed pair universe."""
    samples, totals = record["sample_counts"], record["sample_totals"]
    baseline = totals[0] // 2
    if baseline <= 0:
        raise ValueError("Rescaled baseline depth must be positive")
    for follow, depth in zip(samples[1:], totals[1:]):
        union = {c for sample in (samples[0], follow) for c, x in sample.items() if x}
        for clone in union:
            x, y = samples[0].get(clone, 0), follow.get(clone, 0)
            if y and x * depth <= y * baseline:
                yield clone, raw_fisher(x, y, baseline, depth), len(union)


def clonetrack_style(record):
    best = dict.fromkeys(record["labels"], 1.0)
    for clone, raw, _ in pairwise_raw(record):
        if clone in best:
            best[clone] = min(best[clone], raw)
    return best
