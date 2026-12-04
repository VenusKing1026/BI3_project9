from collections.abc import Callable, Sized
from itertools import accumulate
from math import isfinite, log2

from cost import pooled_binomial_cost


class DynamicProgramme:
    @staticmethod
    def brute_force(counts, totals, penalty):
        """Return the best cuts and penalized cost by testing every partition."""
        n = len(counts)
        if n == 0:
            return [], 0.0
        count_prefix = list(accumulate(counts, initial=0))
        total_prefix = list(accumulate(totals, initial=0))
        best_score = float("inf")
        best_cuts = []

        # Each bit represents one possible cut between adjacent visits.
        for mask in range(1 << (n - 1)):
            cuts = []
            for position in range(1, n):
                if mask & (1 << (position - 1)):
                    cuts.append(position)

            score = len(cuts) * penalty
            start = 0
            for end in (*cuts, n):
                score += pooled_binomial_cost(count_prefix[end] - count_prefix[start],
                                              total_prefix[end] - total_prefix[start])
                start = end
            if score < best_score:
                best_score, best_cuts = score, cuts
        return best_cuts, best_score

    @staticmethod
    def find_change_point(
        tcr: Sized,
        segment_cost: Callable[[Sized, int, int], float],
        *,
        penalty: float | Callable[[], float],
    ) -> list[int]:
        """Return zero-based boundaries using a constant cost per change point."""
        if callable(penalty):
            penalty = penalty()
        if not isfinite(penalty) or penalty < 0:
            raise ValueError("penalty must be finite and nonnegative")
        n = len(tcr)

        if n <= 1:
            return []

        dp = [float("inf")] * (n + 1)
        prev = [0] * (n + 1)
        dp[0] = -penalty  # Cancel the first segment's penalty.

        for end in range(1, n + 1):
            for start in range(end):
                candidate = dp[start] + segment_cost(tcr, start, end) + penalty
                if candidate < dp[end]:
                    dp[end] = candidate
                    prev[end] = start

        change_points = []
        end = prev[n]
        while end > 0:
            change_points.append(end)
            end = prev[end]

        change_points.reverse()
        return change_points

    @staticmethod
    def log2_fold_change(left_count, left_total, right_count, right_total):
        """Return the log2 ratio of observed abundances, or None for zero counts."""
        if left_count == 0 or right_count == 0:
            return None
        return log2((right_count / right_total) / (left_count / left_total))
