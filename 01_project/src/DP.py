from collections.abc import Callable, Sized
from math import isfinite


class DynamicProgramme:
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
