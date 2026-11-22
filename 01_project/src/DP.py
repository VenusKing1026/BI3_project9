import pandas as pd
from cost import segment_cost
from penalty import get_penalty


def get_seg(end: int, start: int, prev: list[int]) -> list[tuple[int, int]]:
    segments = [(start, end)]
    while start > 0:
        end = start
        start = prev[end]
        segments.append((start, end))

    segments.reverse()
    return segments


class DynamicProgramme:
    @staticmethod
    def find_change_point(tcr: pd.DataFrame) -> list[int]:
        """Return zero-based change-point positions for one time-sorted clonotype."""
        n_timepoints = len(tcr)
        if n_timepoints <= 1:
            return []

        dp = [float("inf")] * (n_timepoints + 1)
        prev = [0] * (n_timepoints + 1)
        penalty = [0.0] * (n_timepoints + 1)
        dp[0] = 0.0

        for end in range(1, n_timepoints + 1):
            for start in range(end):
                cost = segment_cost(tcr, start, end)
                tmp_seg = get_seg(end, start, prev)
                tmp_penalty = get_penalty(tmp_seg, tcr)
                candidate = dp[start] - penalty[start] + cost + tmp_penalty

                if candidate < dp[end]:
                    dp[end] = candidate
                    prev[end] = start
                    penalty[end] = tmp_penalty

        segments = get_seg(n_timepoints, prev[n_timepoints], prev)
        return [start for start, _ in segments[1:]]
