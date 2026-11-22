import pandas as pd
from cost import segment_cost
from penalty import get_penalty


class DynamicProgramme:
    @staticmethod
    def find_change_point(tcr: pd.DataFrame) -> list[int]:
        """Return zero-based change-point positions for one time-sorted clonotype."""
        n = len(tcr)

        if n <= 1:
            return []

        #initialize penalty
        penalty=-5

        dp = [float("inf")] * (n + 1)
        prev = [0] * (n + 1)
        dp[0] = -penalty  # Cancel the first segment's penalty.

        for end in range(1, n + 1):
            for start in range(end):
                # get tmp seg_cost and penalty
                cost = segment_cost(tcr, start, end)
                tmp_seg=get_seg(end,start,prev)

                candidate = dp[start] + cost + get_penalty(tmp_seg,tcr)

                # if better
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
    
    def get_seg(end: int, start: int, prev: list[int]) -> list[tuple[int, int]]:
        segments = [(start, end)]

        while start > 0:
            end = start
            start = prev[end]
            segments.append((start, end))

        segments.reverse()
        return segments