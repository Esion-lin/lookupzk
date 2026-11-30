"""Compute verifier reuse and link-rate break-even points from paired native medians."""
import argparse
import csv
import math
from pathlib import Path


def comparisons(path):
    groups = {}
    with path.open(newline="") as source:
        for row in csv.DictReader(source):
            group = (row["profile"], row["workload"], int(row["blocks"]), row["seed"])
            pair = groups.setdefault(group, {})
            rounds = int(row["rounds"])
            if rounds in pair:
                raise ValueError(f"duplicate depth {rounds} for {group}")
            pair[rounds] = row
    for (profile, workload, blocks, seed), pair in groups.items():
        direct, folded = pair[0], pair[1]
        if direct["root_bytes"] != folded["root_bytes"]:
            raise ValueError(f"inconsistent public input for {profile}, m={blocks}, seed={seed}")
        saved = int(direct["proof_bytes"]) - int(folded["proof_bytes"])
        extra = float(folded["c_prove_median_ms"]) - float(direct["c_prove_median_ms"])
        gain = float(direct["c_verify_median_ms"]) - float(folded["c_verify_median_ms"])
        if saved > 0 and extra > gain > 0:
            # Serial P + transfer + V, decimal megabits per second; strict improvement below threshold.
            rate = 8 * saved / (1000 * (extra - gain))
            checks = math.floor(extra / gain) + 1
            yield profile, workload, blocks, saved, extra, gain, checks, rate


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", nargs="?", type=Path,
                        default=Path(__file__).with_name("native_scaling.csv"))
    for profile, workload, blocks, saved, extra, gain, checks, rate in comparisons(parser.parse_args().csv):
        print(f"{profile} {workload} m={blocks}: saved={saved:,} B, extra proving={extra:.1f} ms, "
              f"saved per verification={gain:.1f} ms, compute break-even={checks} verifications, "
              f"single-verifier link break-even={rate:.2f} Mbit/s")
