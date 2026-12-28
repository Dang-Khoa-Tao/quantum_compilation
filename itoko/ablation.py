"""
==============================================================================
Which idea of Itoko helps? Switch commutation and Bridge off, one after the other
==============================================================================

The same chip and circuits as in compare.py, for the "large" and the "qft" circuits.
Here we take the AVERAGE of 10 attempts, not the best of 5. So good luck with one
random start does not count.

    python ablation.py         (a few minutes)

Four versions
-------------
    full            : commutation + Bridge
    no commutation  : gates on the same qubit always wait for each other, as in SABRE
    no Bridge       : only SWAPs
    neither         : both switched off
==============================================================================
"""
import csv
import os
import random

import itoko
from compare import LINKS, N
from evaluate import read_circuit

HERE = os.path.dirname(os.path.abspath(__file__))
commuting_dag = itoko.build_commuting_dag                  # keep the original function


def standard_dag(circuit):
    """Like build_dag in sabre.py, but also for one-qubit gates: no gate commutes."""
    succ = [[] for _ in circuit]
    pred_count = [0] * len(circuit)
    last_on = {}                                           # qubit -> last gate on it
    for i, gate in enumerate(circuit):
        preds = {last_on[a] for a in gate[1:] if a in last_on}
        for p in preds:
            succ[p].append(i)                              # gate i waits for gate p
        pred_count[i] = len(preds)
        for a in gate[1:]:
            last_on[a] = i
    return succ, pred_count


def added_gates(circuit, n, D, use_bridge):
    """Average number of added gates of 10 attempts."""
    total = 0
    for _ in range(10):
        pi = random.sample(range(N), n)                    # random initial mapping
        for gates in (circuit, circuit[::-1], circuit):    # forward, backward, forward
            output, pi = itoko.route_itoko(gates, LINKS, D, pi, use_bridge=use_bridge)
        total += 3 * sum(itoko.count_added(output))
    return total / 10


if __name__ == "__main__":
    with open(os.path.join(HERE, "..", "ha", "results_ha.csv")) as f:
        names = {row["name"]: row["type"] for row in csv.DictReader(f)}
    D = itoko.distance_matrix(N, LINKS)
    versions = {"full": (commuting_dag, True), "no commutation": (standard_dag, True),
                "no Bridge": (commuting_dag, False), "neither": (standard_dag, False)}

    print(f"{'added gates in total':<22}{'large':>8}{'qft':>8}")
    for version, (dag, use_bridge) in versions.items():
        itoko.build_commuting_dag = dag                    # route_itoko uses this one now
        random.seed(0)                                     # same random starts for all versions
        total = {"large": 0, "qft": 0}
        for name, kind in names.items():
            if kind in total:
                circuit = read_circuit(name)
                n = 1 + max(max(gate[1:]) for gate in circuit)
                total[kind] += added_gates(circuit, n, D, use_bridge)
        print(f"{version:<22}{total['large']:>8.0f}{total['qft']:>8.0f}", flush=True)
