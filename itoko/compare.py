"""
==============================================================================
Itoko against SABRE and HA, on the same 26 benchmarks and the same chip
==============================================================================

All three methods get the same conditions (see ../ha/evaluate.py):
    repeat 5 times:
        random initial mapping
        route forward, backward, forward
    keep the best of the 5 attempts (fewest added gates)

So this compares only the routing. The simple start of the Itoko paper (0→0,
1→1, ...) is not used here. The chip is IBM Q20 Tokyo. The numbers of SABRE and
HA are read from ../ha/results_ha.csv.

Columns of the result
---------------------
    n          : number of logical qubits
    g_ori      : number of gates in the original circuit
    g          : added gates           (1 SWAP = 3 added gates, 1 Bridge = 3 added gates)
    bridges    : how many of the insertions of Itoko are Bridges
    t          : time of the best attempt of Itoko (all three passes), in seconds
    vs SABRE, vs HA : change of the added gates in %. Negative = Itoko is better

How to run
----------
    python compare.py                  all 26 circuits
    python compare.py qft_10 rd84_142  only these circuits
==============================================================================
"""
import csv
import os
import random
import sys
import time

from evaluate import read_circuit
from itoko import count_added, distance_matrix, gate_type, route_itoko

HERE = os.path.dirname(os.path.abspath(__file__))

# --- The chip: IBM Q20 Tokyo, the same as in ../sabre/evaluate.py ---
N = 20
LINKS = [
    (0, 1), (1, 2), (2, 3), (3, 4),                      # row 1
    (5, 6), (6, 7), (7, 8), (8, 9),                      # row 2
    (10, 11), (11, 12), (12, 13), (13, 14),              # row 3
    (15, 16), (16, 17), (17, 18), (18, 19),              # row 4
    (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),              # row 1 - row 2
    (5, 10), (6, 11), (7, 12), (8, 13), (9, 14),         # row 2 - row 3
    (10, 15), (11, 16), (12, 17), (13, 18), (14, 19),    # row 3 - row 4
    (1, 7), (2, 6), (3, 9), (4, 8),                      # diagonals
    (5, 11), (6, 10), (7, 13), (8, 12),
    (11, 17), (12, 16), (13, 19), (14, 18),
]


# --- Helper: is the new circuit correct? ---
def check(circuit, output, start):
    """
    Go through the new circuit and stop with an error if
      * two qubits of a gate have no link,
      * a gate is missing, or runs before a gate that it must wait for.

    The order may change, but only between gates that commute. So every qubit has
    a list of groups (see build_commuting_dag), and only a gate of its first group
    may run.

    Parameters
    ----------
    circuit : list[tuple]   the original circuit, on logical qubits
    output  : list[tuple]   the new circuit, on physical qubits
    start   : list[int]     the initial mapping of this output
    """
    neighbours = set(LINKS) | {(q, p) for p, q in LINKS}

    # groups[a] = the groups of gates that logical qubit a still has to do
    groups = [[] for _ in start]
    last_type = [None] * len(start)
    for gate in circuit:
        for a in gate[1:]:
            kind = gate_type(gate, a)
            if kind == "other" or kind != last_type[a]:
                groups[a].append([])                       # a new group starts
            groups[a][-1].append(gate)
            last_type[a] = kind

    holds = {start[a]: a for a in range(len(start))}       # physical -> logical qubit
    for name, *qubits in output:
        for p, q in zip(qubits, qubits[1:]):               # a Bridge has two links
            assert (p, q) in neighbours, "no link between these qubits"
        if name == "swap":
            p, q = qubits
            holds[p], holds[q] = holds.get(q), holds.get(p)
            continue
        if name == "bridge":                               # it does one CNOT, p → q
            name, qubits = "cx", [qubits[0], qubits[2]]
        gate = (name, *[holds[p] for p in qubits])
        for a in gate[1:]:
            groups[a][0].remove(gate)                      # error if it is not there
            if not groups[a][0]:
                groups[a].pop(0)                           # the next group may run now

    assert not any(groups), "a gate is missing"


# --- One benchmark ---
def best_of_5(circuit, n, D):
    """Returns (added gates, number of Bridges, time) of the best attempt."""
    best = None
    for _ in range(5):
        pi = random.sample(range(N), n)                    # random initial mapping
        t0 = time.time()
        _, pi = route_itoko(circuit, LINKS, D, pi)         # forward
        _, pi = route_itoko(circuit[::-1], LINKS, D, pi)   # backward
        output, _ = route_itoko(circuit, LINKS, D, pi)     # forward: this one counts
        t = time.time() - t0
        check(circuit, output, pi)                         # is the result correct?

        swaps, bridges = count_added(output)
        g = 3 * (swaps + bridges)
        if best is None or g < best[0]:
            best = (g, bridges, t)
    return best


def change(g, other):
    """Change in %, or empty if the other method adds no gate."""
    return "" if other == 0 else round(100 * (g - other) / other, 1)


# --- All benchmarks ---
if __name__ == "__main__":
    with open(os.path.join(HERE, "..", "ha", "results_ha.csv")) as f:
        others = {row["name"]: row for row in csv.DictReader(f)}
    D = distance_matrix(N, LINKS)
    random.seed(0)                                         # same result every time

    print(f"{'name':<16}{'n':>3}{'g_ori':>7} |{'SABRE g':>8}{'HA g':>7} |"
          f"{'Itoko g':>8}{'bridges':>8}{'t':>7} |{'vs SABRE':>9}{'vs HA':>7}")
    rows = []
    for name in sys.argv[1:] or others:
        circuit = read_circuit(name)
        n = 1 + max(max(gate[1:]) for gate in circuit)
        g, bridges, t = best_of_5(circuit, n, D)
        g_sabre, g_ha = int(others[name]["g SABRE"]), int(others[name]["g HA"])
        rows.append({"type": others[name]["type"], "name": name, "n": n, "g_ori": len(circuit),
                     "g SABRE": g_sabre, "g HA": g_ha, "g Itoko": g, "bridges": bridges,
                     "t": round(t, 3), "vs SABRE": change(g, g_sabre), "vs HA": change(g, g_ha)})
        print(f"{name:<16}{n:>3}{len(circuit):>7} |{g_sabre:>8}{g_ha:>7} |{g:>8}{bridges:>8}{t:>7.2f} |"
              f"{change(g, g_sabre):>9}{change(g, g_ha):>7}", flush=True)

    with open(os.path.join(HERE, "results_compare.csv"), "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print("saved: results_compare.csv")
