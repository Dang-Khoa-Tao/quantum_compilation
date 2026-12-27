"""
==============================================================================
Evaluation of HA against SABRE, on the same 26 benchmarks and the same chip
==============================================================================

Both methods get exactly the same conditions as in ../sabre/evaluate.py:
    repeat 5 times:
        random initial mapping
        route forward, backward, forward
    keep the best of the 5 attempts (fewest added gates)

The chip is IBM Q20 Tokyo with α = (1, 0, 0), as in Table 4 of the HA paper.
This means D = S, the distance matrix of SABRE. So there is no error or time data
here, and the differences to SABRE are only the Bridge and the missing decay.

Columns of the result
---------------------
    n          : number of logical qubits
    g_ori      : number of gates in the original circuit
    g          : added gates           (1 SWAP = 3 added gates, 1 Bridge = 3 added gates)
    t          : time of the best attempt (all three passes), in seconds
    bridges    : how many of the insertions of HA are Bridges
    delta_g    : change of the added gates, HA against SABRE, in %. Negative = HA is better
    "paper"    : the number of HA in Table 4 of the HA paper (empty = not in that table)

How to run
----------
    python evaluate.py                  all 26 circuits (less than 1 minute)
    python evaluate.py qft_10 rd84_142  only these circuits
==============================================================================
"""
import csv
import os
import random
import re
import sys
import time

from ha import count_added, distance_matrix, route_ha
from sabre.sabre import route

HERE = os.path.dirname(os.path.abspath(__file__))
BENCHMARKS = os.path.join(HERE, "..", "sabre", "benchmarks")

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

# --- The benchmarks. name : type ---
TYPE = {
    "4mod5-v1_22": "small", "mod5mils_65": "small", "alu-v0_27": "small",
    "decod24-v2_43": "small", "4gt13_92": "small",
    "ising_model_10": "sim", "ising_model_13": "sim", "ising_model_16": "sim",
    "qft_10": "qft", "qft_13": "qft", "qft_16": "qft", "qft_20": "qft",
    "rd84_142": "large", "adr4_197": "large", "radd_250": "large", "z4_268": "large",
    "sym6_145": "large", "misex1_241": "large", "rd73_252": "large", "cycle10_2_110": "large",
    "square_root_7": "large", "sqn_258": "large", "rd84_253": "large", "co14_215": "large",
    "sym9_193": "large", "9symml_195": "large",
}

# --- Added gates of HA in Table 4 of the HA paper ---
PAPER_HA = {
    "ising_model_10": 0, "ising_model_13": 0, "ising_model_16": 0,
    "qft_10": 36, "qft_13": 78, "qft_16": 174,
    "adr4_197": 882, "radd_250": 840, "z4_268": 801, "sym6_145": 786,
    "misex1_241": 942, "rd73_252": 1635, "cycle10_2_110": 1719, "square_root_7": 828,
    "sqn_258": 2712, "rd84_253": 3843, "co14_215": 6429, "sym9_193": 11553,
}


# --- Helper: read a circuit file ---
def read_circuit(name):
    """Returns a list of gates: (a,) = one-qubit gate, (a, b) = CNOT, on logical qubits."""
    gates = []
    for line in open(os.path.join(BENCHMARKS, name + ".qasm")):
        if line.startswith(("OPENQASM", "include", "qreg", "creg")):
            continue
        numbers = re.findall(r"q\[(\d+)\]", line)         # "cx q[3],q[5];" -> ["3", "5"]
        if numbers:
            gates.append(tuple(int(x) for x in numbers))
    return gates


# --- Helper: is the new circuit correct? ---
def check(circuit, output, start):
    """
    Go through the new circuit and stop with an error if
      * two qubits of a gate have no link,
      * a CNOT of the original circuit is wrong, missing, or in the wrong order.

    Parameters
    ----------
    circuit : the original circuit (only CNOTs)
    output  : the new circuit: ("cx", p, q), ("swap", p, q) or ("bridge", p, m, q)
    start   : the initial mapping of this output
    """
    neighbours = set(LINKS) | {(q, p) for p, q in LINKS}

    # todo[a] = the CNOTs that logical qubit a still has to do, in order
    todo = [[] for _ in start]
    for a, b in circuit:
        todo[a].append((a, b))
        todo[b].append((a, b))
    position = [0] * len(start)                # position[a] = next entry in todo[a]

    holds = [None] * N                         # holds[p] = logical qubit on physical p
    for a in range(len(start)):
        holds[start[a]] = a

    for gate in output:
        if gate[0] == "swap":
            _, p, q = gate
            assert (p, q) in neighbours, "no link between these qubits"
            holds[p], holds[q] = holds[q], holds[p]
            continue

        if gate[0] == "cx":
            _, p, q = gate
            assert (p, q) in neighbours, "no link between these qubits"
        else:                                  # Bridge: p – m – q
            _, p, m, q = gate
            assert (p, m) in neighbours and (m, q) in neighbours, "no link for this Bridge"

        # Both kinds do one CNOT of the original circuit
        a, b = holds[p], holds[q]
        assert todo[a][position[a]] == todo[b][position[b]] == (a, b), "wrong gate"
        position[a] += 1
        position[b] += 1

    for a in range(len(start)):
        assert position[a] == len(todo[a]), "a gate is missing"


# --- One benchmark, one method ---
def best_of_5(circuit, n, D, method):
    """
    method = route (SABRE) or route_ha (HA). Both have the same inputs and outputs.
    Returns (added gates, time, number of Bridges) of the best attempt.
    """
    best = None
    for _ in range(5):
        pi = random.sample(range(N), n)                    # random initial mapping
        t0 = time.time()
        _, pi = method(circuit, LINKS, D, pi)              # forward
        _, pi = method(circuit[::-1], LINKS, D, pi)        # backward
        output, _ = method(circuit, LINKS, D, pi)          # forward: this one counts
        t = time.time() - t0
        check(circuit, output, pi)                         # is the result correct?

        g = count_added(output)
        if best is None or g < best[0]:
            bridges = sum(gate[0] == "bridge" for gate in output)
            best = (g, t, bridges)
    return best


# --- All benchmarks ---
if __name__ == "__main__":
    names = sys.argv[1:] or list(TYPE)
    D = distance_matrix(N, LINKS)                          # α = (1, 0, 0)

    circuits = {}                                          # name -> (all gates, CNOTs, n)
    for name in names:
        gates = read_circuit(name)
        circuits[name] = (gates, [g for g in gates if len(g) == 2], 1 + max(max(g) for g in gates))

    # The same seed for both, so SABRE gives the same numbers as ../sabre/evaluate.py
    random.seed(0)
    sabre_result = {name: best_of_5(circuits[name][1], circuits[name][2], D, route) for name in names}
    random.seed(0)
    ha_result = {name: best_of_5(circuits[name][1], circuits[name][2], D, route_ha) for name in names}

    print(f"{'name':<16}{'n':>3}{'g_ori':>7} |{'SABRE g':>8}{'t':>8} |"
          f"{'HA g':>7}{'t':>8}{'bridges':>9}{'paper':>7} |{'delta_g':>8}")
    rows = []
    for name in names:
        gates, _, n = circuits[name]
        g_sabre, t_sabre, _ = sabre_result[name]
        g_ha, t_ha, bridges = ha_result[name]
        delta = "" if g_sabre == 0 else round(100 * (g_ha - g_sabre) / g_sabre, 1)
        paper = PAPER_HA.get(name, "")
        rows.append({"type": TYPE[name], "name": name, "n": n, "g_ori": len(gates),
                     "g SABRE": g_sabre, "t SABRE": round(t_sabre, 3),
                     "g HA": g_ha, "t HA": round(t_ha, 3), "bridges": bridges,
                     "g HA paper": paper, "delta_g": delta})
        print(f"{name:<16}{n:>3}{len(gates):>7} |{g_sabre:>8}{t_sabre:>8.3f} |"
              f"{g_ha:>7}{t_ha:>8.3f}{bridges:>9}{paper:>7} |{delta:>8}")

    with open(os.path.join(HERE, "results_ha.csv"), "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print("saved: results_ha.csv")
