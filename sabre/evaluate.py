"""
==============================================================================
Evaluation of SABRE, like Table II of the paper (without BKA)
==============================================================================

For every benchmark circuit:
    repeat 5 times:
        random initial mapping
        route forward    ->  g_la : added gates after the 1st pass
        route backward
        route forward    ->  g_op : added gates after the 3rd pass
    keep the best of the 5 attempts

Columns of the result
---------------------
    n      : number of logical qubits
    g_ori  : number of gates in the original circuit (one-qubit gates + CNOTs)
    g_la   : added gates after the first pass          (1 SWAP = 3 added gates)
    g_op   : added gates after forward-backward-forward
    t_1    : time of the first pass, in seconds
    t_op   : time of all three passes, in seconds
    "paper": the same number in Table II

How to run
----------
    python evaluate.py                  all 26 circuits (less than 1 minute)
    python evaluate.py qft_10 rd84_142  only these circuits
==============================================================================
"""
import csv
import random
import re
import sys
import time

from sabre import count_swaps, distance_matrix, route


# --- The chip: IBM Q20 Tokyo (Fig. 2 of the paper) ---
#      0 -  1 -  2 -  3 -  4
#      5 -  6 -  7 -  8 -  9       plus vertical links and some diagonals
#     10 - 11 - 12 - 13 - 14
#     15 - 16 - 17 - 18 - 19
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

# --- Numbers of SABRE in Table II ---
# name : (type, g_la, g_op)
PAPER = {
    "4mod5-v1_22": ("small", 6, 0),
    "mod5mils_65": ("small", 12, 0),
    "alu-v0_27": ("small", 30, 3),
    "decod24-v2_43": ("small", 9, 0),
    "4gt13_92": ("small", 18, 0),
    "ising_model_10": ("sim", 39, 0),
    "ising_model_13": ("sim", 66, 0),
    "ising_model_16": ("sim", 84, 0),
    "qft_10": ("qft", 93, 54),
    "qft_13": ("qft", 204, 93),
    "qft_16": ("qft", 276, 186),
    "qft_20": ("qft", 429, 372),
    "rd84_142": ("large", 243, 105),
    "adr4_197": ("large", 2112, 1614),
    "radd_250": ("large", 1488, 1275),
    "z4_268": ("large", 1695, 1365),
    "sym6_145": ("large", 1650, 1272),
    "misex1_241": ("large", 2904, 1521),
    "rd73_252": ("large", 2391, 2133),
    "cycle10_2_110": ("large", 2622, 2622),
    "square_root_7": ("large", 5049, 2598),
    "sqn_258": ("large", 5934, 4344),
    "rd84_253": ("large", 7668, 6147),
    "co14_215": ("large", 10128, 8982),
    "sym9_193": ("large", 26355, 16653),
    "9symml_195": ("large", 25368, 17268),
}


# --- Helper: read a circuit file ---
def read_circuit(name):
    """
    Returns a list of gates. A gate is a tuple of its logical qubits:
        (3,)   one-qubit gate on qubit 3
        (3, 5) CNOT on qubits 3 and 5
    The type of a one-qubit gate (h, t, x, ...) is not important for routing.
    """
    gates = []
    for line in open("benchmarks/" + name + ".qasm"):
        if line.startswith(("OPENQASM", "include", "qreg", "creg")):
            continue
        numbers = re.findall(r"q\[(\d+)\]", line)         # "cx q[3],q[5];" -> ["3", "5"]
        if numbers:
            gates.append(tuple(int(x) for x in numbers))
    return gates


# --- Helper: check the result and measure its depth ---
def check_and_depth(gates, output, start):
    """
    Go through the new circuit from the beginning to the end.
      * Stop with an error if a gate is wrong, missing, or in the wrong order.
      * Return the depth: the number of time steps (a SWAP takes 3 steps).

    Parameters
    ----------
    gates  : the original circuit, from read_circuit
    output : the new circuit, from route: ("cx", p, q) or ("swap", p, q)
    start  : the initial mapping of this output
    """
    # todo[a] = numbers of the gates that logical qubit a still has to do, in order
    todo = [[] for _ in start]
    for i in range(len(gates)):
        for a in gates[i]:
            todo[a].append(i)
    position = [0] * len(start)            # position[a] = next entry in todo[a]

    holds = [None] * N                     # holds[p] = logical qubit on physical p
    for a in range(len(start)):
        holds[start[a]] = a

    time_of = [0] * N                      # time_of[p] = when physical p is free

    def do_one_qubit_gates(p):
        """Run all one-qubit gates that come next on physical qubit p."""
        a = holds[p]
        while position[a] < len(todo[a]) and len(gates[todo[a][position[a]]]) == 1:
            position[a] += 1
            time_of[p] += 1

    for kind, p, q in output:
        assert (p, q) in LINKS or (q, p) in LINKS, "no link between these qubits"
        if kind == "swap":
            holds[p], holds[q] = holds[q], holds[p]
            time_of[p] = time_of[q] = max(time_of[p], time_of[q]) + 3
        else:
            do_one_qubit_gates(p)
            do_one_qubit_gates(q)
            a, b = holds[p], holds[q]
            gate = todo[a][position[a]]
            assert gate == todo[b][position[b]] and gates[gate] == (a, b), "wrong gate"
            position[a] += 1
            position[b] += 1
            time_of[p] = time_of[q] = max(time_of[p], time_of[q]) + 1

    for p in range(N):                     # one-qubit gates at the end
        if holds[p] is not None:
            do_one_qubit_gates(p)
    for a in range(len(start)):
        assert position[a] == len(todo[a]), "a gate is missing"
    return max(time_of)


# --- One benchmark ---
def evaluate(name, D, attempts=5):
    """Returns one row of the table (a dictionary)."""
    gates = read_circuit(name)
    circuit = [g for g in gates if len(g) == 2]            # SABRE needs only the CNOTs
    n = 1 + max(max(g) for g in gates)

    g_la = g_op = float("inf")
    for _ in range(attempts):
        pi = random.sample(range(N), n)                    # random initial mapping

        t0 = time.time()
        first, pi = route(circuit, LINKS, D, pi)           # forward
        t1 = time.time()
        _, pi = route(circuit[::-1], LINKS, D, pi)         # backward
        start = pi
        output, _ = route(circuit, LINKS, D, start)        # forward
        t2 = time.time()

        check_and_depth(gates, output, start)              # is the result correct?

        g_la = min(g_la, 3 * count_swaps(first))
        if 3 * count_swaps(output) < g_op:                 # best attempt so far
            g_op = 3 * count_swaps(output)
            t_1, t_op = t1 - t0, t2 - t0

    kind, paper_la, paper_op = PAPER[name]
    return {"type": kind, "name": name, "n": n, "g_ori": len(gates),
            "g_la": g_la, "g_la paper": paper_la,
            "g_op": g_op, "g_op paper": paper_op,
            "t_1": round(t_1, 3), "t_op": round(t_op, 3)}


# --- All benchmarks ---
if __name__ == "__main__":
    names = sys.argv[1:] or list(PAPER)
    random.seed(0)                                         # same result every time
    D = distance_matrix(N, LINKS)

    print(f"{'name':<16}{'n':>3}{'g_ori':>7} |{'g_la':>7}{'paper':>7} |"
          f"{'g_op':>7}{'paper':>7} |{'t_1':>8}{'t_op':>8}")
    rows = []
    for name in names:
        r = evaluate(name, D)
        rows.append(r)
        print(f"{name:<16}{r['n']:>3}{r['g_ori']:>7} |{r['g_la']:>7}{r['g_la paper']:>7} |"
              f"{r['g_op']:>7}{r['g_op paper']:>7} |{r['t_1']:>8}{r['t_op']:>8}", flush=True)

    with open("results_table2.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print("saved: results_table2.csv")
