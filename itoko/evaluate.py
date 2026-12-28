"""
==============================================================================
Evaluation of Itoko, like Table 2 of the paper
==============================================================================

Chip  : ibmqx3 (16 qubits), as in the paper
Start : logical qubit 0 on physical qubit 0, 1 on 1, ... (as in the paper)

Columns of the result
---------------------
    gates     : number of gates in the original circuit
    No-Bridge : added SWAPs when Bridges are switched off
    Proposed  : added SWAPs + Bridges with the full method
    "paper"   : the same number in Table 2
    Each SWAP and each Bridge adds 3 CNOTs.

Often several SWAPs have the same score, and the paper does not say which one it
takes. We choose randomly. So every circuit runs 10 times, and the table shows
    average (lowest - highest)
A good sign: the number of the paper is between lowest and highest.

How to run
----------
    python evaluate.py                    all 17 circuits
    python evaluate.py rd84_142 qft_10    only these circuits
==============================================================================
"""
import csv
import os
import random
import re
import sys

from itoko import count_added, itoko

HERE = os.path.dirname(os.path.abspath(__file__))
BENCHMARKS = os.path.join(HERE, "..", "sabre", "benchmarks")


# --- The chip: ibmqx3 (IBM Q 16 Rueschlikon V1.0.0) ---
#      1 -  2 -  3 -  4 -  5    6 -  7 -  8
#      |         |    |    |    |    |    |
#      0 - 15 - 14 - 13 - 12 - 11 - 10 -  9        (no link 2-15 and 5-6)
N = 16
LINKS = [
    (0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (6, 7), (7, 8), (8, 9),
    (9, 10), (10, 11), (11, 12), (12, 13), (13, 14), (14, 15), (0, 15),
    (3, 14), (4, 13), (5, 12), (6, 11), (7, 10),
]

# --- Numbers of Table 2 ---
# name : (No-Bridge, SWAPs of Proposed, Bridges of Proposed)
PAPER = {
    "qft_10": (33, 33, 0),
    "ising_model_10": (12, 12, 0),
    "ising_model_13": (18, 18, 0),
    "ising_model_16": (18, 18, 0),
    "qft_16": (82, 82, 0),
    "rd84_142": (67, 39, 17),
    "z4_268": (718, 364, 236),
    "radd_250": (721, 382, 241),
    "adr4_197": (806, 422, 253),
    "misex1_241": (1216, 602, 465),
    "rd73_252": (1212, 644, 355),
    "cycle10_2_110": (1518, 725, 467),
    "square_root_7": (1504, 1393, 153),
    "sqn_258": (2254, 1108, 767),
    "rd84_253": (3271, 1777, 1007),
    "co14_215": (4318, 1780, 1514),
    "9symml_195": (8124, 3909, 2721),
}


# --- Helper: read a circuit file ---
def read_circuit(name):
    """
    Returns a list of gates with their names: "cx q[3],q[5];" -> ("cx", 3, 5).
    The angle of an rz gate is left out. It is not important for the routing.
    """
    gates = []
    for line in open(os.path.join(BENCHMARKS, name + ".qasm")):
        if line.startswith(("OPENQASM", "include", "qreg", "creg")):
            continue
        qubits = re.findall(r"q\[(\d+)\]", line)
        if qubits:
            gate_name = re.match(r"\w+", line.strip()).group()
            gates.append((gate_name, *[int(x) for x in qubits]))
    return gates


# --- One benchmark ---
def ten_runs(circuit, use_bridge):
    """Returns 10 times (number of SWAPs, number of Bridges)."""
    return [count_added(itoko(circuit, N, LINKS, use_bridge)[0]) for _ in range(10)]


def summary(totals, paper):
    """Text for the table: average (lowest - highest), and the number of the paper."""
    average = sum(totals) / len(totals)
    inside = "in" if min(totals) <= paper <= max(totals) else "  "
    return f"{average:>7.0f} {f'({min(totals)} - {max(totals)})':<15}{paper:>6} {inside}"


# --- All benchmarks ---
if __name__ == "__main__":
    random.seed(0)                                         # same result every time
    print(f"{'name':<16}{'gates':>6} |  {'No-Bridge':<22}{'paper':>6}    |  {'Proposed':<22}{'paper':>6}")
    rows = []
    for name in sys.argv[1:] or PAPER:
        circuit = read_circuit(name)
        paper_no_bridge = PAPER[name][0]
        paper_proposed = PAPER[name][1] + PAPER[name][2]

        without = [sum(r) for r in ten_runs(circuit, use_bridge=False)]
        runs = ten_runs(circuit, use_bridge=True)
        proposed = [sum(r) for r in runs]

        print(f"{name:<16}{len(circuit):>6} |{summary(without, paper_no_bridge)} |"
              f"{summary(proposed, paper_proposed)}", flush=True)
        rows.append({
            "name": name, "gates": len(circuit),
            "no_bridge": sum(without) / 10, "no_bridge_lowest": min(without),
            "no_bridge_highest": max(without), "no_bridge_paper": paper_no_bridge,
            "proposed": sum(proposed) / 10, "proposed_lowest": min(proposed),
            "proposed_highest": max(proposed), "proposed_paper": paper_proposed,
            "swaps": sum(r[0] for r in runs) / 10, "swaps_paper": PAPER[name][1],
            "bridges": sum(r[1] for r in runs) / 10, "bridges_paper": PAPER[name][2]})

    # Average difference to the paper (average of the ratios)
    a = sum(r["no_bridge"] / r["no_bridge_paper"] for r in rows) / len(rows)
    b = sum(r["proposed"] / r["proposed_paper"] for r in rows) / len(rows)
    print(f"\naverage difference to the paper:  No-Bridge {100 * a - 100:+.1f}%,"
          f"  Proposed {100 * b - 100:+.1f}%")

    with open(os.path.join(HERE, "results_itoko.csv"), "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print("saved: results_itoko.csv")
