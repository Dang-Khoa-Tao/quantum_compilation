"""
==============================================================================
SABRE against HA: all circuit types, all measures
==============================================================================

Methods
-------
    SABRE     : decay, only SWAPs, D = number of links
    HA links  : Bridge, D = number of links            α = (1,   0,   0)
    HA error  : Bridge, D = links + error table        α = (0.5, 0.5, 0)
    HA time   : Bridge, D = links + time table         α = (0.5, 0,   0.5)
    HA all    : Bridge, D = all three tables           α = (1/3, 1/3, 1/3)

Measures (average over all random starts; smaller = better, except fidelity)
--------
    added    : added gates (3 for a SWAP, 3 for a Bridge)
    cz       : all two-qubit gates of the final circuit, after gates were cancelled
    time     : time of the final circuit in ns
    loss     : total error = gate errors + waiting errors. exp(-loss) = predicted fidelity
    fidelity : from the noisy simulation, only for the small circuits

Circuits: 20 benchmarks. Chips: 4x4 parts of three real IBM chips (chips.json).

How to run
----------
    pip install qiskit qiskit-aer
    python compare_all.py          (about 15 minutes)   -> results_compare.csv
==============================================================================
"""
import csv
import json
import math
import os
import random

from qiskit import QuantumCircuit
from qiskit.circuit.library import CXGate, HGate, RZGate, UGate
from qiskit.quantum_info import Statevector

from fidelity import (add_noise, cancel_gates, physical_circuit, read_all_gates, read_chip,
                      simulate)
from ha import count_added, ha_distance_matrix, route_ha
from sabre.sabre import route

HERE = os.path.dirname(os.path.abspath(__file__))

# name of the method : (router, alpha)
METHODS = {
    "SABRE": (route, (1, 0, 0)),
    "HA links": (route_ha, (1, 0, 0)),
    "HA error": (route_ha, (0.5, 0.5, 0)),
    "HA time": (route_ha, (0.5, 0, 0.5)),
    "HA all": (route_ha, (1 / 3, 1 / 3, 1 / 3)),
}

# type of circuit : names
CIRCUITS = {
    "small": ["4mod5-v1_22", "mod5mils_65", "alu-v0_27", "decod24-v2_43", "4gt13_92"],
    "sim": ["ising_model_10", "ising_model_13", "ising_model_16"],
    "qft": ["qft_10", "qft_13", "qft_16"],
    "large": ["rd84_142", "z4_268", "radd_250", "adr4_197", "sym6_145", "misex1_241",
              "rd73_252", "cycle10_2_110", "square_root_7"],
}


def correct_qft(n):
    """
    A correct QFT circuit. In the public files qft_10 and qft_16 the rz gates are on the
    wrong qubit, so all CNOTs cancel. The CNOTs here are between the same pairs of qubits.
    """
    gates = []
    for i in range(n):
        gates.append((HGate(), (i,)))
        for j in range(i + 1, n):
            angle = math.pi / 2 ** (j - i + 1)
            gates.append((RZGate(angle), (j,)))
            gates.append((CXGate(), (j, i)))
            gates.append((RZGate(-angle), (i,)))
            gates.append((CXGate(), (j, i)))
            gates.append((RZGate(angle), (i,)))
    return gates


def average(numbers):
    return sum(numbers) / len(numbers)


if __name__ == "__main__":
    chips = json.load(open(os.path.join(HERE, "chips.json")))
    rows = []
    for chip_name in chips:
        chip = read_chip(chips[chip_name])
        for kind, name in [(kind, name) for kind in CIRCUITS for name in CIRCUITS[kind]]:
            if name in ("qft_10", "qft_16"):
                gates = correct_qft(int(name[4:]))
            else:
                gates = read_all_gates(name)
            circuit = [qubits for _, qubits in gates if len(qubits) == 2]
            n = 1 + max(max(qubits) for _, qubits in gates)
            small = kind == "small"              # only these are simulated
            starts = 40 if len(circuit) < 500 else 5

            for method in METHODS:
                router, alpha = METHODS[method]
                D = ha_distance_matrix(16, chip["links"], chip["error"], chip["time"], alpha)
                added, cz, time, loss, fidelity = [], [], [], [], []
                for s in range(starts):
                    # Random input state, the same for every method
                    r = random.Random(s + 777)
                    first = [UGate(math.acos(1 - 2 * r.random()), r.uniform(0, 6.283), r.uniform(0, 6.283))
                             for _ in range(n)]

                    random.seed(s)                         # the same start for every method
                    start = random.sample(range(16), n)
                    _, start = router(circuit, chip["links"], D, start)              # forward
                    _, start = router(circuit[::-1], chip["links"], D, start)        # backward
                    output, final = router(circuit, chip["links"], D, start)         # forward
                    qc, _ = physical_circuit(gates, output, start, first)
                    qc = cancel_gates.run(qc)
                    noisy, index, l, end = add_noise(qc, chip, with_noise=small)
                    added.append(count_added(output))
                    cz.append(qc.count_ops()["cz"])
                    time.append(end)
                    loss.append(l)

                    if small:
                        ideal = QuantumCircuit(n)          # without routing and noise
                        for a in range(n):
                            ideal.append(first[a], [a])
                        for gate, qubits in gates:
                            ideal.append(gate, qubits)
                        fidelity.append(simulate(noisy, index, final, Statevector(ideal).data))

                rows.append({"chip": chip_name, "type": kind, "name": name, "method": method,
                             "added": round(average(added), 1), "cz": round(average(cz), 1),
                             "time": round(average(time)), "loss": round(average(loss), 4),
                             "fidelity": round(average(fidelity), 4) if small else ""})
                print(rows[-1], flush=True)

    with open(os.path.join(HERE, "results_compare.csv"), "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print("saved: results_compare.csv")
