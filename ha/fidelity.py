"""
==============================================================================
Noise model and simulation, used by compare_all.py
==============================================================================

    1. physical_circuit : put the one-qubit gates back, write SWAPs and Bridges as CNOTs
    2. cancel_gates     : cancel gates that are next to each other, as a compiler does
    3. add_noise        : add noise, and predict the total error
    4. simulate         : fidelity = overlap of the noisy and the perfect result

Noise
-----
    after every gate       : random error, with the error rate of this gate on this link
    while a qubit is idle  : T1 and T2 decay ("waiting error")
    not included           : crosstalk, readout error
==============================================================================
"""
import math
import os

import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.equivalence_library import SessionEquivalenceLibrary
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import (BasisTranslator, Collect2qBlocks, CommutativeCancellation,
                                      ConsolidateBlocks, Optimize1qGatesDecomposition,
                                      UnitarySynthesis)
from qiskit_aer import AerSimulator
from qiskit_aer.noise import depolarizing_error, thermal_relaxation_error

from ha import apply_swap

BENCHMARKS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "sabre", "benchmarks")

# Step 2 with Qiskit. It joins all gates on one pair of qubits and writes them with as
# few two-qubit gates as possible. It never changes the links or the mapping.
BASIS = ["cz", "rz", "sx", "x", "id"]
one_round = [Collect2qBlocks(), ConsolidateBlocks(basis_gates=BASIS), UnitarySynthesis(basis_gates=BASIS),
             BasisTranslator(SessionEquivalenceLibrary, BASIS), CommutativeCancellation(basis_gates=BASIS),
             Optimize1qGatesDecomposition(["rz", "sx", "x"])]
cancel_gates = PassManager([BasisTranslator(SessionEquivalenceLibrary, BASIS)] + one_round + one_round)
simulator = AerSimulator(method="density_matrix")


def read_chip(chip):
    """Put the data of one chip into simple dictionaries and lists."""
    data = {"links": [], "error": {}, "time": {}}
    for link in chip["links"]:
        p, q = link["link"]
        data["links"].append((p, q))
        data["error"][(p, q)] = data["error"][(q, p)] = link["error"]
        data["time"][(p, q)] = data["time"][(q, p)] = link["time_ns"]
    data["one_qubit_error"] = [q["one_qubit_error"] for q in chip["qubits"]]
    data["one_qubit_time"] = chip["one_qubit_time_ns"]
    data["T1"] = [q["T1_us"] * 1000 for q in chip["qubits"]]                      # in ns
    data["T2"] = [min(q["T2_us"], 2 * q["T1_us"]) * 1000 for q in chip["qubits"]]   # T2 <= 2 T1
    return data


def read_all_gates(name):
    """Returns a list of (gate, qubits), with the one-qubit gates."""
    qc = QuantumCircuit.from_qasm_file(os.path.join(BENCHMARKS, name + ".qasm"))
    return [(g.operation, tuple(qc.find_bit(q).index for q in g.qubits)) for g in qc.data]


def physical_circuit(gates, output, start, first):
    """
    Step 1: the complete circuit on the 16 physical qubits.
    first[a] = a random one-qubit gate at the start of logical qubit a, so that we do
               not only test the easy input |00...0>.
    """
    todo = [[] for _ in start]                 # todo[a] = gates of logical qubit a, in order
    for i in range(len(gates)):
        for a in gates[i][1]:
            todo[a].append(i)
    position = [0] * len(start)
    pi = list(start)
    qc = QuantumCircuit(16)

    def one_qubit_gates(a):
        """Run the one-qubit gates that come next on logical qubit a."""
        while position[a] < len(todo[a]) and len(gates[todo[a][position[a]]][1]) == 1:
            qc.append(gates[todo[a][position[a]]][0], [pi[a]])
            position[a] += 1

    for a in range(len(start)):
        qc.append(first[a], [pi[a]])
    for gate in output:
        p, q = gate[1], gate[-1]
        if gate[0] == "swap":
            qc.cx(p, q); qc.cx(q, p); qc.cx(p, q)
            pi = apply_swap(pi, (p, q))
            continue
        a, b = pi.index(p), pi.index(q)
        one_qubit_gates(a)
        one_qubit_gates(b)
        if gate[0] == "cx":
            qc.cx(p, q)
        else:                                  # Bridge through m
            m = gate[2]
            qc.cx(m, q); qc.cx(p, m); qc.cx(m, q); qc.cx(p, m)
        position[a] += 1
        position[b] += 1
    for a in range(len(start)):
        one_qubit_gates(a)
    return qc, pi


def add_noise(qc, chip, with_noise=True):
    """
    Step 3: a new circuit with noise. Every gate starts as late as possible.

    Returns
    -------
    noisy : the circuit with noise, only on the qubits that are used
    index : index[p] = number of physical qubit p in this circuit
    loss  : predicted loss. exp(-loss) is the predicted fidelity.
    end   : time of the whole circuit in ns

    with_noise=False : only calculate loss and end (for circuits too large to simulate)
    """
    gates = [(g.operation, tuple(qc.find_bit(q).index for q in g.qubits)) for g in qc.data]

    def duration(gate, qubits):
        if gate.name == "rz":                  # rz takes no time and has no error
            return 0
        if len(qubits) == 1:
            return chip["one_qubit_time"]
        return chip["time"][qubits]

    # Go backward: before_end[i] = time from the start of gate i to the end of the circuit
    before_end = [0] * len(gates)
    busy = {}
    for i in range(len(gates) - 1, -1, -1):
        gate, qubits = gates[i]
        before_end[i] = max(busy.get(q, 0) for q in qubits) + duration(gate, qubits)
        for q in qubits:
            busy[q] = before_end[i]
    end = max(before_end)

    index = {p: i for i, p in enumerate(sorted(busy))}
    noisy = QuantumCircuit(len(index))
    free = {}                                  # free[p] = time when the last gate on p ended
    loss = 0
    for i in sorted(range(len(gates)), key=lambda i: -before_end[i]):       # in order of time
        gate, qubits = gates[i]
        begin = end - before_end[i]

        # Waiting error since the last gate
        for p in qubits:
            wait = begin - free.get(p, begin)
            if wait > 1e-6:
                T1, T2 = chip["T1"][p], chip["T2"][p]
                if with_noise:
                    noisy.append(thermal_relaxation_error(T1, T2, wait).to_instruction(), [index[p]])
                error = 0.5 - math.exp(-wait / T1) / 6 - math.exp(-wait / T2) / 3
                loss += -math.log(1 - 1.5 * error)

        # The gate and its error
        noisy.append(gate, [index[p] for p in qubits])
        if gate.name != "rz":
            if len(qubits) == 1:
                error, d = chip["one_qubit_error"][qubits[0]], 2
            else:
                error, d = chip["error"][qubits], 4
            if with_noise:
                channel = depolarizing_error(error * d / (d - 1), len(qubits))
                noisy.append(channel.to_instruction(), [index[p] for p in qubits])
            loss += -math.log(1 - error * (d + 1) / d)
        for p in qubits:
            free[p] = begin + duration(gate, qubits)
    return noisy, index, loss, end


def simulate(noisy, index, final, perfect):
    """Step 4: fidelity of the logical qubits. final[a] = where logical qubit a is at the end."""
    noisy = noisy.copy()
    noisy.save_density_matrix([index[p] for p in final])
    rho = np.asarray(simulator.run(noisy).result().data()["density_matrix"])
    return float((perfect.conj() @ rho @ perfect).real)
