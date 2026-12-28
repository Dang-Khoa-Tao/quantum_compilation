"""
==============================================================================
Tests of itoko.py
==============================================================================

    python check.py            (needs numpy)

Checks 1 to 5 : each function on a small example, mostly from the paper.
Check 6       : 300 random circuits. The new circuit must do exactly the same to
                a random quantum state as the original one. This also tests that
                the changed order of the gates is allowed.
==============================================================================
"""
import random
import signal

import numpy as np

import itoko as I

# The chip of Figure 1b (the paper counts 1..4, we count 0..3)
#     0 – 1 – 2
#         |
#         3
LINKS = [(0, 1), (1, 2), (1, 3)]
D = I.distance_matrix(4, LINKS)
PI = [0, 1, 2, 3]

# The circuit of Figure 1a
FIG1 = [("cx", 0, 1), ("cx", 2, 3), ("cx", 1, 2), ("rz", 1), ("cx", 1, 0)]
# A circuit where a Bridge is better than a SWAP
EXAMPLE = [("cx", 0, 1), ("t", 0), ("cx", 2, 3), ("cx", 3, 1), ("cx", 1, 2)]


def same(what, got, expected):
    """Stop with a clear message if the result is wrong."""
    assert got == expected, f"{what}\n        expected: {expected}\n        you got : {got}"


# --- Helpers for the tests ---
def random_circuit(n, size):
    """Random gates: half of them CNOTs, the others h, t, x and rz."""
    circuit = []
    for _ in range(size):
        if random.random() < 0.5:
            circuit.append(("cx", *random.sample(range(n), 2)))
        else:
            circuit.append((random.choice(["h", "t", "x", "rz"]), random.randrange(n)))
    return circuit


def all_waits(succ):
    """For every gate: all gates that wait for it, directly or through others."""
    result = [set() for _ in succ]
    for i in reversed(range(len(succ))):
        for s in succ[i]:
            result[i] |= {s} | result[s]
    return result


def slow_dag(circuit):
    """Algorithm 3 of the paper, word by word: check all pairs of gates i < j."""
    succ = [[] for _ in circuit]
    for j in range(len(circuit)):
        for i in range(j):
            for a in set(circuit[i][1:]) & set(circuit[j][1:]):
                types = {gate_type_paper(circuit[k], a) for k in range(i, j + 1)
                         if a in circuit[k][1:]}
                if types != {"Z"} and types != {"X"} and j not in succ[i]:
                    succ[i].append(j)
    return succ


def gate_type_paper(gate, a):
    if gate[0] == "cx":
        return "Z" if gate[1] == a else "X"
    return {"t": "Z", "rz": "Z", "x": "X"}.get(gate[0], "other")


GATES = {
    "h": np.array([[1, 1], [1, -1]]) / 2 ** 0.5,
    "t": np.diag([1, np.exp(1j * np.pi / 4)]),
    "x": np.array([[0, 1], [1, 0]]),
    "rz": np.diag([np.exp(-0.35j), np.exp(0.35j)]),          # rz with the angle 0.7
}


def run(gates, state):
    """Run the gates on a quantum state. state has one axis for each qubit."""
    for gate in gates:
        name, qubits = gate[0], gate[1:]
        if name == "cx":
            c, t = qubits
            state = np.moveaxis(state, (c, t), (0, 1)).copy()
            state[1] = state[1][::-1].copy()                 # control 1: flip the target
            state = np.moveaxis(state, (0, 1), (c, t))
        elif name == "swap":
            state = np.swapaxes(state, *qubits)
        elif name == "bridge":                               # its 4 CNOTs
            p, m, q = qubits
            state = run([("cx", m, q), ("cx", p, m), ("cx", m, q), ("cx", p, m)], state)
        else:
            state = np.moveaxis(np.tensordot(GATES[name], state, (1, qubits[0])), 0, qubits[0])
    return state


def same_result(circuit, output, start, final, n):
    """Does the new circuit do exactly the same to a random quantum state?"""
    state = np.random.randn(*[2] * n) + 1j * np.random.randn(*[2] * n)
    # transpose: put logical qubit a on physical qubit start[a]
    before = np.transpose(state, np.argsort(start))
    after = run(output, before)
    after = np.transpose(after, final)                       # back to the logical order
    return np.allclose(after, run(circuit, state))


# --- The checks ---
def check_gate_type():
    same('gate_type(("cx", 3, 5), 3): 3 is the control', I.gate_type(("cx", 3, 5), 3), "Z")
    same('gate_type(("cx", 3, 5), 5): 5 is the target', I.gate_type(("cx", 3, 5), 5), "X")
    for gate, kind in (("rz", "Z"), ("t", "Z"), ("tdg", "Z"), ("s", "Z"), ("x", "X"), ("h", "other")):
        same(f"gate_type of {gate}", I.gate_type((gate, 0), 0), kind)


def check_dag():
    succ, pred_count = I.build_commuting_dag(FIG1)
    same("Figure 3b of the paper, succ", [sorted(s) for s in succ], [[2, 3, 4], [2], [], [], []])
    same("Figure 3b of the paper, pred_count", pred_count, [0, 0, 2, 1, 1])
    for i in range(200):                                     # against Algorithm 3
        circuit = random_circuit(3, 2 + i // 20)             # small circuits first
        succ, pred_count = I.build_commuting_dag(circuit)
        same(f"waiting gates of {circuit}", all_waits(succ), all_waits(slow_dag(circuit)))
        same(f"pred_count of {circuit}", pred_count,
             [sum(i in s for s in succ) for i in range(len(circuit))])


def check_find_steps():
    # cx(0,1) and t(0) have run already, cx(2,3) is blocked
    succ, pred_count = [[], [], [3], [4], []], [0, 0, 0, 1, 1]
    same("the example circuit", I.find_steps([2], succ, pred_count), {2: 0, 3: 1, 4: 2})
    same("max_step=1: gate 4 is too far away", I.find_steps([2], succ, pred_count, 1), {2: 0, 3: 1})
    same("pred_count must not change", pred_count, [0, 0, 0, 1, 1])
    # gate 3 waits for gate 0 directly, but also through 1 and 2: the longest way counts
    same("the LONGEST way counts", I.find_steps([0], [[1, 3], [2], [3], []], [0, 1, 1, 2]),
         {0: 0, 1: 1, 2: 2, 3: 3})


def check_cost():
    gamma = {2: 1, 3: 0.5, 4: 0.25}
    same("cost before the SWAP", I.cost([2, 3, 4], gamma, EXAMPLE, PI, D), 2.75)
    for swap, expected in (((0, 1), 3.5), ((1, 2), 2.25), ((1, 3), 2.0)):
        same(f"cost after SWAP {swap}",
             I.cost([2, 3, 4], gamma, EXAMPLE, I.apply_swap(PI, swap), D), expected)


def check_route():
    # A SWAP with score 1 is not worse than a Bridge. So here: SWAP, no Bridge.
    # Only the SWAP (1, 3) also keeps qubits 3 and 1 together for the second gate.
    two_gates = [("cx", 2, 3), ("cx", 3, 1)]
    for use_bridge in (False, True):
        output, _ = I.route_itoko(two_gates, LINKS, D, PI, use_bridge=use_bridge)
        same("cx(2,3), cx(3,1): one SWAP is enough", output,
             [("swap", 1, 3), ("cx", 2, 1), ("cx", 1, 3)])
    output, _ = I.route_itoko(EXAMPLE, LINKS, D, PI, use_bridge=False)
    same("only SWAPs, example circuit", I.count_added(output), (2, 0))
    output, final = I.route_itoko(EXAMPLE, LINKS, D, PI)
    same("with Bridge, example circuit", I.count_added(output), (0, 1))
    same("a Bridge does not move the qubits", final, PI)

    # A rare case on the line 0 – 1 – 2 – 3: no SWAP brings the gates of K closer in
    # total. Only the emergency exit (move_together) helps here.
    line = [(0, 1), (1, 2), (2, 3)]
    circuit = [("cx", 0, 3), ("cx", 2, 0), ("cx", 3, 1), ("cx", 1, 2)]
    output, _ = I.route_itoko(circuit, line, I.distance_matrix(4, line), PI, use_bridge=False)
    same("emergency exit: number of CNOTs", sum(gate[0] == "cx" for gate in output), 4)


def check_same_result():
    chips = [(4, LINKS), (5, [(0, 1), (1, 2), (2, 3), (3, 4)]),
             (6, [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)])]
    for i in range(300):
        n, links = chips[i % 3]
        circuit = random_circuit(n, 3 + i // 12)             # small circuits first
        output, start, final = I.itoko(circuit, n, links, use_bridge=i % 2 == 0)
        for gate in output:
            if gate[0] in ("cx", "swap"):
                assert gate[1:] in links or gate[1:][::-1] in links, f"no link for {gate}"
            if gate[0] == "bridge":
                p, m, q = gate[1:]
                for link in ((p, m), (m, q)):
                    assert link in links or link[::-1] in links, f"no link for {gate}"
        assert same_result(circuit, output, start, final, n), f"wrong result for {circuit}"


CHECKS = [
    ("1  gate_type", check_gate_type),
    ("2  build_commuting_dag", check_dag),
    ("3  find_steps", check_find_steps),
    ("4  cost", check_cost),
    ("5  route_itoko", check_route),
    ("6  300 random circuits: same quantum state as before?", check_same_result),
]

def too_long(*_):
    raise AssertionError("no end after 10 seconds: maybe a round of the loop changes nothing")


if __name__ == "__main__":
    signal.signal(signal.SIGALRM, too_long)
    random.seed(0)
    np.random.seed(0)
    for name, check in CHECKS:
        signal.alarm(10)                                     # stop endless loops
        try:
            check()
            print(f"OK    {name}")
        except AssertionError as error:
            print(f"WRONG {name}\n        {error}")
            break
    else:
        signal.alarm(0)
        print("\nAll checks passed.")
