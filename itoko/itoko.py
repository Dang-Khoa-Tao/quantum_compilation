"""
==============================================================================
Itoko — look-ahead routing with gate commutation, SWAP and Bridge
==============================================================================

Reference: Itoko, Raymond, Imamichi & Matsuo, "Optimization of Quantum Circuit
           Mapping using Gate Transformation and Commutation", 2019
           (arXiv:1907.02686). This file: the heuristic, Algorithm 2.

Itoko and SABRE: the same loop, with 4 differences
--------------------------------------------------
    1. Dependency graph : gates that COMMUTE do not wait for each other.
                          So we need the one-qubit gates in the input too.
    2. Score            : how much closer do the gates get? Higher = better.
                          A gate that comes d steps later counts α^d.
    3. Bridge           : when no SWAP is really useful, run one blocked CNOT
                          with a Bridge.
    4. No decay, no random start: the initial mapping is 0→0, 1→1, 2→2, ...
                          At the end, useless SWAPs at the start are removed.

Core pipeline
-------------
    Input circuit  +  chip (n physical qubits, links)
         │
         ├──► distance_matrix          : from sabre.py
         ▼
    route_itoko                        ← Algorithm 2 from the paper
         ├──► build_commuting_dag      : which gate waits for which (Algorithm 3)
         │        └──► gate_type       : "Z", "X" or "other" on each qubit
         ├──► find_steps               : d(K, g), how many steps after K is gate g?
         ├──► cost, apply_swap         : score of a SWAP = cost before - cost after
         └──► move_together            : the emergency exit (line 17)
         ▼
    remove_first_swaps                 : post-processing (Sec. 5.2)

Key symbols (the others are the same as in sabre.py)
----------------------------------------------------
    K        : blocking gates          the front layer, F in sabre.py
    U        : the gates that count in the score: K and the gates up to 10 steps later
    step[g]  : d(K, g) in the paper    0 for a gate in K, 1 for the next ones, ...
    γ (gamma): weight of a gate        γ(g) = α^step[g]       (α = 0.5)
    S        : gates in K whose two qubits are exactly 2 links apart (Bridge possible)
    m        : the physical qubit in the middle of a Bridge

Input format
------------
    circuit : list[tuple]   gates on LOGICAL qubits, one-qubit gates too, e.g.
              [("h", 0), ("cx", 0, 1), ("t", 1), ("cx", 1, 2)]

Output format
-------------
    ("h", p)              one-qubit gate on physical qubit p
    ("cx", p, q)          CNOT p → q
    ("swap", p, q)        3 CNOTs
    ("bridge", p, m, q)   CNOT p → q through the middle qubit m, 4 CNOTs:
                          m→q, p→m, m→q, p→m. No qubit moves.

==============================================================================
"""
import os
import random
import sys

# This makes the main folder visible, so that sabre/sabre.py can be imported
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sabre.sabre import apply_swap, distance_matrix


# --- Step 1: which gates commute? ---
def gate_type(gate, a):
    """
    What does this gate look like on its qubit a?

    Returns
    -------
    "Z"     : rz, t, tdg, s, sdg, z   or the CONTROL of a CNOT
    "X"     : rx, x                   or the TARGET of a CNOT
    "other" : everything else, for example h

    Rule (Fig. 4 of the paper)
    --------------------------
        Two gates commute on a shared qubit if both are "Z" there, or both "X".

    Example
    -------
        gate_type(("cx", 3, 5), 3) = "Z"       qubit 3 is the control
        gate_type(("cx", 3, 5), 5) = "X"       qubit 5 is the target
        gate_type(("h", 3), 3)     = "other"
    """
    name = gate[0]
    if name == "cx":
        return "Z" if a == gate[1] else "X"
    if name in ("rz", "t", "tdg", "s", "sdg", "z"):
        return "Z"
    if name in ("rx", "x"):
        return "X"
    return "other"


# --- Step 2: circuit -> dependency DAG with commutation ---
def build_commuting_dag(circuit):
    """
    Find out which gate waits for which. Gates that commute do NOT wait.

    Idea
    ----
        Follow one qubit from left to right and cut its gates into GROUPS:
        neighbours with the same type (Z or X) are in the same group.

            t(0)  cx(0,1)  cx(0,2)  |  h(0)  |  cx(3,0)  x(0)
             Z      Z        Z      | other  |    X       X
            ------ group 1 -------- | group2 | --- group 3 ---

        Inside a group the order is free. Every gate waits for ALL gates of the
        group before it. Two "other" gates are never in the same group.

    Returns
    -------
    succ, pred_count : the same as build_dag in sabre.py

    The paper (Algorithm 3) checks all pairs of gates instead. That is slower,
    and gives the same order rules.

    Example (Fig. 3 of the paper, with qubits 0..3)
    -----------------------------------------------
        circuit    = [cx(0,1), cx(2,3), cx(1,2), rz(1), cx(1,0)]
        succ       = [[2, 3, 4], [2], [], [], []]
        pred_count = [0, 0, 2, 1, 1]           rz(1) and cx(1,0) do not wait for cx(1,2)
    """
    succ = [[] for _ in circuit]
    pred_count = [0] * len(circuit)
    group = {}                                 # qubit -> gates of its current group
    before = {}                                # qubit -> gates of the group before that
    type_of = {}                               # qubit -> type of its current group

    for i, gate in enumerate(circuit):
        preds = set()                          # gates that gate i waits for
        for a in gate[1:]:
            kind = gate_type(gate, a)
            if a not in group:                 # first gate on this qubit
                group[a], before[a] = [], []
            elif kind == "other" or kind != type_of[a]:
                before[a] = group[a]           # a new group starts
                group[a] = []
            type_of[a] = kind
            group[a].append(i)
            preds.update(before[a])

        for p in preds:
            succ[p].append(i)                  # gate i waits for gate p
        pred_count[i] = len(preds)
    return succ, pred_count


# --- Step 3: how far away in the circuit is a gate? ---
def find_steps(K, succ, pred_count, max_step=10):
    """
    step[g] = d(K, g) in the paper: how many steps after K comes gate g?

    We go layer by layer: pretend that all gates of a layer have run. The gates
    that become ready are the next layer. (find_E in sabre.py is the same idea.)

    Parameters
    ----------
    K          : list[int]   blocking gates = layer 0
    max_step   : int         later gates are ignored (paper: 10)

    Returns
    -------
    step : dict[int, int]    step[g] = 0, 1, ..., max_step.
                             Gates that are too far away are not in the dictionary.

    Example
    -------
        circuit = [cx(0,1), h(1), cx(1,2)],  K = [0]   →   {0: 0, 1: 1, 2: 2}
    """
    left = {}                                  # g -> how many gates g still waits for
    step = {}
    layer = list(K)
    for d in range(max_step + 1):
        next_layer = []
        for g in layer:
            step[g] = d
            for v in succ[g]:                  # gates that wait for g
                if v not in left:
                    left[v] = pred_count[v]    # copy: we only pretend
                left[v] -= 1
                if left[v] == 0:
                    next_layer.append(v)
        layer = next_layer
    return step


# --- Step 4: score of a mapping ---
def cost(gates, gamma, circuit, pi, D):
    """
    c(l, U) in the paper: how far apart are the qubits of the coming CNOTs?

        cost = sum of  γ(g) · D[π(a)][π(b)]   over the CNOTs g = (a, b) in gates

    The score of a SWAP is   cost before the SWAP  -  cost after the SWAP.
    Higher = better: the gates come closer together.

    Parameters
    ----------
    gates : list[int]            gate numbers (only CNOTs)
    gamma : dict[int, float]     gamma[g] = weight of gate g
    """
    total = 0
    for g in gates:
        _, a, b = circuit[g]
        total += gamma[g] * D[pi[a]][pi[b]]
    return total


# --- The emergency exit, line 17 ---
def move_together(gate, pi, links, D):
    """
    Bring the two qubits of ONE blocked CNOT together, one SWAP after the other.
    Every SWAP makes their distance 1 smaller, until they are neighbours.

    Returns
    -------
    swaps : list[tuple[int, int]]   the SWAPs that were done
    pi    : list[int]               the mapping after them
    """
    _, a, b = gate
    swaps = []
    while D[pi[a]][pi[b]] > 1:
        for swap in links:
            pi_temp = apply_swap(pi, swap)
            if D[pi_temp[a]][pi_temp[b]] < D[pi[a]][pi[b]]:
                pi = pi_temp                   # this SWAP brings them closer: do it
                swaps.append(swap)
                break
    return swaps, pi


# --- Main algorithm (Algorithm 2) ---
def route_itoko(circuit, links, D, pi, alpha=0.5, max_step=10, use_bridge=True):
    """
    Run all gates of the circuit. When every gate in K is blocked, insert a SWAP
    or a Bridge.

    Parameters
    ----------
    circuit    : list[tuple]             all gates on logical qubits
    links      : list[tuple[int, int]]   connected physical pairs
    D          : list[list[int]]         distance matrix
    pi         : list[int]               initial mapping
    alpha      : float                   weight of the later gates (paper: 0.5)
    max_step   : int                     how far we look ahead (paper: 10 steps)
    use_bridge : bool                    False = "No-Bridge" in Table 2

    Returns
    -------
    output : list[tuple]   the new circuit on PHYSICAL qubits
    pi     : list[int]     the final mapping

    Loop structure (line numbers of Algorithm 2)
    --------------------------------------------
        while K is not empty:
            1. Run every gate in K that can run.                        line 4
            2. Score every link of the chip.                            line 6-7
            3. Best score < 1 and a CNOT with distance 2 in K?
               → run this CNOT with a Bridge.                           line 9-13
            4. Does the best SWAP bring the gates of K closer? → do it. line 14-15
            5. Otherwise bring one gate of K together with SWAPs.       line 17
    """
    # --- Initial state ------------------------------------------------------
    succ, pred_count = build_commuting_dag(circuit)
    K = [g for g in range(len(circuit)) if pred_count[g] == 0]
    output = []

    def finish(g):
        """Gate g has run: remove it from K and tell the waiting gates."""
        K.remove(g)
        for s in succ[g]:
            pred_count[s] -= 1
            if pred_count[s] == 0:                      # s waits for nobody now
                K.append(s)

    def distance(g, mapping):
        """Number of links between the two qubits of CNOT g."""
        _, a, b = circuit[g]
        return D[mapping[a]][mapping[b]]

    # --- Main loop ----------------------------------------------------------
    while K:

        # ------------------------------------------------------------------
        # Step 1: run every gate that can run. One-qubit gates always can.
        # ------------------------------------------------------------------
        ready = [g for g in K if len(circuit[g]) == 2 or distance(g, pi) == 1]
        if ready:
            for g in ready:
                name = circuit[g][0]
                qubits = [pi[a] for a in circuit[g][1:]]     # logical -> physical
                output.append((name, *qubits))
                finish(g)
            continue                                    # maybe new gates can run now

        # ------------------------------------------------------------------
        # Step 2: only blocked CNOTs are left in K. Score EVERY link.
        #   U     = the CNOTs that count: K and the ones up to 10 steps later
        #   score = how much closer do they get?
        # ------------------------------------------------------------------
        step = find_steps(K, succ, pred_count, max_step)
        U = [g for g in step if circuit[g][0] == "cx"]
        gamma = {g: alpha ** step[g] for g in U}        # 1, 0.5, 0.25, ...
        now = cost(U, gamma, circuit, pi, D)
        score = {}
        for swap in links:
            pi_temp = apply_swap(pi, swap)              # only pretend
            score[swap] = now - cost(U, gamma, circuit, pi_temp, D)
        # Several links often have the same score: choose one randomly.
        highest = max(score.values())
        best = random.choice([s for s in score if score[s] >= highest - 1e-12])

        # ------------------------------------------------------------------
        # Step 3: Bridge? A Bridge runs one gate and moves nothing. The paper
        #   gives it the score 1: one gate comes from distance 2 to 1.
        #   So the Bridge wins when the best SWAP has a score below 1.
        # ------------------------------------------------------------------
        S = [g for g in K if distance(g, pi) == 2]
        if use_bridge and S and score[best] < 1:
            g = S[0]                                    # the paper: "some g in S"
            _, a, b = circuit[g]
            p, q = pi[a], pi[b]
            m = [x for x in range(len(D)) if D[p][x] == 1 and D[x][q] == 1][0]
            output.append(("bridge", p, m, q))
            finish(g)                                   # the gate has run, pi stays the same
            continue

        # ------------------------------------------------------------------
        # Step 4: the best SWAP, but only if the gates of K really come closer.
        # Step 5: otherwise help one gate of K until it can run. This is rare,
        #   but without it the loop could go on forever.
        # ------------------------------------------------------------------
        pi_temp = apply_swap(pi, best)
        if sum(distance(g, pi_temp) for g in K) < sum(distance(g, pi) for g in K):
            swaps = [best]
            pi = pi_temp
        else:
            swaps, pi = move_together(circuit[K[0]], pi, links, D)
        for swap in swaps:
            output.append(("swap", *swap))

    return output, pi


# --- Post-processing ---
def remove_first_swaps(output, pi):
    """
    A SWAP before the first CNOT on its two qubits is useless: we can put the
    two qubits at their new places from the beginning (Sec. 5.2).

    Parameters
    ----------
    output : list[tuple]   from route_itoko
    pi     : list[int]     the initial mapping that was used

    Returns
    -------
    new_output : list[tuple]   without the useless SWAPs
    pi         : list[int]     the new initial mapping

    Example
    -------
        pi = [0, 1, 2],  output = [("swap", 0, 1), ("cx", 1, 2)]
        →  pi = [1, 0, 2],  output = [("cx", 1, 2)]
    """
    touched = set()                            # physical qubits that had a CNOT or a kept SWAP
    waiting = {}                               # p -> one-qubit gates that ran on p so far
    new_output = []
    for gate in output:
        name, qubits = gate[0], gate[1:]
        if name == "swap" and not touched & set(qubits):
            p, q = qubits
            pi = apply_swap(pi, (p, q))        # start with the qubits already exchanged
            # their one-qubit gates move to the new places too
            waiting[p], waiting[q] = waiting.get(q, []), waiting.get(p, [])
        elif len(qubits) == 1 and qubits[0] not in touched:
            waiting.setdefault(qubits[0], []).append(name)
        else:
            for p in qubits:                   # from now on p is touched
                for one_qubit_gate in waiting.pop(p, []):
                    new_output.append((one_qubit_gate, p))
                touched.add(p)
            new_output.append(gate)
    for p in waiting:                          # qubits without any CNOT
        for one_qubit_gate in waiting[p]:
            new_output.append((one_qubit_gate, p))
    return new_output, pi


# --- Helper: count the added gates ---
def count_added(output):
    """Returns (number of SWAPs, number of Bridges). Each one adds 3 CNOTs."""
    swaps = sum(gate[0] == "swap" for gate in output)
    bridges = sum(gate[0] == "bridge" for gate in output)
    return swaps, bridges


# --- The full method ---
def itoko(circuit, n, links, use_bridge=True):
    """
    Route the circuit. The start is the trivial mapping 0→0, 1→1, 2→2, ...

    Returns
    -------
    output : list[tuple]   the new circuit
    pi     : list[int]     its initial mapping
    final  : list[int]     its final mapping
    """
    D = distance_matrix(n, links)
    pi = list(range(n))                        # one logical qubit on every physical qubit
    output, final = route_itoko(circuit, links, D, pi, use_bridge=use_bridge)
    output, pi = remove_first_swaps(output, pi)
    return output, pi, final


# --- Demo ---
# Chip    :  0 – 1 – 2          (Figure 1b of the paper, its qubits 1..4 are 0..3 here)
#                |
#                3
# Circuit :  cx(0,1)  t(0)  cx(2,3)  cx(3,1)  cx(1,2)
#
# Only cx(2,3) is blocked. The best SWAP (1,3) helps it, but then cx(1,2) is too
# far apart: 2 SWAPs. A Bridge through qubit 1 moves nothing: 1 Bridge is enough.
if __name__ == "__main__":
    links = [(0, 1), (1, 2), (1, 3)]
    circuit = [("cx", 0, 1), ("t", 0), ("cx", 2, 3), ("cx", 3, 1), ("cx", 1, 2)]

    for use_bridge in (False, True):
        output, start, final = itoko(circuit, 4, links, use_bridge)
        print("with Bridge" if use_bridge else "only SWAPs")
        print("   initial mapping:", start)
        for gate in output:
            print("  ", gate)                  # physical qubits
        print("   SWAPs, Bridges:", count_added(output))
