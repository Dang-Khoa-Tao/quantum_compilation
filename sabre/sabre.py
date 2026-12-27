"""
==============================================================================
SABRE — SWAP-based BidiREctional heuristic search for qubit routing
==============================================================================

Reference: Li, Ding & Xie, "Tackling the Qubit Mapping Problem for NISQ-Era
           Quantum Devices", ASPLOS 2019 (arXiv:1809.02573).

Core pipeline
-------------
    Input circuit  +  chip (n physical qubits, links)
         │
         ├──► distance_matrix : D[p][q] = shortest path p→q (links can have weights)
         │
         ▼
    sabre                     : repeat 5 times, keep the result with fewest SWAPs
         │
         │    random π ──► route forward ──► route backward ──► route forward
         │                 (keep only π)     (keep only π)      (this one counts)
         ▼
    route                     ← Algorithm 1 from the paper
         ├──► build_dag       : which gate waits for which
         ├──► find_E          : the next 20 gates after the front layer
         ├──► apply_swap      : π_temp = mapping after a candidate SWAP
         └──► H               : score of a candidate SWAP, Eq. (2)
         │
         ▼
    (new circuit with SWAPs, initial mapping, final mapping)

Key symbols used throughout the file
------------------------------------
    π  (pi)   : logical → physical    pi[a] = physical qubit that holds logical a
    π_temp    : the mapping if we did a candidate SWAP (only pretend)
    F         : Front Layer           gates that wait for no other gate
    E         : Extended Set          the next gates after F (lookahead)
    D[p][q]   : distance between physical qubits p and q (sum of link weights)
    H(SWAP)   : score of a candidate SWAP, lower = better
    a, b      : logical qubits
    p, q      : physical qubits (in H, route and apply_swap)

Input format
------------
    circuit : list[tuple[int, int]]   CNOTs on LOGICAL qubits, e.g. [(0, 1), (1, 2)]
              One-qubit gates are left out: they never need a SWAP (Sec. IV-A).
    links   : list[tuple[int, int]]   pairs of PHYSICAL qubits that are connected
    weight  : dict[tuple, float]      optional: {(p, q): cost of this link}.
                                      None = every link costs 1, as in the paper.

==============================================================================
"""
import random
from collections import deque


# --- Helper: chip -> distance matrix ---
def distance_matrix(n, links, weight=None):
    """
    Shortest distance between all pairs of physical qubits. Links can have weights.

    Parameters
    ----------
    n      : int                       number of physical qubits
    links  : list[tuple[int, int]]     connected pairs (p, q)
    weight : dict[tuple, float]        weight[(p, q)] = cost of this link, >= 0.
                                       None = every link costs 1 (SABRE paper).

    Returns
    -------
    D : list[list[float]]
        D[p][q] = cost of the cheapest path from p to q (sum of its links).
        Without weights this is the number of links, as in the paper.

    Example
    -------
        links 0–1, 0–2, 2–1
        weight = None                             →  D[0][1] = 1   (direct)
        weight = {(0,1): 5, (0,2): 1, (2,1): 1}   →  D[0][1] = 1 + 1 = 2
                                                      (0→2→1 is cheaper than 5)
    """
    # adj[p] = list of (neighbour, cost of the link to it)
    adj = [[] for _ in range(n)]
    for p, q in links:
        w = 1 if weight is None else weight[(p, q)]
        adj[p].append((q, w))                  # p -> q
        adj[q].append((p, w))                  # q -> p, same cost

    # From each start qubit s, find the cheapest way to all others
    D = []
    for s in range(n):
        d = [float("inf")] * n
        d[s] = 0
        queue = deque([s])
        while queue:
            u = queue.popleft()
            for v, w in adj[u]:
                if d[u] + w < d[v]:            # is s -> ... -> u -> v cheaper?
                    d[v] = d[u] + w            # yes: remember the new cost
                    queue.append(v)            # v changed, so check its neighbours (again)
        D.append(d)                            # d is row s of the matrix
    return D


# --- Helper: circuit -> dependency DAG ---
def build_dag(circuit):
    """
    Find out which gate waits for which.
    Gates that share a qubit must run in their original order.
    Gates without a common qubit do not depend on each other.

    Parameters
    ----------
    circuit : list[tuple[int, int]]   CNOTs on logical qubits

    Returns
    -------
    succ : list[list[int]]
        succ[i] = gates that wait directly for gate i (successors).
    pred_count : list[int]
        pred_count[i] = how many gates gate i still waits for.
        Gate i is ready  ⟺  pred_count[i] == 0.

    Formula
    -------
        preds(i)      = { last_on[q] : q is a qubit of gate i }
        pred_count[i] = |preds(i)|
        for each p in preds(i):  succ[p].append(i)

    Example
    -------
        circuit    = [(0,1), (2,3), (1,2)]
        succ       = [[2], [2], []]        gate 2 waits for gates 0 and 1
        pred_count = [0, 0, 2]
    """
    last_on = {}                               # qubit -> last gate that used it
    succ = [[] for _ in circuit]
    pred_count = [0] * len(circuit)

    for i, qubits in enumerate(circuit):
        # A set {...}, so the same gate is counted only once
        # (both qubits may come from the same previous gate).
        preds = {last_on[q] for q in qubits if q in last_on}
        for p in preds:                        # here p is a gate, not a qubit
            succ[p].append(i)                  # gate i waits for gate p
        pred_count[i] = len(preds)
        for q in qubits:
            last_on[q] = i                     # gate i is now the last one on q
    return succ, pred_count


# --- Helper: extended set E (lookahead) ---
def find_E(F, succ, pred_count, size):
    """
    Find the next gates after the front layer.
    We PRETEND that the gates in F have run, and look which gates become ready.
    No SWAP is applied here, and nothing really runs.

    Parameters
    ----------
    F          : list[int]         gates in the front layer
    succ       : list[list[int]]   from build_dag
    pred_count : list[int]         how many gates each gate still waits for
    size       : int               maximum number of gates in E (paper: 20)

    Returns
    -------
    E : list[int]   gate numbers, nearest gates first

    Same pattern as BFS
    -------------------
        BFS    : add v when it was not visited yet
        find_E : add v when nobody blocks it any more (left[v] == 0)
    """
    left = list(pred_count)                    # copy: we only pretend
    queue = deque(F)
    E = []
    while queue and len(E) < size:
        u = queue.popleft()                    # pretend that gate u has run
        for v in succ[u]:                      # gates that wait for u
            left[v] -= 1                       # v waits for one gate less
            if left[v] == 0:                   # nobody blocks v any more
                queue.append(v)
                E.append(v)
    return E[:size]                            # the last round may add too many


# --- Helper: mapping after a SWAP ---
def apply_swap(pi, swap):
    """
    Return the NEW mapping after SWAP(p, q).

    Parameters
    ----------
    pi   : list[int]         pi[logical] = physical
    swap : tuple[int, int]   (p, q), two physical qubits        

    Returns
    -------
    list[int]   the new mapping after the SWAP

    Example
    -------
        apply_swap([0, 1, 2, 3], (1, 3)) = [0, 3, 2, 1]
    """
    p, q = swap
    return [q if x == p else p if x == q else x for x in pi]


# --- Score of one candidate SWAP ---
def H(F, E, circuit, pi_temp, D, swap, decay, W=0.5):
    """
    Heuristic cost, Eq. (2) of the paper. Lower = better.

    Parameters
    ----------
    F, E    : list[int]               gates in the front layer / extended set
    circuit : list[tuple[int, int]]   to look up the qubits (a, b) of a gate
    pi_temp : list[int]               mapping AFTER the SWAP (the SWAP is already
                                      applied before H is called, see route)
    D       : list[list[int]]         distance matrix
    swap    : tuple[int, int]         (p, q), only used to read the decay
    decay   : list[float]             one value for each physical qubit
    W       : float                   weight of the later gates (paper: 0.5)

    Formula
    -------
        H = max(decay[p], decay[q]) · ( front + W · later )

        front = average of D[π_temp(a)][π_temp(b)] over the gates in F
        later = average of D[π_temp(a)][π_temp(b)] over the gates in E

    Three pieces
    ------------
        front : brings the qubits of the blocked gates together
        later : prefers a SWAP that also helps the next gates
        decay : avoids qubits that were just swapped, so that SWAPs can run
                in parallel
    """
    p, q = swap
    front = sum(D[pi_temp[a]][pi_temp[b]] for a, b in (circuit[g] for g in F)) / len(F)
    later = sum(D[pi_temp[a]][pi_temp[b]] for a, b in (circuit[g] for g in E)) / len(E) if E else 0
    return max(decay[p], decay[q]) * (front + W * later)


# --- Main algorithm: one pass over the circuit (Algorithm 1) ---
def route(circuit, links, D, pi, delta=0.001, reset_after_cnot=True):
    """
    Run all gates of the circuit. Insert a SWAP when every ready gate is blocked.

    Parameters
    ----------
    circuit : list[tuple[int, int]]   CNOTs on logical qubits
    links   : list[tuple[int, int]]   connected physical pairs
    D       : list[list[int]]         distance matrix
    pi      : list[int]               initial mapping
    delta   : float                   decay added after each SWAP (paper: 0.001)
    reset_after_cnot : bool           forget all decay when a CNOT runs (paper: True)

    Returns
    -------
    output : list[tuple]
        The new circuit on PHYSICAL qubits, in the order of running:
        ("cx", p, q) or ("swap", p, q).
    pi : list[int]
        The final mapping.

    Loop structure
    --------------
        while F is not empty:
            1. Run every gate in F whose qubits are neighbours.
               If at least one gate ran, go back to the start of the loop.
            2. Otherwise all gates are blocked: score every candidate SWAP.
            3. Do the SWAP with the lowest score.
            4. Raise the decay of the two swapped qubits.
    """
    # --- Initial state ------------------------------------------------------
    n = len(D)                                                      # physical qubits
    neighbours = set(links) | {(q, p) for p, q in links}            # both directions
    succ, pred_count = build_dag(circuit)
    F = [g for g in range(len(circuit)) if pred_count[g] == 0]      # ready gates
    decay = [1.0] * n                                               # 1.0 = no penalty
    steps = 0                                                       # SWAPs since the last CNOT
    output = []

    # --- Main loop ----------------------------------------------------------
    while F:

        # ------------------------------------------------------------------
        # Step 1: run every gate whose qubits are neighbours.
        #   gate g = (a, b) can run  ⟺  π(a) and π(b) share a link
        # ------------------------------------------------------------------
        ready = [g for g in F if (pi[circuit[g][0]], pi[circuit[g][1]]) in neighbours]
        if ready:
            for g in ready:
                a, b = circuit[g]
                output.append(("cx", pi[a], pi[b]))     # logical -> physical
                F.remove(g)

                # Tell the waiting gates that g is done.
                for s in succ[g]:
                    pred_count[s] -= 1
                    if pred_count[s] == 0:              # s waits for nobody now
                        F.append(s)

            if reset_after_cnot:                        # paper: reset after a CNOT
                decay = [1.0] * n
                steps = 0
            continue                                    # maybe new gates can run now

        # ------------------------------------------------------------------
        # Step 2: all gates in F are blocked. Score the candidate SWAPs.
        #   Candidate = a link that touches at least one qubit of F.
        #   Other SWAPs cannot bring the blocked qubits closer.
        # ------------------------------------------------------------------
        used = {pi[q] for g in F for q in circuit[g]}   # physical qubits used by F
        E = find_E(F, succ, pred_count, size=20)        # same E for all candidates
        score = {}
        for swap in links:
            if swap[0] in used or swap[1] in used:
                pi_temp = apply_swap(pi, swap)          # only pretend: pi stays the same
                score[swap] = H(F, E, circuit, pi_temp, D, swap, decay)

        # ------------------------------------------------------------------
        # Step 3: do the best SWAP, now for real.
        #   Several SWAPs often have the same score: choose one randomly.
        #   (1e-12 only protects against tiny rounding errors.)
        # ------------------------------------------------------------------
        lowest = min(score.values())
        best = random.choice([s for s in score if score[s] <= lowest + 1e-12])
        pi = apply_swap(pi, best)                       # real: pi changes
        output.append(("swap", *best))

        # ------------------------------------------------------------------
        # Step 4: decay. The two swapped qubits become a little more expensive,
        #   so the next SWAP prefers other qubits.
        #   Paper: δ = 0.001, reset every 5 steps.
        # ------------------------------------------------------------------
        steps += 1
        if steps % 5 == 0:
            decay = [1.0] * n
        else:
            decay[best[0]] += delta
            decay[best[1]] += delta

    return output, pi


# --- Helper: count the inserted SWAPs ---
def count_swaps(output):
    """Number of SWAPs in the new circuit. Each SWAP costs 3 CNOTs."""
    return sum(gate[0] == "swap" for gate in output)


# --- The full method: initial mapping + routing ---
def sabre(circuit, n, links, weight=None, attempts=5):
    """
    Find a good initial mapping and route the circuit.

    Parameters
    ----------
    circuit  : list[tuple[int, int]]   CNOTs on logical qubits
    n        : int                     number of physical qubits
    links    : list[tuple[int, int]]   connected physical pairs
    weight   : dict[tuple, float]      cost of each link, None = all 1 (paper)
    attempts : int                     number of random starts (paper: 5)

    Returns
    -------
    output : list[tuple]   the new circuit, see route
    pi     : list[int]     its initial mapping
    final  : list[int]     its final mapping

    Why forward–backward–forward?
    -----------------------------
        The start is random, so it is usually bad. But the final mapping of a
        pass fits the gates at the END of the circuit well. If we run the
        circuit backward from there, we finish at the BEGINNING of the circuit,
        with a mapping that fits the first gates well. This is a much better
        start for the last forward pass.
    """
    D = distance_matrix(n, links, weight)
    n_logical = 1 + max(max(gate) for gate in circuit)
    best = None

    for _ in range(attempts):
        pi = random.sample(range(n), n_logical)         # random initial mapping
        _, pi = route(circuit, links, D, pi)            # forward : keep only π
        _, pi = route(circuit[::-1], links, D, pi)      # backward: keep only π
        output, final = route(circuit, links, D, pi)    # forward : this one counts

        # Keep the attempt with the fewest SWAPs.
        if best is None or count_swaps(output) < count_swaps(best[0]):
            best = (output, pi, final)
    return best


# --- Demo ---
# Circuit : CX(0,1) → CX(1,2) → CX(2,3) → CX(3,0)      (a ring)
# Chip    : line 0–1–2–3                                (0 and 3 are not connected)
#
# Expected: a ring does not fit on a line, so SWAPs are needed, for any initial
#           mapping. The start is random, so the mapping can differ in each run.
if __name__ == "__main__":
    links = [(0, 1), (1, 2), (2, 3)]
    circuit = [(0, 1), (1, 2), (2, 3), (3, 0)]
    output, start, final = sabre(circuit, 4, links)

    print("initial mapping:", start)                    # start[logical] = physical
    for gate in output:
        print("  ", gate)                              # physical qubits
    print("final mapping:  ", final)
    print("SWAPs:", count_swaps(output))
