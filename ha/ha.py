"""
==============================================================================
HA — Hardware-Aware heuristic for qubit routing
==============================================================================

Reference: Niu, Suau, Staffelbach & Todri-Sanial, "A Hardware-Aware Heuristic for
           the Qubit Mapping Problem in the NISQ Era", 2020 (arXiv:2010.03397).

HA = SABRE with two changes
---------------------------
    1. New distance matrix D : not only the number of links, but also the
                               ERROR and the TIME of the SWAPs on the way.
    2. New tool, the BRIDGE  : runs a blocked CNOT without moving any qubit.

Core pipeline
-------------
    chip (links)  +  calibration data (error and time of every CNOT)
         │
         ├──► swap_error, swap_time : cost of one SWAP on a link, Eq. (1), (2)
         ├──► distance_matrix       : from sabre.py, used 3 times → S, E_table, T
         └──► normalize             : bring the 3 tables to the same size
         ▼
    D = α1 · S  +  α2 · E_table  +  α3 · T                             Eq. (3)
         │
         ▼
    route_ha                        ← Algorithm 1 from the paper
         ├──► build_dag, find_E, apply_swap : the same as SABRE (from sabre.py)
         ├──► H_ha                  : score of a candidate SWAP, Eq. (5)
         └──► effect                : is the SWAP good for the later gates? Eq. (6)
                                      yes → SWAP,   no → Bridge

New symbols (the others are the same as in sabre.py)
----------------------------------------------------
    S        : distance matrix that counts links (this is D of SABRE)
    E_table  : distance matrix of the SWAP errors. The paper calls it E too, but
               here E is already the extended set.
    T        : distance matrix of the SWAP times
    α (alpha): (α1, α2, α3), how important S, E_table and T are
    m        : the physical qubit in the middle of a Bridge

==============================================================================
"""
import os
import random
import sys

# This makes the main folder visible, so that sabre/sabre.py can be imported
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sabre.sabre import apply_swap, build_dag, distance_matrix, find_E


# --- Cost of one SWAP on a link ---
def swap_error(error_pq, error_qp):
    """
    Error of one SWAP on the link p–q, Eq. (1).

    Parameters
    ----------
    error_pq : float   error of the CNOT p → q
    error_qp : float   error of the CNOT q → p

    Formula
    -------
        A SWAP is 3 CNOTs: one direction is used twice, the other one once.
        We use the better direction twice. All 3 CNOTs must succeed:
            error = 1 - s_pq · s_qp · max(s_pq, s_qp)        s = 1 - error of a CNOT

    Example
    -------
        swap_error(0.10, 0.10) = 1 - 0.9 · 0.9 · 0.9 = 0.271
    """
    s_pq = 1 - error_pq                        # success rate of p → q
    s_qp = 1 - error_qp                        # success rate of q → p
    return 1 - s_pq * s_qp * max(s_pq, s_qp)


def swap_time(time_pq, time_qp):
    """
    Time of one SWAP on the link p–q, Eq. (2).
    The 3 CNOTs run one after the other, so their times add up.
    We use the faster direction twice.

    Example
    -------
        swap_time(400, 450) = 400 + 450 + 400 = 1250 ns
    """
    return time_pq + time_qp + min(time_pq, time_qp)


# --- The new distance matrix ---
def normalize(table):
    """
    Divide a table by its size, so that tables with different units
    (links, error, nanoseconds) can be added.

        size = square root of the sum of all squared entries

    The paper only says "each matrix is normalised", not how. This is our choice.
    """
    total = 0
    for row in table:
        for x in row:
            total += x * x
    size = total ** 0.5
    return [[x / size for x in row] for row in table]


def ha_distance_matrix(n, links, cnot_error, cnot_time, alpha):
    """
    The distance matrix of HA, Eq. (3).

    Parameters
    ----------
    n          : int                       number of physical qubits
    links      : list[tuple[int, int]]     connected pairs (p, q)
    cnot_error : dict[tuple, float]        cnot_error[(p, q)] = error of the CNOT p → q
    cnot_time  : dict[tuple, float]        cnot_time[(p, q)]  = its time in ns
                                           (both need (p, q) and (q, p))
    alpha      : tuple[float]              (α1, α2, α3)

    Returns
    -------
    D : list[list[float]]
        D = α1 · S + α2 · E_table + α3 · T          (all three are normalized)

    Values of alpha in the paper
    ----------------------------
        (1,   0,   0  ) : only the number of SWAPs, for large circuits
        (0.5, 0.5, 0  ) : SWAPs and error
        (0.5, 0,   0.5) : SWAPs and time
    """
    # Cost of one SWAP on every link
    error_weight = {}
    time_weight = {}
    for p, q in links:
        error_weight[(p, q)] = swap_error(cnot_error[(p, q)], cnot_error[(q, p)])
        time_weight[(p, q)] = swap_time(cnot_time[(p, q)], cnot_time[(q, p)])

    # The same function as in SABRE, with 3 different weights
    S = normalize(distance_matrix(n, links))
    E_table = normalize(distance_matrix(n, links, error_weight))
    T = normalize(distance_matrix(n, links, time_weight))

    # Mix the three tables
    D = [[0] * n for _ in range(n)]
    for p in range(n):
        for q in range(n):
            D[p][q] = alpha[0] * S[p][q] + alpha[1] * E_table[p][q] + alpha[2] * T[p][q]
    return D


# --- Score of one candidate SWAP ---
def total_distance(gates, circuit, pi, D):
    """
    Sum of D[π(a)][π(b)] over some gates.
    gates = list of gate numbers, for example F or E.
    """
    total = 0
    for g in gates:
        a, b = circuit[g]
        total += D[pi[a]][pi[b]]
    return total


def H_ha(F, E, circuit, pi_temp, D, W=0.5):
    """
    Heuristic cost, Eq. (5) of the paper. Lower = better.

        H = average distance of the gates in F  +  W · average distance in E

    The same as H of SABRE, but D is the new matrix and there is NO decay.
    pi_temp is the mapping AFTER the SWAP.
    """
    front = total_distance(F, circuit, pi_temp, D) / len(F)
    later = total_distance(E, circuit, pi_temp, D) / len(E) if E else 0
    return front + W * later


def effect(E, circuit, pi, pi_temp, D):
    """
    What does a SWAP do to the later gates? Eq. (6).

        effect = (total distance in E now) - (total distance in E after the SWAP)

        effect > 0 : the later gates come closer    → the SWAP is good for them
        effect < 0 : the later gates get farther    → better not to move: Bridge
    """
    return total_distance(E, circuit, pi, D) - total_distance(E, circuit, pi_temp, D)


# --- Main algorithm: one pass over the circuit (Algorithm 1) ---
def route_ha(circuit, links, D, pi, use_bridge=True):
    """
    Run all gates of the circuit. When every ready gate is blocked, insert a
    SWAP or a Bridge.

    Parameters
    ----------
    circuit    : list[tuple[int, int]]   CNOTs on logical qubits
    links      : list[tuple[int, int]]   connected physical pairs
    D          : list[list[float]]       from ha_distance_matrix
    pi         : list[int]               initial mapping
    use_bridge : bool                    False = only SWAPs (to see what the Bridge does)

    Returns
    -------
    output : list[tuple]
        The new circuit on PHYSICAL qubits, in the order of running:
        ("cx", p, q)          CNOT p → q
        ("swap", p, q)        3 CNOTs
        ("bridge", p, m, q)   CNOT p → q through the middle qubit m, 4 CNOTs:
                              m→q, p→m, m→q, p→m. No qubit moves.
    pi : list[int]
        The final mapping.

    Loop structure
    --------------
        while F is not empty:
            1. Run every gate in F whose qubits are neighbours.      (as in SABRE)
            2. Otherwise score every candidate SWAP.                 (as in SABRE)
            3. Take the SWAP with the lowest score.                  (as in SABRE)
            4. Does it make a gate of F executable, but hurt the later gates?
               yes → do not move. Run this gate with a Bridge.       (NEW)
               no  → do the SWAP.
    """
    # --- Initial state ------------------------------------------------------
    neighbours = set(links) | {(q, p) for p, q in links}            # both directions
    succ, pred_count = build_dag(circuit)
    F = [g for g in range(len(circuit)) if pred_count[g] == 0]      # ready gates
    output = []

    def can_run(g, mapping):
        """Are the two qubits of gate g neighbours in this mapping?"""
        a, b = circuit[g]
        return (mapping[a], mapping[b]) in neighbours

    def finish(g):
        """Gate g has run: remove it from F and tell the waiting gates."""
        F.remove(g)
        for s in succ[g]:
            pred_count[s] -= 1
            if pred_count[s] == 0:                      # s waits for nobody now
                F.append(s)

    # --- Main loop ----------------------------------------------------------
    while F:

        # ------------------------------------------------------------------
        # Step 1: run every gate whose qubits are neighbours.
        # ------------------------------------------------------------------
        ready = [g for g in F if can_run(g, pi)]
        if ready:
            for g in ready:
                a, b = circuit[g]
                output.append(("cx", pi[a], pi[b]))     # logical -> physical
                finish(g)
            continue                                    # maybe new gates can run now

        # ------------------------------------------------------------------
        # Step 2: all gates in F are blocked. Score the candidate SWAPs.
        # ------------------------------------------------------------------
        used = {pi[q] for g in F for q in circuit[g]}   # physical qubits used by F
        E = find_E(F, succ, pred_count, size=20)
        score = {}
        for swap in links:
            if swap[0] in used or swap[1] in used:
                pi_temp = apply_swap(pi, swap)          # only pretend
                score[swap] = H_ha(F, E, circuit, pi_temp, D)

        # ------------------------------------------------------------------
        # Step 3: the best SWAP. It is not done yet!
        # ------------------------------------------------------------------
        lowest = min(score.values())
        best = random.choice([s for s in score if score[s] <= lowest + 1e-12])
        pi_temp = apply_swap(pi, best)                  # the mapping if we do it

        # ------------------------------------------------------------------
        # Step 4: SWAP or Bridge?
        #   solved = gates of F that could run after this SWAP.
        #   Such a gate is exactly 2 links apart now, so a Bridge is possible.
        #   (1e-12 only protects against tiny rounding errors.)
        # ------------------------------------------------------------------
        solved = [g for g in F if can_run(g, pi_temp)]
        if use_bridge and solved and effect(E, circuit, pi, pi_temp, D) < -1e-12:
            # Bridge: the SWAP would move one qubit of the gate to the middle.
            # So the other end of the SWAP is the middle qubit m.
            g = solved[0]
            a, b = circuit[g]
            p, q = pi[a], pi[b]
            if best[0] in (p, q):
                m = best[1]
            else:
                m = best[0]
            output.append(("bridge", p, m, q))
            finish(g)                                   # the gate has run, pi stays the same
        else:
            pi = pi_temp                                # SWAP: pi changes
            output.append(("swap", *best))

    return output, pi


# --- Helper: count the added gates ---
def count_added(output):
    """
    Number of added CNOTs.
        SWAP   : 3 CNOTs                                          → 3 added
        Bridge : 4 CNOTs, but it replaces 1 CNOT of the circuit   → 3 added
    """
    added = 0
    for gate in output:
        if gate[0] in ("swap", "bridge"):
            added += 3
    return added


# --- The full method: initial mapping + routing ---
def ha(circuit, n, links, D, attempts=5):
    """
    The same idea as sabre() in sabre.py: random start, forward – backward –
    forward, and keep the best attempt.
    (The paper also has a second way to find the start, HSA. It is not here.)

    Returns
    -------
    output : list[tuple]   the new circuit, see route_ha
    pi     : list[int]     its initial mapping
    final  : list[int]     its final mapping
    """
    n_logical = 1 + max(max(gate) for gate in circuit)
    best = None

    for _ in range(attempts):
        pi = random.sample(range(n), n_logical)         # random initial mapping
        _, pi = route_ha(circuit, links, D, pi)         # forward : keep only π
        _, pi = route_ha(circuit[::-1], links, D, pi)   # backward: keep only π
        output, final = route_ha(circuit, links, D, pi) # forward : this one counts

        # Keep the attempt with the fewest added gates.
        if best is None or count_added(output) < count_added(best[0]):
            best = (output, pi, final)
    return best


# --- Demo: Figure 5 of the paper ---
# Chip    : ibmq_valencia     0 – 1 – 2
#                                 |
#                                 3 – 4
# Circuit : g1 = CX(1,2)  g2 = CX(3,4)  g3 = CX(0,3)  g4 = CX(0,1)  g5 = CX(1,2)
#
# g3 is blocked. A SWAP on 0–1 helps g3, but then g5 is blocked (6 added gates).
# A Bridge runs g3 and moves nothing, so g5 is still fine (3 added gates).
if __name__ == "__main__":
    links = [(0, 1), (1, 2), (1, 3), (3, 4)]
    circuit = [(1, 2), (3, 4), (0, 3), (0, 1), (1, 2)]
    start = [0, 1, 2, 3, 4]

    # The same error and time for every CNOT here, in both directions
    cnot_error = {}
    cnot_time = {}
    for p, q in links:
        cnot_error[(p, q)] = cnot_error[(q, p)] = 0.01
        cnot_time[(p, q)] = cnot_time[(q, p)] = 400

    D = ha_distance_matrix(5, links, cnot_error, cnot_time, alpha=(0.5, 0.5, 0))

    for use_bridge in (False, True):
        output, final = route_ha(circuit, links, D, start, use_bridge)
        print("with Bridge" if use_bridge else "only SWAPs")
        for gate in output:
            print("  ", gate)                          # physical qubits
        print("   added gates:", count_added(output))
