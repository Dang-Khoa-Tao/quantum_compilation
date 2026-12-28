# Itoko: routing with gate commutation and Bridges

A simple Python implementation of the heuristic of **Itoko et al.**, written from scratch to follow the paper, and a comparison with [SABRE](../sabre) and [HA](../ha):

> T. Itoko, R. Raymond, T. Imamichi, and A. Matsuo, "Optimization of Quantum Circuit Mapping using Gate Transformation and Commutation," 2019. [arXiv:1907.02686](https://arxiv.org/abs/1907.02686)

This is an independent re-implementation, not the code of the authors.

## What Itoko does differently from SABRE

| | SABRE | Itoko |
|---|---|---|
| Which gate waits? | gates on the same qubit always wait | gates that **commute** do not wait |
| Score of a SWAP | average distance, lowest wins | how much closer do the gates get? Highest wins. A gate that comes $d$ steps later counts $0.5^d$ |
| Blocked gate | SWAP | SWAP **or Bridge** |
| Start mapping | random, then forward, backward, forward | $q_i \to Q_i$. Useless SWAPs at the start are removed at the end |

## The key improvement

**1. Gates that commute do not wait for each other.** On a shared qubit, two gates may change places if they have the same type:

- type Z: the control of a CNOT, and $R_z$, $T$, $S$, $Z$
- type X: the target of a CNOT, and $R_x$, $X$

So more gates can run now, and fewer SWAPs are needed.

**2. One score chooses between SWAP and Bridge.** A Bridge runs a CNOT between two qubits that are 2 links apart, with 4 CNOTs through the qubit in the middle. No qubit moves. SWAP and Bridge both add 3 CNOTs, and a Bridge always has the score 1. So a SWAP with a score below 1 is bad for the later gates, and Itoko uses the Bridge.

## Itoko step by step

![Itoko on a 4-qubit chip](images/itoko_star.gif)

A circuit with 7 CNOTs on the chip of Figure 1b in the paper. We chose this circuit because it shows all ideas: $g_2$ and $g_3$ run before the blocked $g_1$, because they commute with it. Then one SWAP and one Bridge are enough. Without commutation or without Bridges, three are needed.

## Algorithm 2

Written with the names used in the code (function `route_itoko`):

```text
Input : dependency DAG with commutation, mapping π, distance matrix D, chip graph G
K = gates that wait for no other gate

while K is not empty:
    run every gate in K that can run, and update K

    if every gate in K is blocked:
        U = the gates in K and the gates up to 10 steps later
        for each link of the chip:
            score[SWAP] = cost(U, π) - cost(U, π after this SWAP)
        best = the SWAP with the highest score

        if score[best] < 1 and a gate in K has distance 2:
            run this gate with a Bridge              # π stays the same
        else if best brings the gates of K closer:
            do the SWAP and update π
        else:
            bring one gate of K together with SWAPs  # rare, avoids an endless loop
```

$$
\mathrm{cost}(U, \pi) = \sum_{g = (a,b) \in U} 0.5^{\,d(g)} \cdot D[\pi(a)][\pi(b)], \qquad d(g) = \text{steps from } K \text{ to } g
$$

## Results 1: the table of the paper

17 of the circuits in Table 2 of the paper, on the same chip (ibmqx3, 16 qubits) and with the same start mapping. The numbers count SWAPs + Bridges.

<img src="images/results_table2.png" width="720" alt="Itoko compared with the numbers of the paper">

Often several SWAPs have the same score, and the paper does not say which one it takes. We choose randomly, so every circuit runs 10 times. **Bold** = the number of the paper is between our lowest and highest result. This is true for 13 of 17 circuits, with and without Bridges. On average, we need 4% more gates than the paper without Bridges, and 5% more with them.

## Results 2: against SABRE and HA

The same 26 circuits, the same chip (IBM Q20 Tokyo, 20 qubits), and the same rules as for [SABRE](../sabre#results) and [HA](../ha#results-1-added-gates-on-the-benchmark-of-the-paper): best of 5 attempts, three passes. So this compares only the routing, not the start mapping.

<img src="images/results_compare.png" width="760" alt="SABRE, HA and Itoko on 26 benchmark circuits">

| Column | Meaning |
|---|---|
| $n$ | number of logical qubits |
| $g_{ori}$ | number of gates in the **ori**ginal circuit |
| $g$ | number of added gates: 3 for a SWAP, 3 for a Bridge. Bold = best |
| bridges | how many Bridges Itoko uses |
| $t$ | runtime of all three passes, in seconds. 0 means less than 0.001 s |
| $\Delta g$ | change of the added gates. Negative = Itoko is better |

- **Large circuits:** Itoko adds 38,172 gates in total, SABRE 67,710 (**44% less**), and HA 45,369 (**16% less**). Itoko is the best on all 14.
- **QFT:** Itoko is the best on all four, with 18% fewer added gates than SABRE in total.
- **Small and Ising circuits:** SABRE and Itoko add the same number of gates.

Runtimes: MacBook Air with Apple M4, Python 3.10 in a Linux virtual machine.

## Which idea helps?

Commutation and Bridge switched off, one after the other (average of 10 attempts, all circuits together):

| Added gates | large | QFT |
|---|---|---|
| full | 42,081 | 503 |
| no commutation | 44,842 (+7%) | 643 (+28%) |
| no Bridge | 52,903 (+26%) | 503 (0%) |
| neither | 63,650 (+51%) | 643 (+28%) |

- **Large circuits need the Bridge most.** Commutation alone is a small gain there.
- **QFT needs commutation.** Many gates of a QFT commute, and Itoko uses no Bridge there.
- **Together they are stronger:** without both, the large circuits need 51% more gates, which is more than 7% + 26%.

## How to run

```bash
pip install numpy matplotlib pillow
cd itoko
python itoko.py            # small demo
python check.py            # tests: does the new circuit give the same quantum state?
python animate.py          # makes the animation
python evaluate.py         # results 1, about 1 minute
python compare.py          # results 2, less than 1 minute
python ablation.py         # which idea helps, a few minutes
```

`itoko.py`, `evaluate.py`, `compare.py` and `ablation.py` need only the Python standard library and the folders `../sabre` and `../ha`.

| File | Content |
|---|---|
| `itoko.py` | the algorithm |
| `check.py` | tests of every function, and 300 random circuits |
| `animate.py` | the animation above |
| `evaluate.py` | results 1, writes `results_itoko.csv` |
| `compare.py` | results 2, writes `results_compare.csv` |
| `ablation.py` | commutation and Bridge on and off |

**Notes**
- The exact algorithm of the paper (Algorithm 1, for very small circuits) is not included.
- The paper does not list the links of ibmqx3. The list in `evaluate.py` is not from the paper. With it, `ising_model_13` and `ising_model_16` give exactly the numbers of the paper.
- In the public files `qft_10` and `qft_16`, the `rz` gates are on the wrong qubit, so more gates commute than in a real QFT. Without these two files, commutation saves less: switched off, `qft_13` needs 25% and `qft_20` 15% more gates.

## Citation

```bibtex
@misc{itoko2019optimization,
  author = {Itoko, Toshinari and Raymond, Rudy and Imamichi, Takashi and Matsuo, Atsushi},
  title  = {Optimization of Quantum Circuit Mapping using Gate Transformation and Commutation},
  year   = {2019},
  note   = {arXiv:1907.02686}
}
```
