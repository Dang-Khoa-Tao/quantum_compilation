# SABRE: qubit mapping and routing

A simple Python implementation of **SABRE** (SWAP-based BidiREctional heuristic search), written from scratch to follow the paper:

> G. Li, Y. Ding, and Y. Xie, "Tackling the Qubit Mapping Problem for NISQ-Era Quantum Devices," ASPLOS 2019. [arXiv:1809.02573](https://arxiv.org/abs/1809.02573)

This is an independent re-implementation, not the code of the authors.

## The problem

On a superconducting chip, a CNOT can only run on two physical qubits that share a link. A circuit usually has CNOTs between qubits that are far apart. SABRE inserts SWAP gates to bring them together, and tries to use as few SWAPs as possible, because each SWAP costs 3 extra CNOTs.

## The key improvement

**The circuit finds its own start mapping.** SABRE starts from a random mapping and routes the circuit forward, backward, and forward again. The mapping at the end of the backward pass fits the first gates of the circuit well, so it is a good start for the last pass.

- **Where it helps:** on the 12 smaller circuits (*small*, *sim*, *qft*), the added gates fall from 888 after the first pass to 546 after all three passes (39% less).
- **Where it does not help:** on the 14 *large* circuits, there is no gain in our test (64,527 and 67,710 added gates). A likely reason: a long circuit moves its qubits so often that the start is soon forgotten.

## SABRE step by step

![SABRE on IBM QX2](images/sabre_qx2.gif)

A circuit with 8 CNOTs is routed on the 5-qubit chip IBM QX2. In the routed circuit, the color of a wire shows which logical qubit is on that physical qubit, so the colors change place at every SWAP.

The animation shows one forward pass of Algorithm 1, starting from the simple mapping $q_i \to Q_i$. Every link is used in both directions, as in the paper. (On the real QX2, each link allows only one CNOT direction, and a reversed CNOT needs extra H gates.)

## Algorithm 1

One pass over the circuit (function `route`), written with the names used in the code:

```text
Input : front layer F, mapping π, distance matrix D, circuit DAG, chip graph G
Output: circuit with inserted SWAPs, final mapping π

while F is not empty:
    ready = gates in F whose two qubits are neighbours on the chip

    if ready is not empty:
        for each gate in ready:
            run the gate and remove it from F
            add its successors to F if they wait for no other gate
        continue

    else:                                          # every gate in F is blocked
        candidates = SWAPs on links that touch a qubit of F
        for each SWAP in candidates:
            π_temp      = π after this SWAP
            score[SWAP] = H(F, E, π_temp, D, SWAP)
        do the SWAP with the lowest score, and update π
```

**Score of a SWAP** (Eq. 2 of the paper, lower is better):

$$
H = \max(\mathrm{decay}[p], \mathrm{decay}[q]) \left( \frac{1}{|F|} \sum_{(a,b) \in F} D[\pi_{temp}(a)][\pi_{temp}(b)] + \frac{W}{|E|} \sum_{(a,b) \in E} D[\pi_{temp}(a)][\pi_{temp}(b)] \right)
$$

| Symbol | Meaning |
|---|---|
| $F$ | front layer: gates that wait for no other gate |
| $E$ | extended set: the next gates after $F$ (at most 20) |
| $\pi$ | mapping, logical qubit → physical qubit |
| $D$ | distance matrix of the chip |
| $W = 0.5$ | weight of the later gates |
| decay | starts at 1 and grows by 0.001 for qubits that were just swapped, so that SWAPs can run in parallel. Reset after 5 SWAPs or after a CNOT |

**Initial mapping.** Start from a random mapping and route the circuit forward, backward, and forward again. The final mapping of each pass is the start of the next one. Only the last pass gives the result. This is repeated 5 times, and the best result is kept.

## Results

The 26 benchmark circuits of Table II in the paper. All output circuits are checked: every gate is there, in a correct order, and on a link of the chip.

<img src="images/results_table2.png" width="720" alt="Results of SABRE on 26 benchmark circuits">

| Column | Meaning |
|---|---|
| type | group of circuits: *small*, *sim* (Ising model simulation), *qft* (quantum Fourier transform), *large* |
| name | name of the benchmark circuit |
| $n$ | number of logical qubits |
| $g_{ori}$ | number of gates in the **ori**ginal circuit |
| $g_{la}$ | number of added gates after the first pass only, with the **l**ook-**a**head score |
| $g_{op}$ | number of added gates after all three passes, with the **op**timized initial mapping |
| $t_1$ | runtime of the first pass, in seconds |
| $t_{op}$ | runtime of all three passes, in seconds |

Added gates = 3 × number of SWAPs. Both $g_{la}$ and $g_{op}$ are the best of 5 attempts. A runtime of 0 means less than 0.001 s.

**Hardware**

| | |
|---|---|
| Quantum chip (model) | IBM Q20 Tokyo: 20 qubits, 43 links |
| Computer | MacBook Air with Apple M4, Python 3.10 in a Linux virtual machine |

**Compared with the paper.** In total, SABRE adds 68,256 gates here ($g_{op}$) and 68,607 in the paper. Single circuits can differ, because the start is random. The numbers of the paper are in `results_table2.csv`.

**Notes on the benchmarks.** `qft_13` and `qft_20` were not in the public benchmark set, so they were rebuilt with the same number of gates. For `sym6_145` and `sym9_193`, $n$ is taken from the circuit file and differs from the paper (14 and 10).

## How to run

```bash
cd sabre
python sabre.py               # small demo
python evaluate.py            # all 26 circuits, less than 1 minute
python evaluate.py qft_10     # only one circuit
python animate.py             # makes the animation (needs matplotlib and pillow)
```

`sabre.py` and `evaluate.py` need only the Python standard library.

| File | Content |
|---|---|
| `sabre.py` | the algorithm |
| `evaluate.py` | the benchmark test, writes `results_table2.csv` |
| `animate.py` | the animation above |
| `benchmarks/` | the 26 circuits (OpenQASM) |

## Citation

```bibtex
@inproceedings{li2019tackling,
  author    = {Li, Gushu and Ding, Yufei and Xie, Yuan},
  title     = {Tackling the Qubit Mapping Problem for {NISQ}-Era Quantum Devices},
  booktitle = {Proceedings of the Twenty-Fourth International Conference on Architectural
               Support for Programming Languages and Operating Systems (ASPLOS)},
  pages     = {1001--1014},
  year      = {2019},
  doi       = {10.1145/3297858.3304023}
}
```

The benchmark circuits come from [iic-jku/ibm_qx_mapping](https://github.com/iic-jku/ibm_qx_mapping) (MIT license, see `benchmarks/LICENSE`).
