# HA: Hardware-Aware heuristic for qubit routing

A simple Python implementation of **HA**, written from scratch to follow the paper, and a comparison with [SABRE](../sabre):

> S. Niu, A. Suau, G. Staffelbach, and A. Todri-Sanial, "A Hardware-Aware Heuristic for the Qubit Mapping Problem in the NISQ Era," 2020. [arXiv:2010.03397](https://arxiv.org/abs/2010.03397)

This is an independent re-implementation, not the code of the authors.

## What HA changes in SABRE

| | SABRE | HA |
|---|---|---|
| Distance matrix $D$ | number of links | $\alpha_1 S + \alpha_2 \mathcal{E} + \alpha_3 T$ |
| Blocked gate | SWAP | SWAP **or Bridge** |
| Decay in the score | yes | no |

- $S$ counts the links, $\mathcal{E}$ adds the errors of the SWAPs on the way, and $T$ adds their times. The weights $\alpha$ say how important each table is.
- A **Bridge** runs a CNOT between two qubits that are 2 links apart, with 4 CNOTs through the qubit in the middle. No qubit moves.
- A SWAP and a Bridge both add 3 CNOTs.

## HA step by step

![HA on ibmq_valencia](images/ha_valencia.gif)

The example is Figure 5 of the paper, on the 5-qubit chip ibmq_valencia. The best SWAP would help $g_3$, but it would block $g_5$. So HA uses a Bridge. This adds 3 gates instead of 6.

## Algorithm 1

What HA does when every gate in the front layer $F$ is blocked, written with the names used in the code. The rest of the loop is the same as in [SABRE](../sabre#algorithm-1).

```text
Input : front layer F, extended set E, mapping π, distance matrix D, chip graph G

candidates = SWAPs on links that touch a qubit of F
for each SWAP in candidates:
    π_temp       = π after this SWAP
    score[SWAP]  = average distance in F + W · average distance in E     (with π_temp)
    effect[SWAP] = total distance in E with π  -  total distance in E with π_temp

best = the SWAP with the lowest score
g    = a gate of F that can run after this SWAP

if g exists and effect[best] < 0:       # the SWAP is bad for the later gates
    run g with a Bridge                  # π stays the same
else:
    do the SWAP and update π
```

## Results 1: added gates on the benchmark of the paper

The same 26 circuits, the same chip (IBM Q20 Tokyo, 20 qubits), and the same rules as for [SABRE](../sabre#results): best of 5 attempts, three passes. $\alpha = (1, 0, 0)$, as in Table 4 of the paper, so no error or time data are used here.

<img src="images/results_ha.png" width="760" alt="SABRE and HA on 26 benchmark circuits">

| Column | Meaning |
|---|---|
| $n$ | number of logical qubits |
| $g_{ori}$ | number of gates in the **ori**ginal circuit |
| $g$ | number of added gates: 3 for a SWAP, 3 for a Bridge. Bold = better |
| $t$ | runtime of all three passes, in seconds. 0 means less than 0.001 s |
| bridges | how many Bridges HA uses |
| $\Delta g$ | change of the added gates, HA against SABRE. Negative = HA is better |

- **Large circuits:** HA adds 45,369 gates in total and SABRE 67,710, which is **33% less**. HA is better on all 14.
- **Compared with the paper:** on the 12 large circuits in its Table 4, HA adds 34,455 gates here and 32,970 in the paper.
- **Small circuits:** the result of 5 attempts depends on luck here. On average over many attempts, HA is slightly better than SABRE on all five.

Runtimes: MacBook Air with Apple M4, Python 3.10 in a Linux virtual machine.

## Results 2: total error on real chip data

Fewer gates is not the whole story, so this comparison also looks at time and noise. 20 benchmark circuits on three IBM chips. The bars show the average change against SABRE over many random starts. **Below zero = HA is better.**

![SABRE against HA](images/results_compare.png)

| Method | $\alpha$ | Distance matrix |
|---|---|---|
| HA links | (1, 0, 0) | links only |
| HA error | (0.5, 0.5, 0) | links + error |
| HA time | (0.5, 0, 0.5) | links + time |
| HA all | (1/3, 1/3, 1/3) | links + error + time |

| Name in the figure | Meaning |
|---|---|
| Added gates | 3 × (number of SWAPs + number of Bridges) |
| Circuit time | time of the final circuit |
| Total error | sum of all gate errors and waiting errors (T1, T2). $e^{-\text{total error}}$ is the predicted fidelity |
| small, large | circuits built mostly from Toffoli gates |
| sim, QFT | Ising model simulation, quantum Fourier transform |

Circuit time and total error are measured after neighbouring gates were cancelled, as a compiler does.

**Simulated fidelity of the 5 small circuits** (average of one run, 1 = perfect):

| SABRE | HA links | HA error | HA time | HA all |
|---|---|---|---|---|
| 0.830 | 0.848 | 0.868 | 0.866 | **0.871** |

**Hardware**

| | |
|---|---|
| Quantum chips (models) | 4×4 parts of IBM Phoenix, Berlin, and Nighthawk. Link errors, gate times, T1 and T2 come from the calibration snapshots in `qiskit-ibm-runtime` 0.53.0 |
| Simulation | Qiskit 2.6.3, Qiskit Aer 0.18.4. Nothing ran on real quantum hardware |

## Why fewer added gates give a smaller gain in error

Average over the 9 large circuits and the three chips:

| | SABRE | HA links | Change |
|---|---|---|---|
| Original CNOTs | 1,806 | 1,806 | |
| + added gates | 3,120 | 2,170 | **−30%** |
| − cancelled gates | 576 | 197 | |
| = final circuit | 4,350 | 3,780 | **−13%** |
| Total error | | | **−9%** |

One reason is that SWAPs cancel more often with their neighbours than Bridges:

<img src="images/swap_cancellation.png" width="640" alt="A SWAP after a CNOT on the same pair costs only one extra CNOT">

If a SWAP comes right after a CNOT on the same pair of qubits, two CNOTs cancel, so the SWAP costs only **1** extra CNOT, not 3. A Bridge starts on another pair, so in this case nothing cancels. (A Bridge can cancel too, for example with $g_4$ in the animation, but this happens less often.)

That the cost of a SWAP is not always 3 was shown by **NASSC**, a routing method that uses this effect in its score:

> J. Liu, P. Li, and H. Zhou, "Not All SWAPs Have the Same Cost: A Case for Optimization-Aware Qubit Routing," 2022. [arXiv:2205.10596](https://arxiv.org/abs/2205.10596)

## Conclusion

1. **HA is better than SABRE for Toffoli circuits, small and large.** HA error has a lower total error in 40 of 42 cases (14 circuits × 3 chips).
2. **HA is worse for QFT and Ising circuits.** HA error wins in only 2 of 18 cases. There, a qubit should move on to new partners, and a Bridge does not move it.
3. **The type of circuit matters more than its size.** In Toffoli circuits, the CNOTs go around a triangle of three qubits, so a SWAP that helps one gate often hurts the next one.
4. **The Bridge saves gates, and the error and time tables choose better links.** They work best together: on small circuits, the total error falls by 13% with links only, and by 25% with the error table.
5. **The number of added gates exaggerates the gain**, because it ignores the original gates, the cancelled gates, and the quality of the links.
6. **There is no clear winner between the error table, the time table, or all three.**

**Limits.** Crosstalk and readout error are not included. Only the small circuits were simulated. For the others, the total error is a prediction. On the small circuits, prediction and simulation agree well (correlation 0.99).

## How to run

```bash
pip install matplotlib pillow qiskit qiskit-aer
cd ha
python ha.py               # small demo: Figure 5 of the paper
python animate.py          # makes the animation
python evaluate.py         # results 1, less than 1 minute
python compare_all.py      # results 2, about 15 minutes
```

`ha.py` and `evaluate.py` need only the Python standard library and the folder `../sabre`.

| File | Content |
|---|---|
| `ha.py` | the algorithm |
| `animate.py` | the animation above |
| `evaluate.py` | results 1, writes `results_ha.csv` |
| `compare_all.py` | results 2, writes `results_compare.csv` |
| `fidelity.py` | the noise model and the simulation |
| `chips.json` | the data of the three chips |

**Notes**
- The paper does not say how the matrices are normalised. Here, each one is divided by the square root of the sum of its squared entries.
- The second method of the paper for the initial mapping (HSA) is not included. Both methods here use the forward–backward–forward passes of SABRE.
- In the public files `qft_10` and `qft_16`, the `rz` gates are on the wrong qubit, so all CNOTs cancel. Results 2 use corrected circuits. The number of added gates in results 1 is not affected.

## Citation

```bibtex
@misc{niu2020hardware,
  author = {Niu, Siyuan and Suau, Adrien and Staffelbach, Gabriel and Todri-Sanial, Aida},
  title  = {A Hardware-Aware Heuristic for the Qubit Mapping Problem in the {NISQ} Era},
  year   = {2020},
  note   = {arXiv:2010.03397}
}

@misc{liu2022not,
  author = {Liu, Ji and Li, Peiyi and Zhou, Huiyang},
  title  = {Not All {SWAPs} Have the Same Cost: A Case for Optimization-Aware Qubit Routing},
  year   = {2022},
  note   = {arXiv:2205.10596}
}
```
