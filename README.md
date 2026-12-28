# Quantum compilation

Simple Python implementations of quantum compilation algorithms (qubit mapping and routing), written to study and compare them.

## The ideas we use from each paper

| Paper | Idea | What it does |
|---|---|---|
| **SABRE** [1]<br>[`sabre`](sabre) | Front layer | Run every gate that can run. Insert something only when all of the next gates are blocked. |
| | Few candidates | Try only the SWAPs that move a qubit of a blocked gate. This is much faster than trying all mappings. |
| | Lookahead | The score of a SWAP also counts the next 20 gates, not only the blocked ones. |
| | Forward, backward, forward | Route the circuit three times. The end mapping of one pass is the start mapping of the next one. |
| | Random restarts | Start from several random mappings and keep the best result. |
| **Itoko** [2]<br>[`itoko`](itoko) | Free order | Gates that commute do not wait for each other. More gates can run now, so fewer SWAPs are needed. |
| | Discount | A gate counts less the later it comes: 1, 0.5, 0.25, ... |
| | Bridge in the score | A Bridge runs a distant CNOT without moving a qubit. SWAP and Bridge are compared with one score. |
| **HA** [3]<br>[`ha`](ha) | Distance with noise | The distance between two qubits also counts the errors of the links between them, so the routing prefers good links. |
| | Bridge instead of a bad SWAP | Use a Bridge when the best SWAP would push the later gates apart. The same goal as in Itoko, with a simpler test. |

Each folder has the code, an animation, and the results. `itoko` and `ha` are also compared with SABRE on the same circuits.

## Animations

**SABRE** on IBM QX2

![SABRE on IBM QX2](sabre/images/sabre_qx2.gif)

**Itoko** on a 4-qubit chip

![Itoko on a 4-qubit chip](itoko/images/itoko_star.gif)

**HA** on ibmq_valencia

![HA on ibmq_valencia](ha/images/ha_valencia.gif)

## References

1. G. Li, Y. Ding, and Y. Xie, "Tackling the Qubit Mapping Problem for NISQ-Era Quantum Devices," ASPLOS 2019. [arXiv:1809.02573](https://arxiv.org/abs/1809.02573)
2. T. Itoko, R. Raymond, T. Imamichi, and A. Matsuo, "Optimization of Quantum Circuit Mapping using Gate Transformation and Commutation," 2019. [arXiv:1907.02686](https://arxiv.org/abs/1907.02686)
3. S. Niu, A. Suau, G. Staffelbach, and A. Todri-Sanial, "A Hardware-Aware Heuristic for the Qubit Mapping Problem in the NISQ Era," 2020. [arXiv:2010.03397](https://arxiv.org/abs/2010.03397)
