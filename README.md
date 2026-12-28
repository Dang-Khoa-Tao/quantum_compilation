# Quantum compilation

Simple Python implementations of quantum compilation algorithms (qubit mapping and routing), written to study and compare them.

## The key improvement of each method

Each paper improves a different part of the routing. This is the most important idea of each one, in the order of the years:

| Method | Improved part | Key improvement | Code |
|---|---|---|---|
| **SABRE** [1] | start mapping | Route the circuit forward, backward, and forward again. The end of one pass is a good start for the next one. | [`sabre`](sabre) |
| **Itoko** [2] | which gate waits | Gates that commute do not wait for each other, so fewer SWAPs are needed. One score then chooses between a SWAP and a Bridge. | [`itoko`](itoko), compared with SABRE and HA |
| **Pozzi** [3] | score of a step | Learn the score with deep Q-learning: the reward now plus the value of everything that comes later. | planned |
| **HA** [4] | distance, and what to insert | The distance also knows the error and the time of each link. A Bridge replaces a SWAP that would hurt the later gates. | [`ha`](ha), compared with SABRE |
| **TOQM** [5] | time | Count time steps, not SWAPs. A SWAP costs no extra time if it runs while its qubits would wait anyway. | planned |
| **NASSC** [6] | real cost of a SWAP | A SWAP does not always cost 3 CNOTs, because some of them cancel with the gates next to it. The score counts this. | planned |
| **Pascoal** [7] | learned score with noise | Learn with PPO on the noise data of the chip. SWAP and Bridge are both possible actions, and a more reliable link gives a higher reward. | planned |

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
3. M. G. Pozzi, S. J. Herbert, A. Sengupta, and R. D. Mullins, "Using Reinforcement Learning to Perform Qubit Routing in Quantum Compilers," 2020. [arXiv:2007.15957](https://arxiv.org/abs/2007.15957)
4. S. Niu, A. Suau, G. Staffelbach, and A. Todri-Sanial, "A Hardware-Aware Heuristic for the Qubit Mapping Problem in the NISQ Era," 2020. [arXiv:2010.03397](https://arxiv.org/abs/2010.03397)
5. C. Zhang, A. B. Hayes, L. Qiu, Y. Jin, Y. Chen, and E. Z. Zhang, "Time-Optimal Qubit Mapping," ASPLOS 2021. [doi:10.1145/3445814.3446706](https://doi.org/10.1145/3445814.3446706)
6. J. Liu, P. Li, and H. Zhou, "Not All SWAPs Have the Same Cost: A Case for Optimization-Aware Qubit Routing," HPCA 2022. [arXiv:2205.10596](https://arxiv.org/abs/2205.10596)
7. G. Pascoal, J. P. Fernandes, and R. Abreu, "Deep Reinforcement Learning Strategies for Noise-Adaptive Qubit Routing," QSW 2024. [doi:10.1109/QSW62656.2024.00030](https://doi.org/10.1109/QSW62656.2024.00030)
