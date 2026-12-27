# Quantum compilation

Simple Python implementations of quantum compilation algorithms, written to study and compare them.

| Folder | Method | Task |
|---|---|---|
| [`sabre`](sabre) | SABRE (Li, Ding, and Xie, ASPLOS 2019) | qubit mapping and routing |
| [`ha`](ha) | HA (Niu, Suau, Staffelbach, and Todri-Sanial, 2020), compared with SABRE | hardware-aware routing with SWAPs and Bridges |

**SABRE** on IBM QX2

![SABRE on IBM QX2](sabre/images/sabre_qx2.gif)

**HA** on ibmq_valencia

![HA on ibmq_valencia](ha/images/ha_valencia.gif)
