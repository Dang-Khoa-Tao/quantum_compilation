The 26 benchmark circuits of the SABRE paper (Table II).

24 files are copied from https://github.com/iic-jku/ibm_qx_mapping (folder examples).
They have exactly the gate counts (g_ori) of Table II. License: see LICENSE (MIT).

qft_13 and qft_20 are not in that repository. They were rebuilt here:
one h per qubit and 5 gates (rz, cx, rz, cx, rz) per pair of qubits.
This gives the gate counts of Table II (403 and 970), but the order of the gates
in the paper's own files may be different.

sym9_193 and 9symml_195 are the same circuit under two names.
