"""
==============================================================================
Animation: how HA chooses between a SWAP and a Bridge
==============================================================================

Routes the circuit of Figure 5 in the HA paper on the 5-qubit chip ibmq_valencia
with route_ha() from ha.py, and draws every step. Result: images/ha_valencia.gif

    python animate.py          (needs matplotlib and pillow)

To try another circuit or chip, change CIRCUIT, LINKS and PLACE below.
==============================================================================
"""
import io

import matplotlib.pyplot as plt
from PIL import Image

from ha import H_ha, apply_swap, build_dag, distance_matrix, effect, find_E, route_ha

# --- The example ---
N = 5                                                         # physical qubits
LINKS = [(0, 1), (1, 2), (1, 3), (3, 4)]                      # ibmq_valencia
PLACE = [(0, 2.1), (1.5, 2.1), (3, 2.1), (1.5, 1.05), (1.5, 0)]      # where to draw each qubit
CIRCUIT = [(1, 2), (3, 4), (0, 3), (0, 1), (1, 2)]            # g1 ... g5
START = [0, 1, 2, 3, 4]                                       # logical a on physical a

# --- Colors ---
QUBIT = ["#3B6FB6", "#8E5BB5", "#1F9A8A", "#C2456B", "#A97B00"]    # one per logical qubit
READY, RUN, SWAP, BRIDGE = "#F28C28", "#2E9E4F", "#D62828", "#1565C0"
DARK, GRAY, LIGHT = "#222222", "#9A9A9A", "#D8D8D8"

frames = []                                                   # list of (image, milliseconds)


def draw_gate(ax, x, a, b, color):
    """One CNOT in column x: control (dot) on wire a, target (circle with +) on wire b."""
    ax.plot([x, x], [a, b], color=color, lw=2.2, zorder=3)
    ax.plot(x, a, "o", color=color, ms=8, zorder=4)
    ax.plot(x, b, "o", mfc="white", mec=color, mew=2.2, ms=15, zorder=4)
    ax.plot(x, b, "+", color=color, mew=2.2, ms=14, zorder=5)


def draw_original(ax, done, F, running):
    """The original circuit. done, F, running = lists of gate numbers."""
    ax.set_title("Original circuit (logical qubits)", loc="left", fontsize=13, weight="bold")
    for a in range(len(START)):
        ax.plot([0.3, len(CIRCUIT) + 0.7], [a, a], color=QUBIT[a], lw=1.8, zorder=1)
        ax.text(0.1, a, f"$q_{a}$", color=QUBIT[a], fontsize=15, ha="right", va="center")
    for g in range(len(CIRCUIT)):
        a, b = CIRCUIT[g]
        color = DARK
        if g in done:
            color = LIGHT
        if g in F:
            color = READY
        if g in running:
            color = RUN
        draw_gate(ax, g + 1, a, b, color)
        ax.text(g + 1, -0.75, f"$g_{g + 1}$", ha="center", fontsize=12, color=color)
    ax.set_xlim(-0.4, len(CIRCUIT) + 0.8)
    ax.set_ylim(len(START) - 0.4, -1.2)


def draw_routed(ax, output, total):
    """The new circuit so far. Each wire has the color of the logical qubit on it."""
    ax.set_title("Routed circuit (physical qubits)", loc="left", fontsize=13, weight="bold")
    pi = START
    for p in range(N):
        ax.text(0.1, p, f"$Q_{p}$", fontsize=15, ha="right", va="center", color=DARK)
    for x in range(total + 1):
        # The piece of wire between column x and column x + 1
        for a in range(len(pi)):
            left = 0.3 if x == 0 else x
            right = x + 1 if x < total else x + 0.7
            ax.plot([left, right], [pi[a], pi[a]], color=QUBIT[a], lw=1.8, zorder=1,
                    solid_capstyle="butt", alpha=1 if x <= len(output) else 0.25)
        if x < len(output):
            kind, p, q = output[x]
            if kind == "cx":
                draw_gate(ax, x + 1, p, q, DARK)
            elif kind == "part of bridge":
                draw_gate(ax, x + 1, p, q, BRIDGE)
            else:
                ax.plot([x + 1, x + 1], [p, q], color=SWAP, lw=2.2, zorder=3)
                ax.plot([x + 1, x + 1], [p, q], "x", color=SWAP, ms=11, mew=3, zorder=4)
                ax.text(x + 1, -0.6, "SWAP", ha="center", fontsize=10, color=SWAP, weight="bold")
                pi = apply_swap(pi, (p, q))
    # Name above the CNOTs of the Bridge
    columns = [x + 1 for x in range(len(output)) if output[x][0] == "part of bridge"]
    if columns:
        ax.text(sum(columns) / len(columns), -0.6, "Bridge", ha="center", fontsize=11,
                color=BRIDGE, weight="bold")
    ax.set_xlim(-0.4, total + 0.8)
    ax.set_ylim(N - 0.4, -1.2)


def draw_chip(ax, pi, F, running, swap, move, link):
    """
    The chip. move = 0 ... 1: how far the two qubits of `swap` have moved.
    link = the link that is used by the Bridge now, or None.
    """
    ax.set_title("ibmq_valencia: which logical qubit is where", loc="left", fontsize=13, weight="bold")
    for p, q in LINKS:
        (x1, y1), (x2, y2) = PLACE[p], PLACE[q]
        color, width = LIGHT, 5
        if (p, q) == swap:
            color, width = SWAP, 8
        if link in ((p, q), (q, p)):
            color, width = BRIDGE, 8
        for g in running:
            if {pi[CIRCUIT[g][0]], pi[CIRCUIT[g][1]]} == {p, q}:
                color, width = RUN, 8
        ax.plot([x1, x2], [y1, y2], color=color, lw=width, zorder=1, solid_capstyle="round")
    for p in range(N):
        x, y = PLACE[p]
        ax.plot(x, y, "o", mfc="white", mec=GRAY, mew=1.5, ms=42, zorder=2)
        if p in (0, 1, 2):                                    # name above or on the right
            ax.text(x, y + 0.6, f"$Q_{p}$", fontsize=14, ha="center", va="center", color=DARK)
        else:
            ax.text(x + 0.56, y, f"$Q_{p}$", fontsize=14, ha="center", va="center", color=DARK)

    where = []                                                # where[a] = drawing position of a
    for a in range(len(pi)):
        x, y = PLACE[pi[a]]
        if swap and pi[a] in swap:                            # this qubit is moving
            other = swap[1] if pi[a] == swap[0] else swap[0]
            x += move * (PLACE[other][0] - x)
            y += move * (PLACE[other][1] - y)
        where.append((x, y))
        ax.plot(x, y, "o", color=QUBIT[a], ms=32, zorder=4)
        ax.text(x, y, f"$q_{a}$", color="white", fontsize=15, ha="center", va="center", zorder=5)

    # Dashed arc between the two qubits of every blocked gate
    for g in F:
        a, b = CIRCUIT[g]
        pair = (pi[a], pi[b])
        blocked = pair not in LINKS and pair[::-1] not in LINKS
        if blocked and not swap and not link:
            ax.annotate("", where[a], where[b], zorder=3, arrowprops=dict(
                arrowstyle="-", linestyle="--", color=READY, lw=2.5,
                connectionstyle="arc3,rad=0.35", shrinkA=16, shrinkB=16))
    ax.set_xlim(-0.85, 3.85)
    ax.set_ylim(-0.5, 2.95)


def draw_scores(ax, table, best, note):
    """table = list of (swap, front, later, H). best = the chosen SWAP or None.
    note = text below the table."""
    ax.set_xlim(0, 1)
    ax.set_ylim(8, -0.6)
    if not table:
        return
    ax.set_title("Scores of the candidate SWAPs", loc="left", fontsize=13, weight="bold")
    for x, name in zip([0.18, 0.44, 0.64, 0.86], ["SWAP", "front", "later", "H"]):
        ax.text(x, 0, name, ha="center", va="center", fontsize=12, color=GRAY)
    for row in range(len(table)):
        swap, front, later, h = table[row]
        color, weight = DARK, "normal"
        if swap == best:
            ax.axhspan(row + 0.55, row + 1.45, color=SWAP, alpha=0.13, lw=0)
            color, weight = SWAP, "bold"
        texts = [f"$Q_{swap[0]}$ – $Q_{swap[1]}$", f"{front:.2f}", f"{later:.2f}", f"{h:.2f}"]
        for x, s in zip([0.18, 0.44, 0.64, 0.86], texts):
            ax.text(x, row + 1, s, ha="center", va="center", fontsize=12, color=color, weight=weight)
    ax.text(0, 4.5, "H = front + 0.5 · later", fontsize=11, color=GRAY)
    ax.text(0, 6.6, note, fontsize=12.5, color=BRIDGE, weight="bold", linespacing=1.35, va="center")


def add_frame(ms, title, pi, done, F, output, total, running=(), swap=None, move=0,
              table=None, best=None, link=None, note=""):
    """Draw one picture and keep it for ms milliseconds."""
    fig = plt.figure(figsize=(11, 6.8))
    # Name of the method, in every picture
    fig.text(0.04, 0.945, "HA", fontsize=17, weight="bold", va="center", color="white",
             bbox=dict(boxstyle="round,pad=0.35", facecolor="#0B7A75", edgecolor="none"))
    fig.text(0.095, 0.945, title, fontsize=16, weight="bold", va="center", color=DARK)
    boxes = [(0.03, 0.50, 0.53, 0.35), (0.03, 0.04, 0.53, 0.35),
             (0.61, 0.47, 0.37, 0.38), (0.61, 0.04, 0.37, 0.35)]    # left, bottom, width, height
    ax = [fig.add_axes(box) for box in boxes]
    for one in ax:
        one.axis("off")
    draw_original(ax[0], done, F, running)
    draw_routed(ax[1], output, total)
    draw_chip(ax[2], pi, F, running, swap, move, link)
    draw_scores(ax[3], table, best, note)
    for i, (color, name) in enumerate([(READY, "front layer F"), (RUN, "runs now"), (LIGHT, "done")]):
        fig.text(0.31 + 0.1 * i, 0.462, "● " + name, color=color if color != LIGHT else GRAY, fontsize=10.5)
    fig.text(0.70, 0.462, "- - -  gate in F, but blocked", color=READY, fontsize=10.5)

    file = io.BytesIO()
    fig.savefig(file, dpi=110, facecolor="white")
    plt.close(fig)
    frames.append((Image.open(file).convert("RGB"), ms))


def make_frames():
    """Replay the result of route_ha() and draw every step."""
    D = distance_matrix(N, LINKS)                             # α = (1, 0, 0)
    result, final = route_ha(CIRCUIT, LINKS, D, START)
    # Number of gates in the routed picture: a Bridge is drawn as 4 CNOTs
    total = sum(4 if gate[0] == "bridge" else 1 for gate in result)

    succ, pred_count = build_dag(CIRCUIT)
    F = [g for g in range(len(CIRCUIT)) if pred_count[g] == 0]
    pi, done, output = START, [], []
    add_frame(3000, "Start: logical qubit $q_i$ sits on physical qubit $Q_i$", pi, done, F, output, total)

    def finish(g):
        """Gate g has run: remove it from F and tell the waiting gates."""
        done.append(g)
        F.remove(g)
        for s in succ[g]:
            pred_count[s] -= 1
            if pred_count[s] == 0:
                F.append(s)

    def gate_on(p, q):
        """Which gate of F is on the physical qubits p and q?"""
        for g in F:
            if (pi[CIRCUIT[g][0]], pi[CIRCUIT[g][1]]) == (p, q):
                return g

    for gate in result:
        if gate[0] == "cx":
            _, p, q = gate
            now = gate_on(p, q)
            add_frame(1500, f"$g_{now + 1}$: its qubits are neighbours, so it runs", pi, done, F,
                      output + [gate], total, running=[now])
            output.append(gate)
            finish(now)
            continue

        # --- All gates in F are blocked: score the SWAPs, as in route_ha() ---
        names = " and ".join(f"$g_{g + 1}$" for g in sorted(F))
        add_frame(2500, f"{names} is blocked: its qubits are not neighbours", pi, done, F, output, total)
        E = find_E(F, succ, pred_count, 20)
        used = {pi[a] for g in F for a in CIRCUIT[g]}
        table = []
        for s in LINKS:
            if s[0] in used or s[1] in used:
                after = apply_swap(pi, s)
                front = H_ha(F, [], CIRCUIT, after, D)
                h = H_ha(F, E, CIRCUIT, after, D)
                table.append((s, front, (h - front) / 0.5, h))
        add_frame(3000, "As in SABRE: score every SWAP that touches a blocked qubit",
                  pi, done, F, output, total, table=table)
        best = min(table, key=lambda row: row[3])[0]
        add_frame(2500, f"SWAP $Q_{best[0]}$ – $Q_{best[1]}$ has the lowest score H. But do not do it yet!",
                  pi, done, F, output, total, table=table, best=best)

        # --- New in HA: what does this SWAP do to the later gates? ---
        after = apply_swap(pi, best)
        change = effect(E, CIRCUIT, pi, after, D)
        title = "New in HA: what would this SWAP do to the later gates?"
        for i in range(1, 9):
            add_frame(80, title, pi, done, F, output, total, swap=best, move=i / 8, table=table, best=best)
        now_far = sum(D[pi[CIRCUIT[g][0]]][pi[CIRCUIT[g][1]]] for g in E)
        then_far = sum(D[after[CIRCUIT[g][0]]][after[CIRCUIT[g][1]]] for g in E)
        note = (f"total distance of the later gates:\nnow {now_far}, after the SWAP {then_far}\n"
                f"effect = {now_far} − {then_far} = {change}".replace("-", "−"))
        add_frame(4500, title, pi, done, F, output, total, swap=best, move=1, table=table,
                  best=best, note=note)

        if gate[0] == "swap":
            pi = after
            output.append(gate)
            add_frame(2000, "Effect ≥ 0: do the SWAP", pi, done, F, output, total)
        else:
            _, p, m, q = gate
            now = gate_on(p, q)
            add_frame(2500, f"Effect < 0: use a Bridge through $Q_{m}$. Nobody moves",
                      pi, done, F, output, total, table=table, best=best, note=note)
            for a, b in [(m, q), (p, m), (m, q), (p, m)]:
                output.append(("part of bridge", a, b))
                add_frame(1100, f"The Bridge runs $g_{now + 1}$ with 4 CNOTs through $Q_{m}$",
                          pi, done, F, output, total, link=(a, b))
            finish(now)

    assert pi == final and not F
    added = sum(3 for gate in result if gate[0] != "cx")
    add_frame(5500, f"Done: {added} added gates. With SWAPs only, it would be 6",
              pi, done, F, output, total)


if __name__ == "__main__":
    make_frames()
    # Take the 128 colors from all frames together, so that nothing flickers.
    width, height = frames[0][0].size
    strip = Image.new("RGB", (width, height * len(frames)))
    for i in range(len(frames)):
        strip.paste(frames[i][0], (0, height * i))
    palette = strip.quantize(128)
    images = [image.quantize(palette=palette, dither=Image.Dither.NONE) for image, _ in frames]
    images[0].save("images/ha_valencia.gif", save_all=True, append_images=images[1:],
                   duration=[ms for _, ms in frames], loop=0)
    print("saved: images/ha_valencia.gif,", len(images), "frames")
