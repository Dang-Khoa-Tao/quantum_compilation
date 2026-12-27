"""
==============================================================================
Animation: from the original circuit to the routed circuit, step by step
==============================================================================

Routes a small circuit on the 5-qubit chip IBM QX2 with route() from sabre.py,
and draws every step of Algorithm 1. Result: images/sabre_qx2.gif

    python animate.py          (needs matplotlib and pillow)

To try another circuit or chip, change CIRCUIT, LINKS and PLACE below.
==============================================================================
"""
import io

import matplotlib.pyplot as plt
from PIL import Image

from sabre import H, apply_swap, build_dag, distance_matrix, find_E, route

# --- The example ---
N = 5                                                         # physical qubits
LINKS = [(0, 1), (0, 2), (1, 2), (2, 3), (2, 4), (3, 4)]      # IBM QX2
PLACE = [(0, 2), (0, 0), (1.5, 1), (3, 0), (3, 2)]            # where to draw each qubit
CIRCUIT = [(0, 1), (1, 2), (3, 2), (4, 1), (2, 4), (0, 3), (0, 4), (4, 1)]
START = [0, 1, 2, 3, 4]                                       # logical a on physical a

# --- Colors ---
QUBIT = ["#3B6FB6", "#8E5BB5", "#1F9A8A", "#C2456B", "#A97B00"]    # one per logical qubit
READY, RUN, SWAP = "#F28C28", "#2E9E4F", "#D62828"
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
            else:
                ax.plot([x + 1, x + 1], [p, q], color=SWAP, lw=2.2, zorder=3)
                ax.plot([x + 1, x + 1], [p, q], "x", color=SWAP, ms=11, mew=3, zorder=4)
                ax.text(x + 1, -0.6, "SWAP", ha="center", fontsize=10, color=SWAP, weight="bold")
                pi = apply_swap(pi, (p, q))
    ax.set_xlim(-0.4, total + 0.8)
    ax.set_ylim(N - 0.4, -1.2)


def draw_chip(ax, pi, F, running, swap, move):
    """The chip. move = 0 ... 1: how far the two qubits of `swap` have moved."""
    ax.set_title("IBM QX2: which logical qubit is where", loc="left", fontsize=13, weight="bold")
    for p, q in LINKS:
        (x1, y1), (x2, y2) = PLACE[p], PLACE[q]
        color, width = LIGHT, 5
        if (p, q) == swap:
            color, width = SWAP, 8
        for g in running:
            if {pi[CIRCUIT[g][0]], pi[CIRCUIT[g][1]]} == {p, q}:
                color, width = RUN, 8
        ax.plot([x1, x2], [y1, y2], color=color, lw=width, zorder=1, solid_capstyle="round")
    for p in range(N):
        x, y = PLACE[p]
        ax.plot(x, y, "o", mfc="white", mec=GRAY, mew=1.5, ms=42, zorder=2)
        side = -0.56 if x < 1 else 0.56                       # name left or right of the qubit
        if x == 1.5:
            ax.text(x, y + 0.62, f"$Q_{p}$", fontsize=14, ha="center", va="center", color=DARK)
        else:
            ax.text(x + side, y, f"$Q_{p}$", fontsize=14, ha="center", va="center", color=DARK)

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
        if blocked and not swap:
            bend = 0.35 if where[a][1] == where[b][1] == 2 else -0.35
            ax.annotate("", where[a], where[b], zorder=3, arrowprops=dict(
                arrowstyle="-", linestyle="--", color=READY, lw=2.5,
                connectionstyle=f"arc3,rad={bend}", shrinkA=16, shrinkB=16))
    ax.set_xlim(-0.85, 3.85)
    ax.set_ylim(-0.6, 2.75)


def draw_scores(ax, table, best):
    """table = list of (swap, front, later, H). best = the chosen SWAP or None."""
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
    ax.text(0, 7.5, "H = front + 0.5 · later   (all decay values are 1 here)", fontsize=11, color=GRAY)


def add_frame(ms, title, pi, done, F, output, total, running=(), swap=None, move=0,
              table=None, best=None):
    """Draw one picture and keep it for ms milliseconds."""
    fig = plt.figure(figsize=(11, 6.8))
    # Name of the method, in every picture
    fig.text(0.04, 0.945, "SABRE", fontsize=17, weight="bold", va="center", color="white",
             bbox=dict(boxstyle="round,pad=0.35", facecolor="#5A3E85", edgecolor="none"))
    fig.text(0.145, 0.945, title, fontsize=16, weight="bold", va="center", color=DARK)
    boxes = [(0.03, 0.50, 0.53, 0.35), (0.03, 0.04, 0.53, 0.35),
             (0.61, 0.47, 0.37, 0.38), (0.61, 0.04, 0.37, 0.35)]    # left, bottom, width, height
    ax = [fig.add_axes(box) for box in boxes]
    for one in ax:
        one.axis("off")
    draw_original(ax[0], done, F, running)
    draw_routed(ax[1], output, total)
    draw_chip(ax[2], pi, F, running, swap, move)
    draw_scores(ax[3], table, best)
    for i, (color, name) in enumerate([(READY, "front layer F"), (RUN, "runs now"), (LIGHT, "done")]):
        fig.text(0.31 + 0.1 * i, 0.462, "● " + name, color=color if color != LIGHT else GRAY, fontsize=10.5)
    fig.text(0.70, 0.462, "- - -  gate in F, but blocked", color=READY, fontsize=10.5)

    file = io.BytesIO()
    fig.savefig(file, dpi=110, facecolor="white")
    plt.close(fig)
    frames.append((Image.open(file).convert("RGB"), ms))


def make_frames():
    """Replay the result of route() and draw every step."""
    D = distance_matrix(N, LINKS)
    result, final = route(CIRCUIT, LINKS, D, START)
    total = len(result)

    succ, pred_count = build_dag(CIRCUIT)
    F = [g for g in range(len(CIRCUIT)) if pred_count[g] == 0]
    pi, done, output = START, [], []
    add_frame(3000, "Start: logical qubit $q_i$ sits on physical qubit $Q_i$", pi, done, F, output, total)

    for kind, p, q in result:
        if kind == "cx":
            # Which gate of F is this?
            for g in F:
                if (pi[CIRCUIT[g][0]], pi[CIRCUIT[g][1]]) == (p, q):
                    now = g
            title = f"$g_{now + 1}$: its qubits are neighbours, so it runs"
            add_frame(1700, title, pi, done, F, output + [(kind, p, q)], total, running=[now])
            output.append((kind, p, q))
            done.append(now)
            F.remove(now)
            for s in succ[now]:
                pred_count[s] -= 1
                if pred_count[s] == 0:
                    F.append(s)
        else:
            # All gates in F are blocked: score the SWAPs, as in route()
            names = " and ".join(f"$g_{g + 1}$" for g in sorted(F))
            verb = "are" if len(F) > 1 else "is"
            add_frame(2800, f"{names} {verb} blocked: the qubits are not neighbours",
                      pi, done, F, output, total)
            E = find_E(F, succ, pred_count, 20)
            used = {pi[a] for g in F for a in CIRCUIT[g]}
            decay = [1.0] * N                                 # a CNOT ran just before
            table = []
            for s in LINKS:
                if s[0] in used or s[1] in used:
                    after = apply_swap(pi, s)
                    front = H(F, [], CIRCUIT, after, D, s, decay)
                    h = H(F, E, CIRCUIT, after, D, s, decay)
                    table.append((s, front, (h - front) / 0.5, h))
            assert min(table, key=lambda row: row[3])[0] == (p, q)       # same choice as route()

            add_frame(3500, "Score every SWAP that touches a blocked qubit",
                      pi, done, F, output, total, table=table)
            title = f"SWAP $Q_{p}$ – $Q_{q}$ has the lowest score H"
            add_frame(2500, title, pi, done, F, output, total, table=table, best=(p, q))
            for i in range(1, 11):                            # the two qubits change places
                add_frame(80, title, pi, done, F, output, total, swap=(p, q), move=i / 10,
                          table=table, best=(p, q))
            pi = apply_swap(pi, (p, q))
            output.append((kind, p, q))
            add_frame(1800, "The SWAP is added to the routed circuit, and the mapping changes",
                      pi, done, F, output, total)

    assert pi == final and not F
    swaps = total - len(CIRCUIT)
    add_frame(5000, f"Done: {len(CIRCUIT)} CNOTs + {swaps} SWAPs ({3 * swaps} added gates), all on links of the chip",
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
    images[0].save("images/sabre_qx2.gif", save_all=True, append_images=images[1:],
                   duration=[ms for _, ms in frames], loop=0)
    print("saved: images/sabre_qx2.gif,", len(images), "frames")
