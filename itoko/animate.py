"""
==============================================================================
Animation: how Itoko uses commuting gates, SWAPs and Bridges
==============================================================================

Routes a small circuit on the 4-qubit chip of Figure 1b in the paper with
itoko() from itoko.py, and draws every step. Result: images/itoko_star.gif

    python animate.py          (needs matplotlib and pillow)

To try another circuit or chip, change CIRCUIT, LINKS and PLACE below. The drawing
only knows CNOTs, no one-qubit gates.
==============================================================================
"""
import io

import matplotlib.pyplot as plt
from PIL import Image

from itoko import (apply_swap, build_commuting_dag, cost, distance_matrix, find_steps,
                   gate_type, itoko)

# --- The example ---
N = 4                                                         # physical qubits
LINKS = [(0, 1), (1, 2), (1, 3)]                              # the chip of Figure 1b
PLACE = [(0, 1.9), (1.5, 1.9), (3, 1.9), (1.5, 0.35)]         # where to draw each qubit
CIRCUIT = [("cx", 0, 3), ("cx", 0, 1), ("cx", 1, 3), ("cx", 3, 2),
           ("cx", 2, 0), ("cx", 0, 3), ("cx", 3, 1)]          # g1 ... g7
START = [0, 1, 2, 3]                                          # logical a on physical a

# --- Colors ---
QUBIT = ["#3B6FB6", "#8E5BB5", "#1F9A8A", "#C2456B"]          # one per logical qubit
READY, RUN, SWAP, BRIDGE = "#F28C28", "#2E9E4F", "#D62828", "#1565C0"
DARK, GRAY, LIGHT = "#222222", "#9A9A9A", "#D8D8D8"

frames = []                                                   # list of (image, milliseconds)


def draw_gate(ax, x, a, b, color):
    """One CNOT in column x: control (dot) on wire a, target (circle with +) on wire b."""
    ax.plot([x, x], [a, b], color=color, lw=2.2, zorder=3)
    ax.plot(x, a, "o", color=color, ms=8, zorder=4)
    ax.plot(x, b, "o", mfc="white", mec=color, mew=2.2, ms=15, zorder=4)
    ax.plot(x, b, "+", color=color, mew=2.2, ms=14, zorder=5)


def draw_original(ax, done, K, running):
    """The original circuit. done, K, running = lists of gate numbers."""
    ax.set_title("Original circuit (logical qubits)", loc="left", fontsize=13, weight="bold")
    for a in range(len(START)):
        ax.plot([0.3, len(CIRCUIT) + 0.7], [a, a], color=QUBIT[a], lw=1.8, zorder=1)
        ax.text(0.1, a, f"$q_{a}$", color=QUBIT[a], fontsize=15, ha="right", va="center")
    for g in range(len(CIRCUIT)):
        _, a, b = CIRCUIT[g]
        color = DARK
        if g in done:
            color = LIGHT
        if g in K:
            color = READY
        if g in running:
            color = RUN
        draw_gate(ax, g + 1, a, b, color)
        ax.text(g + 1, -0.62, f"$g_{g + 1}$", ha="center", fontsize=12, color=color)
    ax.set_xlim(-0.4, len(CIRCUIT) + 0.8)
    ax.set_ylim(len(START) - 0.5, -1.0)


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
                ax.text(x + 1, -0.5, "SWAP", ha="center", fontsize=10, color=SWAP, weight="bold")
                pi = apply_swap(pi, (p, q))
    # Name above the CNOTs of the Bridge
    columns = [x + 1 for x in range(len(output)) if output[x][0] == "part of bridge"]
    if columns:
        ax.text(sum(columns) / len(columns), -0.5, "Bridge", ha="center", fontsize=11,
                color=BRIDGE, weight="bold")
    ax.set_xlim(-0.4, total + 0.8)
    ax.set_ylim(N - 0.5, -1.0)


def draw_chip(ax, pi, K, running, swap, move, link):
    """
    The chip. move = 0 ... 1: how far the two qubits of `swap` have moved.
    link = the link that is used by the Bridge now, or None.
    """
    ax.set_title("Chip: which logical qubit is where", loc="left", fontsize=13, weight="bold")
    for p, q in LINKS:
        (x1, y1), (x2, y2) = PLACE[p], PLACE[q]
        color, width = LIGHT, 5
        if (p, q) == swap:
            color, width = SWAP, 8
        if link in ((p, q), (q, p)):
            color, width = BRIDGE, 8
        for g in running:
            if {pi[CIRCUIT[g][1]], pi[CIRCUIT[g][2]]} == {p, q}:
                color, width = RUN, 8
        ax.plot([x1, x2], [y1, y2], color=color, lw=width, zorder=1, solid_capstyle="round")
    for p in range(N):
        x, y = PLACE[p]
        ax.plot(x, y, "o", mfc="white", mec=GRAY, mew=1.5, ms=42, zorder=2)
        if p < 3:                                             # name above or on the left
            ax.text(x, y + 0.62, f"$Q_{p}$", fontsize=14, ha="center", va="center", color=DARK)
        else:
            ax.text(x - 0.56, y, f"$Q_{p}$", fontsize=14, ha="center", va="center", color=DARK)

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
    for g in K:
        _, a, b = CIRCUIT[g]
        pair = (pi[a], pi[b])
        blocked = pair not in LINKS and pair[::-1] not in LINKS
        if blocked and not swap and not link:
            ax.annotate("", where[a], where[b], zorder=3, arrowprops=dict(
                arrowstyle="-", linestyle="--", color=READY, lw=2.5,
                connectionstyle="arc3,rad=0.4", shrinkA=16, shrinkB=16))
    ax.set_xlim(-0.6, 3.6)
    ax.set_ylim(-0.25, 2.8)


def draw_scores(ax, table, best, note):
    """
    table = list of (SWAP or "Bridge", part of the blocked gates, part of the later
    gates). best = the chosen row or None. note = text below the table.
    """
    ax.set_xlim(0, 1)
    ax.set_ylim(8, -0.6)
    if not table:
        return
    ax.set_title("Score: how much closer do the gates get?", loc="left", fontsize=13, weight="bold")
    places = [0.16, 0.42, 0.64, 0.87]
    for x, name in zip(places, ["", "blocked", "later", "score"]):
        ax.text(x, 0, name, ha="center", va="center", fontsize=12, color=GRAY)
    for row in range(len(table)):
        action, blocked, later = table[row]
        name, color = "Bridge", BRIDGE
        if action != "Bridge":
            name, color = f"$Q_{action[0]}$ – $Q_{action[1]}$", SWAP
        weight = "normal"
        if action == best:
            ax.axhspan(row + 0.55, row + 1.45, color=color, alpha=0.13, lw=0)
            weight = "bold"
        else:
            color = DARK
        texts = [name, f"{blocked:+.2f}", f"{later:+.2f}", f"{blocked + later:.2f}"]
        for x, s in zip(places, texts):
            ax.text(x, row + 1, s.replace("-", "−"), ha="center", va="center", fontsize=12,
                    color=color, weight=weight)
    ax.text(0, 6.4, note, fontsize=12.5, color=DARK, weight="bold", linespacing=1.35, va="center")


def add_frame(ms, title, pi, done, K, output, total, running=(), swap=None, move=0,
              table=None, best=None, link=None, note=""):
    """Draw one picture and keep it for ms milliseconds."""
    fig = plt.figure(figsize=(11, 6.8))
    # Name of the method, in every picture
    fig.text(0.04, 0.945, "Itoko", fontsize=17, weight="bold", va="center", color="white",
             bbox=dict(boxstyle="round,pad=0.35", facecolor="#9A4A12", edgecolor="none"))
    fig.text(0.122, 0.945, title, fontsize=16, weight="bold", va="center", color=DARK)
    boxes = [(0.03, 0.52, 0.53, 0.33), (0.03, 0.05, 0.53, 0.33),
             (0.61, 0.49, 0.37, 0.36), (0.61, 0.04, 0.37, 0.35)]    # left, bottom, width, height
    ax = [fig.add_axes(box) for box in boxes]
    for one in ax:
        one.axis("off")
    draw_original(ax[0], done, K, running)
    draw_routed(ax[1], output, total)
    draw_chip(ax[2], pi, K, running, swap, move, link)
    draw_scores(ax[3], table, best, note)
    names = [(READY, "K: waits for no gate"), (RUN, "runs now"), (LIGHT, "done")]
    for x, (color, name) in zip([0.17, 0.35, 0.46], names):
        fig.text(x, 0.462, "● " + name, color=color if color != LIGHT else GRAY, fontsize=10.5)
    fig.text(0.70, 0.462, "- - -  gate in K, but blocked", color=READY, fontsize=10.5)

    file = io.BytesIO()
    fig.savefig(file, dpi=110, facecolor="white")
    plt.close(fig)
    frames.append((Image.open(file).convert("RGB"), ms))


def overtakes(g, done):
    """
    Does gate g run before an EARLIER gate on the same qubit? This is only possible
    because the two gates commute. Returns (earlier gate, qubit, type) or None.
    """
    for h in range(g):
        for a in CIRCUIT[g][1:]:
            if h not in done and a in CIRCUIT[h][1:]:
                return h, a, gate_type(CIRCUIT[g], a)


def make_frames():
    """Replay the result of itoko() and draw every step."""
    D = distance_matrix(N, LINKS)
    result, start, final = itoko(CIRCUIT, N, LINKS)
    assert start == START, "a SWAP at the start was removed: please choose another example"
    # Number of gates in the routed picture: a Bridge is drawn as 4 CNOTs
    total = sum(4 if gate[0] == "bridge" else 1 for gate in result)

    succ, pred_count = build_commuting_dag(CIRCUIT)
    K = [g for g in range(len(CIRCUIT)) if pred_count[g] == 0]
    pi, done, output = START, [], []
    add_frame(3000, "Start: logical qubit $q_i$ sits on physical qubit $Q_i$", pi, done, K, output, total)

    def finish(g):
        """Gate g has run: remove it from K and tell the waiting gates."""
        done.append(g)
        K.remove(g)
        for s in succ[g]:
            pred_count[s] -= 1
            if pred_count[s] == 0:
                K.append(s)

    def gate_on(p, q):
        """Which gate of K is on the physical qubits p and q?"""
        for g in K:
            if (pi[CIRCUIT[g][1]], pi[CIRCUIT[g][2]]) == (p, q):
                return g

    for gate in result:
        if gate[0] == "cx":
            _, p, q = gate
            now = gate_on(p, q)
            title, ms = f"$g_{now + 1}$: its qubits are neighbours, so it runs", 1500
            earlier = overtakes(now, done)
            if earlier:                                       # the main idea of the paper
                h, a, kind = earlier
                role = "control" if kind == "Z" else "target"
                title = (f"$g_{now + 1}$ does not wait for $g_{h + 1}$: they commute "
                         f"(both use $q_{a}$ as {role})")
                ms = 4000
            add_frame(ms, title, pi, done, K, output + [gate], total, running=[now])
            output.append(gate)
            finish(now)
            continue

        # --- All gates in K are blocked: score every SWAP, as in route_itoko() ---
        names = " and ".join(f"$g_{g + 1}$" for g in sorted(K))
        add_frame(2500, f"{names} is blocked: its qubits are not neighbours", pi, done, K, output, total)
        step = find_steps(K, succ, pred_count)
        gamma = {g: 0.5 ** step[g] for g in step}
        later = [g for g in step if g not in K]
        table = []
        for s in LINKS:
            after = apply_swap(pi, s)
            table.append((s, cost(K, gamma, CIRCUIT, pi, D) - cost(K, gamma, CIRCUIT, after, D),
                          cost(later, gamma, CIRCUIT, pi, D) - cost(later, gamma, CIRCUIT, after, D)))
        best = max(table, key=lambda row: row[1] + row[2])
        score = best[1] + best[2]
        table.append(("Bridge", 1, 0))                        # nobody moves: always 1 + 0
        add_frame(4500, "Score every SWAP. A Bridge always has the score 1", pi, done, K, output,
                  total, table=table, note="score = blocked gates + later gates")

        if gate[0] == "swap":
            swap = gate[1:]
            note = f"best SWAP: {score:.2f} ≥ 1\nIt also helps the later gates."
            title = f"SWAP $Q_{swap[0]}$ – $Q_{swap[1]}$ is better than a Bridge: do it"
            add_frame(3500, title, pi, done, K, output, total, table=table, best=swap, note=note)
            for i in range(1, 9):
                add_frame(80, title, pi, done, K, output, total, swap=swap, move=i / 8, table=table,
                          best=swap, note=note)
            pi = apply_swap(pi, swap)
            output.append(gate)
            add_frame(1500, title, pi, done, K, output, total)
        else:
            _, p, m, q = gate
            now = gate_on(p, q)
            note = f"best SWAP: {score:.2f} < 1\nEvery SWAP hurts the later gates."
            add_frame(4000, f"Every SWAP is worse than a Bridge: use a Bridge through $Q_{m}$",
                      pi, done, K, output, total, table=table, best="Bridge", note=note)
            for a, b in [(m, q), (p, m), (m, q), (p, m)]:
                output.append(("part of bridge", a, b))
                add_frame(1100, f"The Bridge runs $g_{now + 1}$ with 4 CNOTs. Nobody moves",
                          pi, done, K, output, total, link=(a, b))
            finish(now)

    assert pi == final and not K
    added = sum(3 for gate in result if gate[0] in ("swap", "bridge"))
    add_frame(5500, f"Done: {added} added CNOTs. Without commutation or without Bridges: 9",
              pi, done, K, output, total)


if __name__ == "__main__":
    make_frames()
    # Take the 128 colors from all frames together, so that nothing flickers.
    width, height = frames[0][0].size
    strip = Image.new("RGB", (width, height * len(frames)))
    for i in range(len(frames)):
        strip.paste(frames[i][0], (0, height * i))
    palette = strip.quantize(128)
    images = [image.quantize(palette=palette, dither=Image.Dither.NONE) for image, _ in frames]
    images[0].save("images/itoko_star.gif", save_all=True, append_images=images[1:],
                   duration=[ms for _, ms in frames], loop=0)
    print("saved: images/itoko_star.gif,", len(images), "frames")
