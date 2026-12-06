"""
The human journey sections for the H2 video.

From the cup to the receptor, tracking all four methylxanthines:

    source -> swallow -> gut -> blood -> liver -> heart -> barrier
           -> brain -> neuron -> synapse -> receptor

and then, one compound at a time, which receptor each actually blocks.

These are drawings, not measurements. Every biological frame carries a
footer saying so.

Run from inside the H2_Docking folder:

    python make_journey.py preview
    python make_journey.py HD30

Writes 06_visuals/movies/parts/intro_<mode>.mp4 and outro_<mode>.mp4,
which assemble_video.py then wraps around the molecular footage.
"""

import io
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import (Circle, Ellipse, FancyArrowPatch, FancyBboxPatch,
                                Polygon, Rectangle, Wedge)

# ---------------------------------------------------------------- settings

ROOT = Path.cwd()
FIG_DIR = ROOT / "06_visuals" / "images"
PARTS = ROOT / "06_visuals" / "movies" / "parts"

MODES = {
    "preview": (960, 540, 15),
    "fast": (1280, 720, 30),
    "HD30": (1920, 1080, 30),
    "HD60": (1920, 1080, 60),
}

BG = "#0D121F"
INK = "#E8EEF7"
DIM = "#8FA3BD"
FAINT = "#2A3650"
BLOOD = "#C4455E"
TISSUE = "#3B4C73"
NEURON = "#6F8DB8"
ADENOSINE = "#9FB4D0"

COMPOUND = {
    "caffeine": "#5AD7FF",
    "theophylline": "#FFAA46",
    "theobromine": "#5AE696",
    "paraxanthine": "#C396FF",
}

ORDER = ["caffeine", "theophylline", "theobromine", "paraxanthine"]

SOURCES = {
    "caffeine": ("Coffee", "cup", "about 95 mg per cup"),
    "theophylline": ("Tea", "cup", "traces, plus what the liver makes"),
    "theobromine": ("Cocoa", "bar", "plenty in dark chocolate"),
    "paraxanthine": ("Nothing", "liver", "you never eat this one"),
}

# CYP1A2 product distribution in humans (McLean & Graham 2002)
METABOLITES = [
    ("paraxanthine", "Paraxanthine", "83.9%"),
    ("theobromine", "Theobromine", "12.2%"),
    ("theophylline", "Theophylline", "3.7%"),
]

# this project's own docking means, kcal/mol (A1, A2A)
SCORES = {
    "caffeine": (-5.503, -5.789),
    "theophylline": (-5.367, -5.421),
    "theobromine": (-5.442, -5.681),
    "paraxanthine": (-5.615, -5.533),
}

# this project's own structural measurements, all in Angstrom
SUPERPOSITION = [
    ("AlphaFold A2A onto crystal 5MZP", "0.396"),
    ("AlphaFold A1 onto crystal 5N2S", "0.621"),
]

REDOCK_RMSD = [
    ("Docked caffeine vs crystal pose A", "3.602", "0.618"),
    ("Docked caffeine vs crystal pose B", "3.194", "0.649"),
    ("The two crystal poses vs each other", "3.382", "0.652"),
]

DISCLAIMER = "Biological schematic — not measured neural activity"


def find_ffmpeg():
    local = ROOT / ("ffmpeg.exe" if os.name == "nt" else "ffmpeg")
    if local.is_file():
        return str(local.resolve())
    return shutil.which("ffmpeg")


FFMPEG = find_ffmpeg()
if FFMPEG is None:
    raise SystemExit("Could not find ffmpeg. Put ffmpeg.exe in this folder.")

mode = sys.argv[1] if len(sys.argv) > 1 else "preview"
if mode not in MODES:
    raise SystemExit(f"Unknown mode '{mode}'. Use: {', '.join(MODES)}")

W, H, FPS = MODES[mode]

FIG_W, FIG_H = 9.6, 5.4
DPI = W / FIG_W

PARTS.mkdir(parents=True, exist_ok=True)
print(f"Mode {mode}: {W}x{H} @ {FPS} fps")


# ---------------------------------------------------------------- encoder

class Clip:
    def __init__(self, path):
        self.path = path
        self.proc = subprocess.Popen(
            [FFMPEG, "-y", "-loglevel", "error",
             "-f", "image2pipe", "-framerate", str(FPS), "-vcodec", "png",
             "-i", "pipe:0", "-an", "-c:v", "libx264", "-preset", "fast",
             "-crf", "18", "-pix_fmt", "yuv420p", str(path)],
            stdin=subprocess.PIPE,
        )
        self.last = None
        self.count = 0

    def add(self, fig):
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=DPI, facecolor=BG)
        plt.close(fig)
        self.last = buf.getvalue()
        self.proc.stdin.write(self.last)
        self.count += 1

    def hold(self, seconds):
        for _ in range(round(seconds * FPS)):
            self.proc.stdin.write(self.last)

    def close(self):
        self.proc.stdin.close()
        if self.proc.wait() != 0:
            raise RuntimeError(f"ffmpeg failed writing {self.path}")
        print(f"  {self.path.name}: {self.count} rendered frames")


# ---------------------------------------------------------------- canvas

def canvas(footer=None, view=None):
    """
    A frame. `view` is (cx, cy, zoom): zoom 1 shows the whole 16x9 world,
    higher values move the camera in on that point.
    """
    fig = plt.figure(figsize=(FIG_W, FIG_H), dpi=DPI, facecolor=BG)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.axis("off")
    ax.set_facecolor(BG)

    if view is None:
        ax.set_xlim(0, 16)
        ax.set_ylim(0, 9)
    else:
        cx, cy, zoom = view
        half_w, half_h = 8.0 / zoom, 4.5 / zoom
        ax.set_xlim(cx - half_w, cx + half_w)
        ax.set_ylim(cy - half_h, cy + half_h)

    ax._view = view
    ax._footer = footer
    return fig, ax


def overlay(ax):
    """
    A second axes pinned to the frame, so captions stay put and keep their
    size however far the camera has zoomed in underneath.
    """
    fig = ax.get_figure()
    top = fig.add_axes([0, 0, 1, 1])
    top.set_xlim(0, 16)
    top.set_ylim(0, 9)
    top.axis("off")
    top.patch.set_alpha(0)
    if getattr(ax, "_footer", None):
        top.text(0.35, 0.3, ax._footer, color=DIM, fontsize=9,
                 ha="left", va="center", style="italic", alpha=0.85)
    return top


def ease(t):
    return t * t * (3 - 2 * t)


def lerp(a, b, t):
    return a + (b - a) * t


def fade(start, end, t, value=1.0):
    if end <= start:
        return value if t >= end else 0.0
    u = (t - start) / (end - start)
    return max(0.0, min(1.0, u)) * value


def heading(top, text, alpha=1.0):
    top.text(8, 8.3, text, color=INK, fontsize=23, ha="center",
             va="center", fontweight="bold", alpha=alpha)


def caption(top, text, alpha=1.0, y=1.5, size=14, colour=None):
    top.text(8, y, text, color=colour or DIM, fontsize=size, ha="center",
             va="center", alpha=alpha, linespacing=1.7)


def tag(top, x, y, text, colour, alpha=1.0, size=11, ha="center"):
    top.text(x, y, text, color=colour, fontsize=size, ha=ha,
             va="center", alpha=alpha)


# ---------------------------------------------------------------- anatomy

def draw_person(ax, x, y, s, alpha=1.0, drinking=0.0):
    """A standing figure. `drinking` raises the arm and the cup."""
    ax.add_patch(Circle((x, y + 2.55 * s), 0.42 * s, facecolor=FAINT,
                        edgecolor=TISSUE, linewidth=2.0, alpha=alpha))
    torso = [
        (x - 0.62 * s, y + 2.00 * s), (x + 0.62 * s, y + 2.00 * s),
        (x + 0.78 * s, y + 0.60 * s), (x + 0.58 * s, y - 1.10 * s),
        (x - 0.58 * s, y - 1.10 * s), (x - 0.78 * s, y + 0.60 * s),
    ]
    ax.add_patch(Polygon(torso, closed=True, facecolor=FAINT,
                         edgecolor=TISSUE, linewidth=2.0, alpha=alpha))
    for side in (-1, 1):
        ax.plot([x + side * 0.70 * s, x + side * 1.00 * s],
                [y + 1.75 * s, y - 0.30 * s],
                color=TISSUE, linewidth=2.6 * s, alpha=alpha,
                solid_capstyle="round")
        ax.plot([x + side * 0.30 * s, x + side * 0.38 * s],
                [y - 1.10 * s, y - 2.90 * s],
                color=TISSUE, linewidth=3.0 * s, alpha=alpha,
                solid_capstyle="round")

    if drinking > 0:
        ang = lerp(-0.9, -0.15, drinking)
        ex, ey = x + 0.75 * s, y + 1.70 * s
        hx = ex + 1.05 * s * math.cos(ang)
        hy = ey + 1.05 * s * math.sin(ang) + 0.9 * s * drinking
        ax.plot([ex, hx], [ey, hy], color=TISSUE, linewidth=2.8 * s,
                alpha=alpha, solid_capstyle="round")
        draw_cup(ax, hx + 0.25 * s, hy, 0.55 * s, "#5AD7FF", alpha=alpha,
                 steam=drinking < 0.5)


def draw_cup(ax, x, y, s, colour, alpha=1.0, steam=True):
    w, h = 1.05 * s, 0.85 * s
    ax.add_patch(FancyBboxPatch(
        (x - w / 2, y - h / 2), w, h,
        boxstyle="round,pad=0.02,rounding_size=0.12",
        facecolor=FAINT, edgecolor=colour, linewidth=2.0, alpha=alpha))
    ax.add_patch(Ellipse((x, y + h / 2), w * 0.92, h * 0.28,
                         facecolor=colour, edgecolor="none", alpha=alpha * 0.9))
    ax.add_patch(Wedge((x + w / 2 + 0.12 * s, y), 0.30 * s, -80, 80,
                       width=0.09 * s, facecolor="none", edgecolor=colour,
                       linewidth=2.0, alpha=alpha))
    if steam:
        for k, dx in enumerate((-0.2, 0.0, 0.2)):
            ax.plot([x + dx * s, x + (dx + 0.06) * s, x + dx * s],
                    [y + h / 2 + 0.10 * s, y + h / 2 + 0.30 * s,
                     y + h / 2 + 0.50 * s],
                    color=colour, linewidth=1.4,
                    alpha=alpha * (0.3 + 0.12 * k), solid_capstyle="round")


def draw_bar(ax, x, y, s, colour, alpha=1.0):
    w, h = 1.05 * s, 0.80 * s
    ax.add_patch(FancyBboxPatch(
        (x - w / 2, y - h / 2), w, h,
        boxstyle="round,pad=0.01,rounding_size=0.06",
        facecolor=FAINT, edgecolor=colour, linewidth=2.0, alpha=alpha))
    for i in (1, 2):
        ax.plot([x - w / 2 + i * w / 3] * 2, [y - h / 2, y + h / 2],
                color=colour, linewidth=1.2, alpha=alpha * 0.7)
    ax.plot([x - w / 2, x + w / 2], [y, y], color=colour,
            linewidth=1.2, alpha=alpha * 0.7)


def draw_liver(ax, x, y, s, alpha=1.0, colour="#C47A45"):
    verts = [
        (x - 1.20 * s, y + 0.18 * s), (x - 1.00 * s, y + 0.80 * s),
        (x + 0.35 * s, y + 0.90 * s), (x + 1.20 * s, y + 0.42 * s),
        (x + 1.12 * s, y - 0.38 * s), (x + 0.10 * s, y - 0.90 * s),
        (x - 0.90 * s, y - 0.58 * s),
    ]
    ax.add_patch(Polygon(verts, closed=True, facecolor="#3A2A20",
                         edgecolor=colour, linewidth=2.2, alpha=alpha))
    ax.plot([x - 0.25 * s, x + 0.55 * s], [y + 0.86 * s, y - 0.18 * s],
            color=colour, linewidth=1.6, alpha=alpha * 0.8)


def draw_stomach(ax, x, y, s, alpha=1.0):
    verts = [
        (x - 0.30 * s, y + 1.00 * s), (x + 0.55 * s, y + 0.80 * s),
        (x + 0.85 * s, y + 0.05 * s), (x + 0.45 * s, y - 0.80 * s),
        (x - 0.35 * s, y - 0.70 * s), (x - 0.62 * s, y + 0.10 * s),
    ]
    ax.add_patch(Polygon(verts, closed=True, facecolor="#2E3C5E",
                         edgecolor=NEURON, linewidth=2.0, alpha=alpha))


def draw_intestine(ax, x, y, s, alpha=1.0):
    n = 60
    xs = [x - 1.15 * s + 2.30 * s * i / n for i in range(n + 1)]
    ys = [y + 0.42 * s * math.sin(i * 0.42) for i in range(n + 1)]
    ax.plot(xs, ys, color=NEURON, linewidth=4.0 * s, alpha=alpha * 0.9,
            solid_capstyle="round")


def draw_heart(ax, x, y, s, beat=0.0, alpha=1.0):
    k = 1.0 + 0.07 * math.sin(beat * 2 * math.pi)
    for side in (-1, 1):
        ax.add_patch(Circle((x + side * 0.30 * s * k, y + 0.32 * s * k),
                            0.38 * s * k, facecolor="#5A1E2C",
                            edgecolor=BLOOD, linewidth=2.0, alpha=alpha))
    ax.add_patch(Polygon([
        (x - 0.66 * s * k, y + 0.34 * s * k),
        (x, y - 0.78 * s * k),
        (x + 0.66 * s * k, y + 0.34 * s * k)],
        closed=True, facecolor="#5A1E2C", edgecolor=BLOOD,
        linewidth=2.0, alpha=alpha))


def draw_vessel(ax, x0, x1, y, width=0.8, alpha=1.0, particles=()):
    ax.add_patch(FancyBboxPatch(
        (x0, y - width / 2), x1 - x0, width,
        boxstyle="round,pad=0.0,rounding_size=0.28",
        facecolor="#2A1420", edgecolor=BLOOD, linewidth=1.8, alpha=alpha))
    for px, py, colour, size in particles:
        ax.add_patch(Circle((px, py), size, facecolor=colour,
                            edgecolor="none", alpha=alpha))


def draw_brain(ax, x, y, s, alpha=1.0, region=None):
    ax.add_patch(Ellipse((x, y), 3.0 * s, 2.3 * s, facecolor="#1C2740",
                         edgecolor="#7FA7D8", linewidth=2.2, alpha=alpha))
    for k in range(5):
        ax.add_patch(Wedge((x - 1.0 * s + k * 0.50 * s, y + 0.32 * s),
                           0.36 * s, 10, 190, width=0.02, facecolor="none",
                           edgecolor="#7FA7D8", linewidth=1.4,
                           alpha=alpha * 0.55))
    ax.add_patch(Wedge((x + 0.70 * s, y - 0.70 * s), 0.45 * s, 200, 340,
                       width=0.02, facecolor="none", edgecolor="#7FA7D8",
                       linewidth=1.4, alpha=alpha * 0.55))
    # brainstem
    ax.plot([x - 0.1 * s, x - 0.25 * s], [y - 1.05 * s, y - 1.75 * s],
            color="#7FA7D8", linewidth=4.0 * s, alpha=alpha * 0.8,
            solid_capstyle="round")
    if region:
        ax.add_patch(Circle((x - 0.15 * s, y - 0.05 * s), 0.42 * s,
                            facecolor=region, edgecolor="none",
                            alpha=alpha * 0.5))


def draw_barrier(ax, x, y0, y1, alpha=1.0, gap_for=()):
    """Endothelial cells of the blood-brain barrier, joined tightly."""
    n = max(1, int((y1 - y0) / 0.70))
    for i in range(n + 1):
        py = y0 + i * (y1 - y0) / n
        ax.add_patch(FancyBboxPatch(
            (x - 0.30, py - 0.32), 0.60, 0.64,
            boxstyle="round,pad=0.01,rounding_size=0.10",
            facecolor="#22304D", edgecolor="#6F8DB8",
            linewidth=1.6, alpha=alpha))
        ax.add_patch(Circle((x, py), 0.10, facecolor="#6F8DB8",
                            edgecolor="none", alpha=alpha * 0.7))
    for py in gap_for:
        ax.plot([x - 0.34, x + 0.34], [py, py], color="#5AD7FF",
                linewidth=1.4, alpha=alpha * 0.5, linestyle=(0, (2, 2)))


def draw_neuron_detailed(ax, x, y, s, alpha=1.0, parts_alpha=1.0):
    """
    A neuron with the features worth naming: dendrites, soma, nucleus,
    axon hillock, myelin sheath, nodes of Ranvier and the terminal.
    """
    # dendrites
    for angle in (122, 156, 190, 224, 258):
        rad = math.radians(angle)
        x1, y1 = x + 0.55 * s * math.cos(rad), y + 0.55 * s * math.sin(rad)
        x2, y2 = x + 1.9 * s * math.cos(rad), y + 1.9 * s * math.sin(rad)
        ax.plot([x1, x2], [y1, y2], color=NEURON, linewidth=2.4 * s,
                alpha=alpha, solid_capstyle="round")
        for d in (-0.45, 0.45):
            x3 = x2 + 0.65 * s * math.cos(rad + d)
            y3 = y2 + 0.65 * s * math.sin(rad + d)
            ax.plot([x2, x3], [y2, y3], color=NEURON, linewidth=1.7 * s,
                    alpha=alpha, solid_capstyle="round")
            for d2 in (-0.4, 0.4):
                ax.plot([x3, x3 + 0.32 * s * math.cos(rad + d + d2)],
                        [y3, y3 + 0.32 * s * math.sin(rad + d + d2)],
                        color=NEURON, linewidth=1.2 * s, alpha=alpha * 0.9,
                        solid_capstyle="round")

    # soma and nucleus
    ax.add_patch(Circle((x, y), 0.62 * s, facecolor="#243150",
                        edgecolor=NEURON, linewidth=2.4 * s, alpha=alpha))
    ax.add_patch(Circle((x, y), 0.26 * s, facecolor=NEURON,
                        edgecolor="none", alpha=alpha * 0.75))
    ax.add_patch(Circle((x + 0.08 * s, y + 0.05 * s), 0.10 * s,
                        facecolor="#243150", edgecolor="none", alpha=alpha))

    # axon hillock and axon
    ax.add_patch(Polygon([
        (x + 0.52 * s, y + 0.26 * s), (x + 0.95 * s, y + 0.13 * s),
        (x + 0.95 * s, y - 0.13 * s), (x + 0.52 * s, y - 0.26 * s)],
        closed=True, facecolor="#243150", edgecolor=NEURON,
        linewidth=1.8 * s, alpha=alpha))
    ax.plot([x + 0.95 * s, x + 6.4 * s], [y, y], color=NEURON,
            linewidth=2.2 * s, alpha=alpha, solid_capstyle="round")

    # myelin segments with nodes of Ranvier between them
    for k in range(4):
        cx = x + (1.6 + k * 1.25) * s
        ax.add_patch(FancyBboxPatch(
            (cx - 0.46 * s, y - 0.28 * s), 0.92 * s, 0.56 * s,
            boxstyle="round,pad=0.01,rounding_size=0.14",
            facecolor="#32456B", edgecolor=NEURON,
            linewidth=1.6 * s, alpha=alpha * 0.95))

    # terminal
    ax.add_patch(Circle((x + 6.7 * s, y), 0.42 * s, facecolor="#243150",
                        edgecolor=NEURON, linewidth=2.2 * s, alpha=alpha))
    for d in (0.5, -0.5):
        ax.plot([x + 6.9 * s, x + 7.5 * s], [y, y + d * 0.55 * s],
                color=NEURON, linewidth=1.8 * s, alpha=alpha,
                solid_capstyle="round")
        ax.add_patch(Circle((x + 7.6 * s, y + d * 0.60 * s), 0.26 * s,
                            facecolor="#243150", edgecolor=NEURON,
                            linewidth=1.8 * s, alpha=alpha))


def draw_synapse(ax, x, y, s, alpha=1.0, adenosine=0, blockers=(),
                 show_receptors=True):
    """
    A synapse seen side on: presynaptic terminal above, a narrow cleft, and
    the postsynaptic membrane below carrying the adenosine receptors.
    Returns the x positions of the two receptors so callers can label them.
    """
    # presynaptic terminal with its vesicles
    ax.add_patch(FancyBboxPatch(
        (x - 3.0 * s, y + 0.60 * s), 6.0 * s, 1.35 * s,
        boxstyle="round,pad=0.02,rounding_size=0.40",
        facecolor="#243150", edgecolor=NEURON, linewidth=2.2, alpha=alpha))
    for k in range(7):
        vx = x - 2.2 * s + k * 0.73 * s
        vy = y + 1.30 * s + 0.18 * s * math.sin(k * 1.3)
        ax.add_patch(Circle((vx, vy), 0.17 * s, facecolor="#2F4068",
                            edgecolor=NEURON, linewidth=1.2, alpha=alpha))

    # postsynaptic membrane
    top_m, bot_m = y - 0.50 * s, y - 1.30 * s
    ax.add_patch(Rectangle((x - 3.4 * s, bot_m), 6.8 * s, top_m - bot_m,
                           facecolor="#17203A", edgecolor="none", alpha=alpha))
    n = int(6.8 * s / 0.26)
    for i in range(n + 1):
        px = x - 3.4 * s + i * 0.26
        for py in (top_m - 0.08, bot_m + 0.08):
            ax.add_patch(Circle((px, py), 0.075, facecolor=TISSUE,
                                edgecolor="none", alpha=alpha))

    sites = [x - 1.6 * s, x + 1.6 * s]
    if show_receptors:
        for rx in sites:
            for i in range(7):
                px = rx - 0.40 * s + i * 0.133 * s
                tilt = 0.035 * s * (i - 3)
                ax.plot([px - tilt, px + tilt],
                        [bot_m - 0.12 * s, top_m + 0.18 * s],
                        color="#7FA7D8", linewidth=3.2, alpha=alpha * 0.9,
                        solid_capstyle="round")

    # adenosine drifting in the cleft
    for k in range(adenosine):
        px = x - 2.7 * s + (k * 0.58 * s) % (5.4 * s)
        py = y + 0.12 * s + 0.20 * s * math.sin(k * 1.37)
        ax.add_patch(Circle((px, py), 0.15 * s, facecolor=ADENOSINE,
                            edgecolor="none", alpha=alpha * 0.9))

    # anything already sitting in a receptor
    for rx, colour in blockers:
        ax.add_patch(Circle((rx, top_m + 0.06 * s), 0.21 * s,
                            facecolor=colour, edgecolor="none", alpha=alpha))

    return sites


def draw_membrane(ax, x0, x1, y, alpha=1.0, thickness=1.0):
    ax.add_patch(Rectangle((x0, y - thickness / 2), x1 - x0, thickness,
                           facecolor="#17203A", edgecolor="none", alpha=alpha))
    n = int((x1 - x0) / 0.26)
    for i in range(n + 1):
        px = x0 + i * 0.26
        for sign in (1, -1):
            ax.add_patch(Circle((px, y + sign * (thickness / 2 - 0.08)), 0.085,
                                facecolor=TISSUE, edgecolor="none",
                                alpha=alpha))


def draw_receptor(ax, x, y, colour, alpha=1.0, s=1.0, occupied=None,
                  strength=1.0):
    for i in range(7):
        px = x - 0.52 * s + i * 0.175 * s
        tilt = 0.05 * s * (i - 3)
        ax.plot([px - tilt, px + tilt], [y - 0.55 * s, y + 0.55 * s],
                color=colour, linewidth=4.2 * s, alpha=alpha * 0.85,
                solid_capstyle="round")
    if occupied:
        ax.add_patch(Circle((x, y + 0.12 * s), 0.22 * s, facecolor=occupied,
                            edgecolor="none", alpha=alpha * strength))


def draw_xanthine(ax, x, y, s, colour, methyls, alpha=1.0, labels=False):
    six = [(-0.95, 0.0), (-0.62, 0.55), (0.04, 0.55),
           (0.37, 0.0), (0.04, -0.55), (-0.62, -0.55)]
    five = [(0.37, 0.0), (0.04, 0.55), (0.62, 0.88),
            (1.08, 0.38), (0.86, -0.26)]
    six = [(x + px * s, y + py * s) for px, py in six]
    five = [(x + px * s, y + py * s) for px, py in five]
    for ring in (six, five):
        ax.add_patch(Polygon(ring, closed=True, facecolor="none",
                             edgecolor=INK, linewidth=1.8, alpha=alpha * 0.85))
    for name, (px, py) in {"N1": six[4], "N3": six[0], "N7": five[3]}.items():
        on = name in methyls
        ax.add_patch(Circle((px, py), 0.15 * s,
                            facecolor=colour if on else BG,
                            edgecolor=colour, linewidth=1.7, alpha=alpha))
        if labels:
            ax.text(px, py - 0.36 * s, name, color=colour if on else DIM,
                    fontsize=9 * s, ha="center", va="top", alpha=alpha)


def draw_clock(ax, x0, x1, y, progress, alpha=1.0, marks=()):
    ax.add_patch(FancyBboxPatch(
        (x0, y - 0.11), x1 - x0, 0.22,
        boxstyle="round,pad=0.0,rounding_size=0.11",
        facecolor="#1B2540", edgecolor=TISSUE, linewidth=1.4, alpha=alpha))
    if progress > 0:
        ax.add_patch(FancyBboxPatch(
            (x0, y - 0.11), max(0.22, (x1 - x0) * progress), 0.22,
            boxstyle="round,pad=0.0,rounding_size=0.11",
            facecolor="#5AD7FF", edgecolor="none", alpha=alpha * 0.9))
    for frac, text in marks:
        px = x0 + (x1 - x0) * frac
        ax.plot([px, px], [y - 0.24, y + 0.24], color=DIM,
                linewidth=1.1, alpha=alpha * 0.7)
        ax.text(px, y - 0.50, text, color=DIM, fontsize=10,
                ha="center", va="top", alpha=alpha)


# ---------------------------------------------------------------- intro

def build_intro():
    clip = Clip(PARTS / f"intro_{mode}.mp4")

    # ---------------------------------------------------------- 1. title
    steps = round(1.3 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas()
        top = overlay(ax)
        top.text(8, 6.1, "From the cup to the receptor", color=INK,
                 fontsize=34, ha="center", va="center", alpha=t)
        top.text(8, 4.9, "following four methylxanthines through the body",
                 color="#5AD7FF", fontsize=24, ha="center", va="center",
                 alpha=t, fontweight="bold")
        top.text(8, 3.3, "Hypothesis 2  ·  adenosine A1 and A2A receptors",
                 color=DIM, fontsize=15, ha="center", va="center", alpha=t)
        clip.add(fig)
    clip.hold(2.2)

    # ---------------------------------------------------------- 2. sources
    for n in range(4):
        steps = round(0.6 * FPS)
        for i in range(steps + 1):
            t = ease(i / steps)
            fig, ax = canvas(footer=DISCLAIMER)
            top = overlay(ax)
            heading(top, "Four molecules, four ways in")

            for k, key in enumerate(ORDER):
                if k > n:
                    continue
                a = t if k == n else 1.0
                x = 2.4 + k * 3.7
                src, kind, note = SOURCES[key]
                colour = COMPOUND[key]

                if kind == "cup":
                    draw_cup(ax, x, 6.0, 1.0, colour, alpha=a)
                elif kind == "bar":
                    draw_bar(ax, x, 6.0, 1.0, colour, alpha=a)
                else:
                    draw_liver(ax, x, 6.0, 0.9, alpha=a, colour=colour)

                tag(top, x, 4.95, src, DIM, alpha=a, size=13)
                top.text(x, 4.35, key.capitalize(), color=colour, fontsize=16,
                         ha="center", va="center", alpha=a, fontweight="bold")
                tag(top, x, 3.80, note, DIM, alpha=a * 0.9, size=10)
                draw_xanthine(ax, x, 2.6, 0.75, colour,
                              {"caffeine": ["N1", "N3", "N7"],
                               "theophylline": ["N1", "N3"],
                               "theobromine": ["N3", "N7"],
                               "paraxanthine": ["N1", "N7"]}[key], alpha=a)
            clip.add(fig)
        clip.hold(0.5)
    clip.hold(1.8)

    # ---------------------------------------------------------- 3. swallow
    steps = round(1.4 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas(footer=DISCLAIMER)
        top = overlay(ax)
        heading(top, "It goes in")
        draw_person(ax, 4.6, 4.2, 1.15, drinking=t)
        caption(top, "A mouthful of coffee, tea or chocolate\n"
                     "carries the molecules straight into the gut.",
                y=1.9, alpha=t)
        for k, key in enumerate(["caffeine", "theophylline", "theobromine"]):
            a = fade(0.3 + k * 0.12, 0.8 + k * 0.12, t)
            top.text(10.5, 6.2 - k * 0.9, key.capitalize(),
                     color=COMPOUND[key], fontsize=16, ha="left",
                     va="center", alpha=a)
        a = fade(0.7, 1.0, t)
        top.text(10.5, 3.5, "Paraxanthine comes later —\nyour liver has "
                            "to make it.",
                 color=COMPOUND["paraxanthine"], fontsize=14, ha="left",
                 va="center", alpha=a, linespacing=1.6)
        clip.add(fig)
    clip.hold(2.4)

    # ---------------------------------------------------------- 4. the gut
    steps = round(1.6 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        zoom = lerp(1.0, 1.9, ease(min(1.0, t * 1.2)))
        fig, ax = canvas(footer=DISCLAIMER, view=(6.0, 4.6, zoom))
        top = overlay(ax)
        heading(top, "Absorbed in the small intestine")

        draw_stomach(ax, 5.0, 6.0, 1.3)
        draw_intestine(ax, 6.2, 4.3, 1.5)
        draw_vessel(ax, 3.0, 9.4, 2.6, width=0.55)

        for k in range(10):
            key = ORDER[k % 3]
            px = 3.4 + ((k * 0.74 + t * 5.0) % 5.8)
            ax.add_patch(Circle((px, 2.6), 0.11, facecolor=COMPOUND[key],
                                edgecolor="none", alpha=0.95))
        for k in range(5):
            a = fade(k / 8, k / 8 + 0.3, t)
            ax.add_patch(FancyArrowPatch(
                (5.0 + k * 0.6, 3.9), (5.0 + k * 0.6, 2.95),
                arrowstyle="-|>", mutation_scale=9, color="#5AD7FF",
                alpha=a * 0.7, linewidth=1.3))

        caption(top, "The gut wall is thin and the molecules are small,\n"
                     "so they pass straight into the bloodstream.", y=1.6)
        clip.add(fig)
    clip.hold(2.4)

    # ---------------------------------------------------------- 5. the blood
    steps = round(1.8 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas(footer=DISCLAIMER)
        top = overlay(ax)
        heading(top, "Carried round the body")

        draw_heart(ax, 3.0, 5.4, 1.5, beat=t * 4)
        tag(top, 3.0, 3.4, "heart", DIM, size=12)

        particles = []
        for k in range(16):
            key = ORDER[k % 3]
            px = 5.4 + ((k * 0.62 + t * 6.0) % 9.4)
            particles.append((px, 5.4 + 0.2 * math.sin(k + t * 7),
                              COMPOUND[key], 0.13))
        draw_vessel(ax, 5.2, 15.0, 5.4, width=0.9, particles=particles)

        draw_clock(ax, 5.2, 15.0, 3.3, t,
                   marks=((0.0, "0 min"), (0.5, "30 min"), (1.0, "60 min")))
        caption(top, "Blood levels peak 30 to 60 minutes after you drink it.",
                y=1.9)
        clip.add(fig)
    clip.hold(2.2)

    # ---------------------------------------------------------- 6. the liver
    steps = round(1.6 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas(footer=DISCLAIMER)
        top = overlay(ax)
        heading(top, "The liver makes the fourth one")

        draw_liver(ax, 3.6, 5.0, 1.7)
        top.text(3.6, 2.9, "CYP1A2", color="#C47A45", fontsize=17,
                 ha="center", va="center", fontweight="bold")
        tag(top, 3.6, 2.3, "strips methyl groups off caffeine", DIM, size=12)

        draw_xanthine(ax, 1.1, 7.2, 0.6, COMPOUND["caffeine"],
                      ["N1", "N3", "N7"])
        tag(top, 1.1, 6.2, "Caffeine", COMPOUND["caffeine"], size=13)

        for k, (key, name, pct) in enumerate(METABOLITES):
            a = fade(0.15 + k * 0.2, 0.55 + k * 0.2, t)
            if a <= 0:
                continue
            y = 6.9 - k * 1.9
            ax.add_patch(FancyArrowPatch(
                (5.4, 5.0), (7.3, y), arrowstyle="-|>", mutation_scale=15,
                color=COMPOUND[key], alpha=a * 0.8, linewidth=1.8,
                connectionstyle="arc3,rad=0.18"))
            draw_xanthine(ax, 8.2, y, 0.55, COMPOUND[key],
                          {"paraxanthine": ["N1", "N7"],
                           "theobromine": ["N3", "N7"],
                           "theophylline": ["N1", "N3"]}[key], alpha=a)
            top.text(9.8, y + 0.25, name, color=COMPOUND[key], fontsize=16,
                     ha="left", va="center", alpha=a, fontweight="bold")
            top.text(9.8, y - 0.35, f"{pct} of the caffeine you drank",
                     color=DIM, fontsize=12, ha="left", va="center", alpha=a)
        clip.add(fig)
    clip.hold(3.0)

    # ---------------------------------------------------------- 7. barrier
    steps = round(1.8 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas(footer=DISCLAIMER)
        top = overlay(ax)
        heading(top, "Through the blood–brain barrier")

        draw_vessel(ax, 0.8, 6.4, 4.8, width=2.2)
        tag(top, 3.2, 2.9, "capillary", DIM, size=12)
        draw_barrier(ax, 6.9, 2.9, 6.9)
        tag(top, 6.9, 2.1, "endothelial cells,\ntight junctions", DIM, size=11)
        draw_brain(ax, 11.8, 4.8, 1.5)
        tag(top, 11.8, 2.3, "brain tissue", DIM, size=12)

        for k, key in enumerate(ORDER):
            lane = 4.1 + k * 0.46
            travel = max(0.0, min(1.0, (t - k * 0.05) / 0.85))
            px = 1.6 + travel * 9.4
            ax.add_patch(Circle((px, lane), 0.17, facecolor=COMPOUND[key],
                                edgecolor="none", alpha=0.95))
            if travel > 0.95:
                top.text(13.6, 6.6 - k * 0.6, key.capitalize(),
                         color=COMPOUND[key], fontsize=12, ha="left",
                         va="center")

        caption(top, "All four are small and fat-soluble, so they diffuse "
                     "straight across.\nNothing has to carry them in.", y=1.3)
        clip.add(fig)
    clip.hold(2.6)

    # ---------------------------------------------------------- 8. neuron
    steps = round(1.4 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        zoom = lerp(1.0, 1.10, t)
        fig, ax = canvas(footer=DISCLAIMER, view=(8.0, 4.8, zoom))
        top = overlay(ax)
        heading(top, "Down to a single neuron")
        draw_neuron_detailed(ax, 4.6, 4.8, 1.0, alpha=1.0)

        labels = [
            (1.9, 7.0, "dendrites", 0.00),
            (4.6, 3.1, "soma", 0.12),
            (4.6, 6.1, "nucleus", 0.24),
            (6.5, 3.9, "axon hillock", 0.36),
            (7.6, 5.9, "myelin sheath", 0.48),
            (9.0, 3.8, "node of Ranvier", 0.60),
            (12.4, 6.0, "axon terminal", 0.72),
        ]
        for lx, ly, text, start in labels:
            a = fade(start, start + 0.18, t)
            if a > 0:
                top.text(lx, ly, text, color="#9FB4D0", fontsize=12,
                         ha="center", va="center", alpha=a)
        clip.add(fig)
    clip.hold(3.4)

    # ---------------------------------------------------------- 9. synapse
    steps = round(1.5 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        zoom = lerp(1.0, 1.08, t)
        fig, ax = canvas(footer=DISCLAIMER, view=(8.0, 4.6, zoom))
        top = overlay(ax)
        heading(top, "Inside the synapse")

        sites = draw_synapse(ax, 8.0, 4.6, 1.40, adenosine=0,
                             show_receptors=t > 0.35)

        tag(top, 8.0, 7.6, "presynaptic terminal, holding its vesicles",
            DIM, size=12)
        tag(top, 8.0, 4.9, "synaptic cleft", DIM, size=11)
        a = fade(0.35, 0.6, t)
        if a > 0:
            top.text(sites[0], 2.1, "A1", color="#7FA7D8", fontsize=15,
                     ha="center", va="center", alpha=a, fontweight="bold")
            top.text(sites[1], 2.1, "A2A", color="#7FA7D8", fontsize=15,
                     ha="center", va="center", alpha=a, fontweight="bold")
            top.text(8.0, 1.2, "The adenosine receptors sit in the "
                               "postsynaptic membrane.",
                     color=DIM, fontsize=13, ha="center", va="center",
                     alpha=a)
        clip.add(fig)
    clip.hold(3.0)

    # ---------------------------------------------------------- 10. adenosine
    steps = round(1.5 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas(footer=DISCLAIMER)
        top = overlay(ax)
        heading(top, "What builds up all day")

        count = int(1 + t * 11)
        blockers = []
        if t > 0.75:
            blockers = [(8.0 - 1.6 * 1.40, ADENOSINE),
                        (8.0 + 1.6 * 1.40, ADENOSINE)]
        draw_synapse(ax, 8.0, 4.6, 1.40, adenosine=count, blockers=blockers)

        caption(top, "Adenosine accumulates the longer you are awake.\n"
                     "When it binds these receptors, the neuron quietens "
                     "down — that is the tiredness.", y=1.4)
        clip.add(fig)
    clip.hold(3.0)

    # ---------------------------------------------------------- 11. handover
    steps = round(0.8 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas()
        top = overlay(ax)
        top.text(8, 5.2, "So does each one fit the pocket?", color=INK,
                 fontsize=28, ha="center", va="center", alpha=t)
        top.text(8, 4.1, "AutoDock Vina  ·  10 seeds per compound and "
                         "receptor  ·  80 runs",
                 color=DIM, fontsize=14, ha="center", va="center", alpha=t)
        clip.add(fig)
    clip.hold(1.6)

    clip.close()


# ---------------------------------------------------------------- outro

def build_outro():
    clip = Clip(PARTS / f"outro_{mode}.mp4")

    # ------------------------------------------- 12. one compound at a time
    for key in ORDER:
        a1, a2a = SCORES[key]
        colour = COMPOUND[key]
        methyls = {"caffeine": ["N1", "N3", "N7"],
                   "theophylline": ["N1", "N3"],
                   "theobromine": ["N3", "N7"],
                   "paraxanthine": ["N1", "N7"]}[key]

        steps = round(1.5 * FPS)
        for i in range(steps + 1):
            t = ease(i / steps)
            fig, ax = canvas(footer=DISCLAIMER)
            top = overlay(ax)
            heading(top, f"{key.capitalize()}: which receptor does it block?")

            draw_membrane(ax, 1.4, 14.6, 4.6, thickness=1.2)

            hit_a1 = fade(0.25, 0.45, t)
            hit_a2a = fade(0.50, 0.70, t)

            draw_receptor(ax, 5.0, 4.6, "#7FA7D8", s=1.35,
                          occupied=colour if hit_a1 > 0.5 else None)
            draw_receptor(ax, 11.0, 4.6, "#7FA7D8", s=1.35,
                          occupied=colour if hit_a2a > 0.5 else None)
            top.text(5.0, 3.3, "A1", color="#7FA7D8", fontsize=17,
                     ha="center", va="center", fontweight="bold")
            top.text(11.0, 3.3, "A2A", color="#7FA7D8", fontsize=17,
                     ha="center", va="center", fontweight="bold")

            for rx, hit, start_t in ((5.0, hit_a1, 0.05),
                                     (11.0, hit_a2a, 0.30)):
                drop = fade(start_t, start_t + 0.25, t)
                if 0 < drop < 1.0:
                    draw_xanthine(ax, rx, lerp(7.6, 5.3, drop), 0.6,
                                  colour, methyls, alpha=0.95)

            if hit_a1 > 0.5:
                top.text(5.0, 2.5, f"{a1:.2f} kcal/mol", color=DIM,
                         fontsize=14, ha="center", va="center", alpha=hit_a1)
            if hit_a2a > 0.5:
                top.text(11.0, 2.5, f"{a2a:.2f} kcal/mol", color=DIM,
                         fontsize=14, ha="center", va="center", alpha=hit_a2a)

            a = fade(0.78, 1.0, t)
            if a > 0:
                gap = abs(a2a - a1)
                top.text(8.0, 1.5, "Blocks both", color=colour, fontsize=19,
                         ha="center", va="center", alpha=a, fontweight="bold")
                top.text(8.0, 0.85, f"difference between the two receptors: "
                                    f"{gap:.3f} kcal/mol",
                         color=DIM, fontsize=12, ha="center", va="center",
                         alpha=a)
            clip.add(fig)
        clip.hold(1.9)

    # ------------------------------------------- 13. no selectivity, our data
    steps = round(1.0 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas()
        top = overlay(ax)
        heading(top, "None of them picks a side", alpha=t)

        top.text(6.4, 7.0, "A1", color=DIM, fontsize=13,
                 ha="center", va="center", alpha=t)
        top.text(8.8, 7.0, "A2A", color=DIM, fontsize=13,
                 ha="center", va="center", alpha=t)
        top.text(12.2, 7.0, "difference", color=DIM, fontsize=13,
                 ha="center", va="center", alpha=t)
        top.text(8.0, 7.6, "mean docking score, kcal/mol", color=DIM,
                 fontsize=11, ha="center", va="center", alpha=t * 0.8)

        for k, key in enumerate(ORDER):
            a1, a2a = SCORES[key]
            y = 6.0 - k * 1.15
            top.add_patch(Circle((1.5, y), 0.15, facecolor=COMPOUND[key],
                                 edgecolor="none", alpha=t))
            top.text(1.9, y, key.capitalize(), color=INK, fontsize=15,
                     ha="left", va="center", alpha=t)
            top.text(6.4, y, f"{a1:.2f}", color=DIM, fontsize=14,
                     ha="center", va="center", alpha=t)
            top.text(8.8, y, f"{a2a:.2f}", color=DIM, fontsize=14,
                     ha="center", va="center", alpha=t)
            top.text(12.2, y, f"{abs(a2a - a1):.3f}", color=COMPOUND[key],
                     fontsize=14, ha="center", va="center", alpha=t)

        top.text(8, 1.2, "Every gap is far below the 0.5 kcal/mol threshold. "
                         "No compound prefers one receptor.",
                 color=INK, fontsize=15, ha="center", va="center", alpha=t)
        clip.add(fig)
    clip.hold(3.4)

    # ------------------------------------------- 14. how good are the poses
    steps = round(0.9 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas()
        top = overlay(ax)
        heading(top, "How accurate are these poses?", alpha=t)

        top.text(2.0, 7.2, "Predicted models against the crystal structures",
                 color=DIM, fontsize=13, ha="left", va="center", alpha=t)
        for k, (label, value) in enumerate(SUPERPOSITION):
            y = 6.4 - k * 0.72
            top.text(2.4, y, label, color=INK, fontsize=14, ha="left",
                     va="center", alpha=t)
            top.text(13.4, y, f"{value} \u00c5", color="#5AE696", fontsize=15,
                     ha="right", va="center", alpha=t, fontweight="bold")

        a = fade(0.35, 1.0, t)
        top.text(2.0, 4.5, "Redocked caffeine against the crystal pose",
                 color=DIM, fontsize=13, ha="left", va="center", alpha=a)
        top.text(10.6, 4.5, "RMSD", color=DIM, fontsize=11,
                 ha="right", va="center", alpha=a)
        top.text(13.4, 4.5, "shape overlap", color=DIM, fontsize=11,
                 ha="right", va="center", alpha=a)

        for k, (label, rmsd, shape) in enumerate(REDOCK_RMSD):
            y = 3.7 - k * 0.72
            last = (k == 2)
            top.text(2.4, y, label, color=INK if not last else "#FFAA46",
                     fontsize=14, ha="left", va="center", alpha=a)
            top.text(10.6, y, f"{rmsd} \u00c5", color=DIM, fontsize=15,
                     ha="right", va="center", alpha=a)
            top.text(13.4, y, f"{shape} \u00c5", color=DIM, fontsize=15,
                     ha="right", va="center", alpha=a)

        b = fade(0.7, 1.0, t)
        top.text(8, 1.2, "The last row is the control: two poses the "
                         "crystallographers call identical.",
                 color="#FFAA46", fontsize=14, ha="center", va="center",
                 alpha=b)
        clip.add(fig)
    clip.hold(4.0)

    # ------------------------------------------- 15. why RMSD misleads here
    steps = round(0.9 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas()
        top = overlay(ax)
        heading(top, "Why that number misleads", alpha=t)

        top.text(8, 6.3, "3.382 \u00c5", color="#FF7A7A", fontsize=42,
                 ha="center", va="center", alpha=t, fontweight="bold")
        top.text(8, 5.2, "paired RMSD between the two crystal orientations",
                 color=DIM, fontsize=14, ha="center", va="center", alpha=t)

        a = fade(0.4, 1.0, t)
        top.text(8, 3.8, "0.652 \u00c5", color="#5AE696", fontsize=42,
                 ha="center", va="center", alpha=a, fontweight="bold")
        top.text(8, 2.7, "how far apart they actually sit",
                 color=DIM, fontsize=14, ha="center", va="center", alpha=a)

        b = fade(0.7, 1.0, t)
        top.text(8, 1.3, "The xanthine ring is nearly symmetric, so a flip "
                         "pairs atoms with the wrong partners.",
                 color=INK, fontsize=14, ha="center", va="center", alpha=b)
        clip.add(fig)
    clip.hold(3.6)

    # ------------------------------------------- 16. opposite signals
    steps = round(1.2 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas(footer=DISCLAIMER)
        top = overlay(ax)
        heading(top, "Same block, different consequences")

        draw_membrane(ax, 1.2, 14.8, 5.2, alpha=t, thickness=1.0)
        draw_receptor(ax, 4.6, 5.2, "#7FA7D8", alpha=t, s=1.25)
        draw_receptor(ax, 11.4, 5.2, "#7FA7D8", alpha=t, s=1.25)
        top.text(4.6, 4.0, "A1", color="#7FA7D8", fontsize=16, ha="center",
                 va="center", alpha=t, fontweight="bold")
        top.text(11.4, 4.0, "A2A", color="#7FA7D8", fontsize=16, ha="center",
                 va="center", alpha=t, fontweight="bold")

        top.text(4.6, 3.0, "G\u1d62  \u00b7  \u2193 cAMP\nspread right "
                           "across the brain",
                 color=DIM, fontsize=13, ha="center", va="center", alpha=t,
                 linespacing=1.6)
        top.text(11.4, 3.0, "G\u209b  \u00b7  \u2191 cAMP\nconcentrated "
                            "in the striatum",
                 color=DIM, fontsize=13, ha="center", va="center", alpha=t,
                 linespacing=1.6)

        a = fade(0.45, 1.0, t)
        if a > 0:
            top.text(8, 1.3, "Blocking A2A in the striatum lifts dopamine "
                             "signalling \u2014 the basis of a real "
                             "Parkinson's drug class.",
                     color=INK, fontsize=13, ha="center", va="center",
                     alpha=a)
        clip.add(fig)
    clip.hold(3.2)

    # ------------------------------------------- 17. what docking found
    lines = [
        ("Statistically, the four score differently", "#5AE696",
         "p < 10\u207b\u2077 at both receptors,  \u03b7\u00b2 > 0.98"),
        ("Chemically, the differences are too small", "#FFAA46",
         "spread 0.25\u20130.37 kcal/mol, below the 0.5 threshold"),
    ]
    for n in range(2):
        steps = round(0.7 * FPS)
        for i in range(steps + 1):
            t = ease(i / steps)
            fig, ax = canvas()
            top = overlay(ax)
            heading(top, "What my docking found")
            # centre the stack vertically, whatever number of findings
            # the list holds
            step = 1.7
            first_y = 4.9 + (len(lines) - 1) * step / 2
            for k, (head, colour, detail) in enumerate(lines):
                if k > n:
                    continue
                a = t if k == n else 1.0
                y = first_y - k * step
                top.add_patch(Circle((2.2, y), 0.16, facecolor=colour,
                                     edgecolor="none", alpha=a))
                top.text(2.8, y, head, color=INK, fontsize=19, ha="left",
                         va="center", alpha=a)
                top.text(2.8, y - 0.62, detail, color=DIM, fontsize=13,
                         ha="left", va="center", alpha=a)
            clip.add(fig)
        clip.hold(0.9)
    clip.hold(2.2)

    # ------------------------------------------- 18. the conclusion
    steps = round(1.0 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas()
        top = overlay(ax)
        top.text(8, 6.2, "Docking found the right pose.", color=INK,
                 fontsize=30, ha="center", va="center", alpha=t)
        top.text(8, 4.95, "But it cannot separate these four.",
                 color="#FFAA46", fontsize=30, ha="center", va="center",
                 alpha=t, fontweight="bold")
        top.text(8, 2.9, "The whole spread is 0.25 to 0.37 kcal/mol \u2014 "
                         "below the threshold\nset before the runs, and "
                         "well inside the error of the scoring function.",
                 color=DIM, fontsize=15, ha="center", va="center", alpha=t,
                 linespacing=1.7)
        clip.add(fig)
    clip.hold(3.4)

    clip.close()


# ---------------------------------------------------------------- run

print("Rendering intro...")
build_intro()
print("Rendering outro...")
build_outro()

print()
print(f"Parts written to {PARTS}")
print("Next: python assemble_video.py " + mode)
