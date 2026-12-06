"""
Schematic sections for the H2 video.

Opening:  one cup -> four molecules -> bloodstream -> liver -> brain -> receptor
Closing:  which receptor each compound blocks, what the scores showed

These are drawings, not measurements. Every biological frame carries a
footer saying so.

Run from inside the H2_Docking folder:

    python make_schematics.py preview
    python make_schematics.py HD30

Writes 06_visuals/movies/parts/intro_<mode>.mp4 and outro_<mode>.mp4.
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
    "HD30": (1920, 1080, 30),
    "HD60": (1920, 1080, 60),
}

BG = "#0D121F"
INK = "#E8EEF7"
DIM = "#8FA3BD"
FAINT = "#2A3650"
BLOOD = "#C4455E"
TISSUE = "#3B4C73"

COMPOUND = {
    "caffeine": "#5AD7FF",
    "theophylline": "#FFAA46",
    "theobromine": "#5AE696",
    "paraxanthine": "#C396FF",
}

# CYP1A2 product distribution in humans (McLean & Graham 2002)
METABOLITES = [
    ("paraxanthine", "Paraxanthine", 83.9, "N1, N7"),
    ("theobromine", "Theobromine", 12.2, "N3, N7"),
    ("theophylline", "Theophylline", 3.7, "N1, N3"),
]

# affinities in micromolar; theobromine and paraxanthine values are rat
AFFINITY = [
    ("caffeine", "Caffeine", "10.7", "9.56", "Both, about equally"),
    ("theophylline", "Theophylline", "6.77", "6.7", "Both, about equally"),
    ("paraxanthine", "Paraxanthine", "21", "19.4", "Both, about equally"),
    ("theobromine", "Theobromine", "105", "> 250", "Both, but weakly"),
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

# Font sizes are in points, so a fixed canvas in inches with a scaled DPI
# keeps every label the same size relative to the frame at any resolution.
FIG_W, FIG_H = 9.6, 5.4
DPI = W / FIG_W

PARTS.mkdir(parents=True, exist_ok=True)

print(f"Mode {mode}: {W}x{H} @ {FPS} fps")


# ---------------------------------------------------------------- encoder

class Clip:
    """Collects frames and encodes them straight into an MP4."""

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

def canvas(footer=None):
    fig = plt.figure(figsize=(FIG_W, FIG_H), dpi=DPI, facecolor=BG)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 16)
    ax.set_ylim(0, 9)
    ax.axis("off")
    ax.set_facecolor(BG)
    if footer:
        ax.text(0.35, 0.3, footer, color=DIM, fontsize=9,
                ha="left", va="center", style="italic", alpha=0.85)
    return fig, ax


def ease(t):
    return t * t * (3 - 2 * t)


def fade(value, start, end, t):
    if end <= start:
        return value if t >= end else 0.0
    u = (t - start) / (end - start)
    return max(0.0, min(1.0, u)) * value


def heading(ax, text, alpha=1.0):
    ax.text(8, 8.2, text, color=INK, fontsize=24, ha="center",
            va="center", fontweight="bold", alpha=alpha)


def title_text(ax, lines, alpha=1.0, top=6.2, step=1.25):
    """
    Stacked centred headline lines.

    Spacing is fixed rather than derived from the font size, which used to
    push the second line down into whatever sat below it.
    """
    y = top
    for text, size, colour, weight in lines:
        ax.text(8, y, text, color=colour, fontsize=size, ha="center",
                va="center", alpha=alpha, fontweight=weight)
        y -= step


# ---------------------------------------------------------------- drawings

def draw_cup(ax, x, y, scale, colour, alpha=1.0, steam=True):
    w, h = 1.05 * scale, 0.85 * scale
    ax.add_patch(FancyBboxPatch(
        (x - w / 2, y - h / 2), w, h,
        boxstyle="round,pad=0.02,rounding_size=0.12",
        facecolor=FAINT, edgecolor=colour, linewidth=2.2, alpha=alpha))
    ax.add_patch(Ellipse((x, y + h / 2), w * 0.92, h * 0.28,
                         facecolor=colour, edgecolor="none", alpha=alpha * 0.9))
    ax.add_patch(Wedge((x + w / 2 + 0.12 * scale, y), 0.30 * scale, -80, 80,
                       width=0.09 * scale, facecolor="none",
                       edgecolor=colour, linewidth=2.2, alpha=alpha))
    if steam:
        for k, dx in enumerate((-0.22, 0.0, 0.22)):
            ax.plot([x + dx * scale, x + (dx + 0.06) * scale, x + dx * scale],
                    [y + h / 2 + 0.12 * scale,
                     y + h / 2 + 0.34 * scale,
                     y + h / 2 + 0.56 * scale],
                    color=colour, linewidth=1.6,
                    alpha=alpha * (0.30 + 0.12 * k), solid_capstyle="round")


def draw_person(ax, x, y, scale, alpha=1.0):
    """Head and shoulders, facing the viewer."""
    ax.add_patch(Circle((x, y + 0.95 * scale), 0.44 * scale,
                        facecolor=FAINT, edgecolor=TISSUE,
                        linewidth=2.2, alpha=alpha))
    shoulders = [
        (x - 1.05 * scale, y - 0.95 * scale),
        (x - 0.78 * scale, y + 0.20 * scale),
        (x - 0.30 * scale, y + 0.46 * scale),
        (x + 0.30 * scale, y + 0.46 * scale),
        (x + 0.78 * scale, y + 0.20 * scale),
        (x + 1.05 * scale, y - 0.95 * scale),
    ]
    ax.add_patch(Polygon(shoulders, closed=True, facecolor=FAINT,
                         edgecolor=TISSUE, linewidth=2.2, alpha=alpha))


def draw_torso(ax, x, y, scale, alpha=1.0, show_gut=False, show_liver=False):
    """Trunk outline with the stomach and liver marked."""
    body = [
        (x - 1.15 * scale, y + 2.00 * scale),
        (x + 1.15 * scale, y + 2.00 * scale),
        (x + 1.35 * scale, y + 0.30 * scale),
        (x + 1.05 * scale, y - 1.90 * scale),
        (x - 1.05 * scale, y - 1.90 * scale),
        (x - 1.35 * scale, y + 0.30 * scale),
    ]
    ax.add_patch(Polygon(body, closed=True, facecolor="#18223A",
                         edgecolor=TISSUE, linewidth=2.2, alpha=alpha))

    if show_liver:
        draw_liver(ax, x - 0.45 * scale, y + 0.65 * scale, 0.85 * scale,
                   "#C47A45", alpha=alpha)

    if show_gut:
        ax.add_patch(Ellipse((x + 0.35 * scale, y + 0.15 * scale),
                             0.95 * scale, 0.70 * scale,
                             facecolor="#2E3C5E", edgecolor="#6F8DB8",
                             linewidth=1.8, alpha=alpha))
        n = 40
        xs = [x - 0.70 * scale + 1.40 * scale * i / n for i in range(n + 1)]
        ys = [y - 0.80 * scale + 0.26 * scale * math.sin(i * 0.55)
              for i in range(n + 1)]
        ax.plot(xs, ys, color="#6F8DB8", linewidth=2.6, alpha=alpha * 0.9,
                solid_capstyle="round")


def draw_liver(ax, x, y, scale, colour, alpha=1.0):
    verts = [
        (x - 0.60 * scale, y + 0.10 * scale),
        (x - 0.52 * scale, y + 0.42 * scale),
        (x + 0.18 * scale, y + 0.46 * scale),
        (x + 0.62 * scale, y + 0.22 * scale),
        (x + 0.58 * scale, y - 0.20 * scale),
        (x + 0.05 * scale, y - 0.46 * scale),
        (x - 0.45 * scale, y - 0.30 * scale),
    ]
    ax.add_patch(Polygon(verts, closed=True, facecolor="#3A2A20",
                         edgecolor=colour, linewidth=2.2, alpha=alpha))
    ax.plot([x - 0.12 * scale, x + 0.30 * scale],
            [y + 0.44 * scale, y - 0.10 * scale],
            color=colour, linewidth=1.5, alpha=alpha * 0.75)


def draw_vessel(ax, x0, x1, y, width=0.75, alpha=1.0, particles=(),
                vertical=False):
    """A blood vessel with molecules travelling along it."""
    if vertical:
        ax.add_patch(FancyBboxPatch(
            (y - width / 2, x0), width, x1 - x0,
            boxstyle="round,pad=0.0,rounding_size=0.3",
            facecolor="#2A1420", edgecolor=BLOOD, linewidth=2.0, alpha=alpha))
    else:
        ax.add_patch(FancyBboxPatch(
            (x0, y - width / 2), x1 - x0, width,
            boxstyle="round,pad=0.0,rounding_size=0.3",
            facecolor="#2A1420", edgecolor=BLOOD, linewidth=2.0, alpha=alpha))

    for px, py, colour, size in particles:
        ax.add_patch(Circle((px, py), size, facecolor=colour,
                            edgecolor="none", alpha=alpha))


def draw_brain(ax, x, y, scale, alpha=1.0):
    """A stylised brain in profile."""
    ax.add_patch(Ellipse((x, y), 2.5 * scale, 1.9 * scale,
                         facecolor="#1C2740", edgecolor="#7FA7D8",
                         linewidth=2.2, alpha=alpha))
    for k in range(4):
        ax.add_patch(Wedge((x - 0.7 * scale + k * 0.48 * scale,
                            y + 0.25 * scale),
                           0.34 * scale, 10, 190, width=0.02,
                           facecolor="none", edgecolor="#7FA7D8",
                           linewidth=1.5, alpha=alpha * 0.6))
    ax.add_patch(Wedge((x + 0.55 * scale, y - 0.55 * scale),
                       0.40 * scale, 200, 340, width=0.02,
                       facecolor="none", edgecolor="#7FA7D8",
                       linewidth=1.5, alpha=alpha * 0.6))


def draw_barrier(ax, x, y0, y1, alpha=1.0):
    """The blood-brain barrier as a row of tightly joined cells."""
    n = int((y1 - y0) / 0.62)
    for i in range(n + 1):
        py = y0 + i * 0.62
        ax.add_patch(FancyBboxPatch(
            (x - 0.26, py - 0.27), 0.52, 0.54,
            boxstyle="round,pad=0.01,rounding_size=0.08",
            facecolor="#22304D", edgecolor="#6F8DB8",
            linewidth=1.6, alpha=alpha))


def draw_neuron(ax, x, y, scale, alpha=1.0, highlight=None):
    ax.add_patch(Circle((x, y), 0.62 * scale, facecolor=FAINT,
                        edgecolor="#6F8DB8", linewidth=2.2, alpha=alpha))
    ax.add_patch(Circle((x, y), 0.22 * scale, facecolor="#6F8DB8",
                        edgecolor="none", alpha=alpha * 0.6))

    for angle in (120, 155, 195, 235):
        rad = math.radians(angle)
        x1 = x + 0.60 * scale * math.cos(rad)
        y1 = y + 0.60 * scale * math.sin(rad)
        x2 = x + 1.65 * scale * math.cos(rad)
        y2 = y + 1.65 * scale * math.sin(rad)
        ax.plot([x1, x2], [y1, y2], color="#6F8DB8", linewidth=2.0,
                alpha=alpha, solid_capstyle="round")
        for d in (-0.5, 0.5):
            ax.plot([x2, x2 + 0.35 * scale * math.cos(rad + d)],
                    [y2, y2 + 0.35 * scale * math.sin(rad + d)],
                    color="#6F8DB8", linewidth=1.5, alpha=alpha)

    ax.plot([x + 0.60 * scale, x + 3.4 * scale], [y, y],
            color="#6F8DB8", linewidth=2.6, alpha=alpha,
            solid_capstyle="round")
    for k in range(3):
        ax.add_patch(Ellipse((x + (1.2 + k) * scale, y), 0.52 * scale,
                             0.30 * scale, facecolor="#6F8DB8",
                             edgecolor="none", alpha=alpha * 0.35))
    ax.add_patch(Circle((x + 3.6 * scale, y), 0.34 * scale,
                        facecolor=FAINT, edgecolor="#6F8DB8",
                        linewidth=2.0, alpha=alpha))

    if highlight:
        ax.add_patch(Circle((x + 3.6 * scale, y), 0.60 * scale,
                            facecolor="none", edgecolor=highlight,
                            linewidth=2.0, alpha=alpha * 0.8,
                            linestyle=(0, (4, 3))))


def draw_membrane(ax, x0, x1, y, alpha=1.0, thickness=0.95):
    ax.add_patch(Rectangle((x0, y - thickness / 2), x1 - x0, thickness,
                           facecolor="#17203A", edgecolor="none", alpha=alpha))
    n = int((x1 - x0) / 0.26)
    for i in range(n + 1):
        px = x0 + i * 0.26
        for sign in (1, -1):
            ax.add_patch(Circle((px, y + sign * (thickness / 2 - 0.08)), 0.085,
                                facecolor="#3B4C73", edgecolor="none",
                                alpha=alpha))
            ax.plot([px, px], [y + sign * (thickness / 2 - 0.14), y],
                    color="#2B3858", linewidth=1.0, alpha=alpha * 0.8)


def draw_receptor(ax, x, y, colour, label, alpha=1.0, scale=1.0,
                  occupied_by=None):
    for i in range(7):
        px = x - 0.52 * scale + i * 0.175 * scale
        tilt = 0.05 * scale * (i - 3)
        ax.plot([px - tilt, px + tilt],
                [y - 0.52 * scale, y + 0.52 * scale],
                color=colour, linewidth=4.2 * scale, alpha=alpha * 0.85,
                solid_capstyle="round")
    if label:
        ax.text(x, y - 0.88 * scale, label, color=colour, fontsize=12 * scale,
                ha="center", va="top", alpha=alpha, fontweight="bold")
    if occupied_by:
        ax.add_patch(Circle((x, y + 0.12 * scale), 0.20 * scale,
                            facecolor=occupied_by, edgecolor="none",
                            alpha=alpha))


def draw_xanthine(ax, x, y, scale, colour, methyls, alpha=1.0, labels=True):
    """Schematic fused rings with dots marking methylated nitrogens."""
    six = [(x - 0.95, y), (x - 0.62, y + 0.55), (x + 0.04, y + 0.55),
           (x + 0.37, y), (x + 0.04, y - 0.55), (x - 0.62, y - 0.55)]
    five = [(x + 0.37, y), (x + 0.04, y + 0.55), (x + 0.62, y + 0.88),
            (x + 1.08, y + 0.38), (x + 0.86, y - 0.26)]
    six = [(px * scale + x * (1 - scale), py * scale + y * (1 - scale))
           for px, py in six]
    five = [(px * scale + x * (1 - scale), py * scale + y * (1 - scale))
            for px, py in five]

    for ring in (six, five):
        ax.add_patch(Polygon(ring, closed=True, facecolor="none",
                             edgecolor=INK, linewidth=2.0, alpha=alpha * 0.85))

    spots = {"N1": six[4], "N3": six[0], "N7": five[3]}
    for name, (px, py) in spots.items():
        on = name in methyls
        ax.add_patch(Circle((px, py), 0.14 * scale,
                            facecolor=colour if on else BG,
                            edgecolor=colour, linewidth=1.8, alpha=alpha))
        if labels:
            ax.text(px, py - 0.34 * scale, name,
                    color=colour if on else DIM,
                    fontsize=9 * scale, ha="center", va="top", alpha=alpha)


def draw_clock_bar(ax, x0, x1, y, progress, alpha=1.0, marks=()):
    """A thin timeline with a filling bar, for the pharmacokinetics."""
    ax.add_patch(FancyBboxPatch(
        (x0, y - 0.11), x1 - x0, 0.22,
        boxstyle="round,pad=0.0,rounding_size=0.11",
        facecolor="#1B2540", edgecolor="#3B4C73", linewidth=1.4, alpha=alpha))
    if progress > 0:
        ax.add_patch(FancyBboxPatch(
            (x0, y - 0.11), max(0.22, (x1 - x0) * progress), 0.22,
            boxstyle="round,pad=0.0,rounding_size=0.11",
            facecolor="#5AD7FF", edgecolor="none", alpha=alpha * 0.9))
    for frac, text in marks:
        px = x0 + (x1 - x0) * frac
        ax.plot([px, px], [y - 0.26, y + 0.26], color=DIM,
                linewidth=1.2, alpha=alpha * 0.7)
        ax.text(px, y - 0.52, text, color=DIM, fontsize=10,
                ha="center", va="top", alpha=alpha)


# ---------------------------------------------------------------- intro

def build_intro():
    clip = Clip(PARTS / f"intro_{mode}.mp4")

    # --- 1. the question
    steps = round(1.3 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas()
        title_text(ax, [
            ("You drink one molecule.", 34, INK, "normal"),
            ("Your body makes four.", 34, "#5AD7FF", "bold"),
        ], alpha=t)
        ax.text(8, 3.3, "Hypothesis 2  ·  methylxanthines at the "
                        "adenosine A1 and A2A receptors",
                color=DIM, fontsize=15, ha="center", va="center", alpha=t)
        clip.add(fig)
    clip.hold(2.2)

    # --- 2. the cup goes in
    steps = round(1.1 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas(footer=DISCLAIMER)
        heading(ax, "It starts with a cup")
        draw_person(ax, 5.2, 4.4, 1.25, alpha=1.0)
        draw_cup(ax, 8.6 - 1.4 * t, 5.3, 1.1, "#5AD7FF", alpha=1.0)
        ax.text(11.6, 5.6, "Caffeine", color="#5AD7FF", fontsize=20,
                ha="center", va="center", fontweight="bold")
        ax.text(11.6, 4.9, "about 95 mg in a filter coffee",
                color=DIM, fontsize=13, ha="center", va="center")
        clip.add(fig)
    clip.hold(1.6)

    # --- 3. absorption and the clock
    steps = round(1.8 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas(footer=DISCLAIMER)
        heading(ax, "Into the blood")
        draw_torso(ax, 4.2, 4.6, 1.25, show_gut=True)
        ax.text(4.2, 1.9, "absorbed in the small intestine",
                color=DIM, fontsize=12, ha="center", va="center")

        particles = []
        for k in range(9):
            px = 8.2 + ((k * 0.72 + t * 4.2) % 6.4)
            particles.append((px, 5.6 + 0.18 * math.sin(k + t * 6),
                              "#5AD7FF", 0.13))
        draw_vessel(ax, 8.0, 15.0, 5.6, particles=particles)

        draw_clock_bar(ax, 8.0, 15.0, 3.6, t,
                       marks=((0.0, "0 min"), (0.5, "30 min"),
                              (1.0, "60 min")))
        ax.text(11.5, 2.5, "peak blood level in 30 to 60 minutes",
                color=DIM, fontsize=13, ha="center", va="center")
        clip.add(fig)
    clip.hold(2.0)

    # --- 4. the liver: one becomes four
    steps = round(1.6 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas(footer=DISCLAIMER)
        heading(ax, "The liver rewrites it")

        draw_liver(ax, 3.4, 5.0, 2.0, "#C47A45")
        ax.text(3.4, 3.2, "CYP1A2", color="#C47A45", fontsize=17,
                ha="center", va="center", fontweight="bold")
        ax.text(3.4, 2.6, "strips methyl groups off", color=DIM,
                fontsize=12, ha="center", va="center")

        draw_xanthine(ax, 1.0, 7.3, 0.62, "#5AD7FF", ["N1", "N3", "N7"],
                      labels=False)
        ax.text(1.0, 6.3, "Caffeine", color="#5AD7FF", fontsize=13,
                ha="center", va="center")

        for k, (key, name, pct, methyls) in enumerate(METABOLITES):
            a = fade(1.0, 0.15 + k * 0.22, 0.55 + k * 0.22, t)
            if a <= 0:
                continue
            y = 6.9 - k * 1.9
            ax.add_patch(FancyArrowPatch(
                (5.1, 5.0), (7.1, y), arrowstyle="-|>", mutation_scale=15,
                color=COMPOUND[key], alpha=a * 0.8, linewidth=1.8,
                connectionstyle="arc3,rad=0.18"))
            draw_xanthine(ax, 8.0, y, 0.55, COMPOUND[key],
                          methyls.split(", "), alpha=a, labels=False)
            ax.text(9.6, y + 0.25, name, color=COMPOUND[key], fontsize=16,
                    ha="left", va="center", alpha=a, fontweight="bold")
            ax.text(9.6, y - 0.35, f"{pct}% of the caffeine you drank",
                    color=DIM, fontsize=12, ha="left", va="center", alpha=a)
        clip.add(fig)
    clip.hold(3.0)

    # --- 5. so now there are four
    structures = FIG_DIR / "h2_structures.png"
    steps = round(1.0 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas()
        heading(ax, "Four molecules, one core", alpha=t)
        if structures.exists():
            img = plt.imread(structures)
            ax.imshow(img, extent=(2.3, 13.7, 0.5, 7.5), alpha=t, zorder=3)
        else:
            for k, (key, name, _, methyls) in enumerate(
                    [("caffeine", "Caffeine", 0, "N1, N3, N7")] + METABOLITES):
                draw_xanthine(ax, 2.8 + k * 3.5, 4.0, 1.4, COMPOUND[key],
                              methyls.split(", "), alpha=t)
        clip.add(fig)
    clip.hold(2.8)

    # --- 6. crossing into the brain
    steps = round(1.6 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas(footer=DISCLAIMER)
        heading(ax, "All four reach the brain")

        draw_vessel(ax, 1.2, 6.6, 4.6, width=1.5)
        draw_barrier(ax, 7.0, 2.6, 6.6)
        ax.text(7.0, 1.9, "blood–brain barrier", color=DIM, fontsize=12,
                ha="center", va="center")
        draw_brain(ax, 11.6, 4.6, 1.5)

        for k, key in enumerate(["caffeine", "paraxanthine",
                                 "theobromine", "theophylline"]):
            lane = 4.0 + k * 0.42
            travel = max(0.0, min(1.0, (t - k * 0.06) / 0.85))
            px = 2.0 + travel * 9.0
            ax.add_patch(Circle((px, lane), 0.16, facecolor=COMPOUND[key],
                                edgecolor="none", alpha=0.95))

        ax.text(11.6, 2.3, "small and lipophilic, so they diffuse straight "
                           "across",
                color=DIM, fontsize=12, ha="center", va="center")
        clip.add(fig)
    clip.hold(2.4)

    # --- 7. what adenosine was doing
    steps = round(1.3 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas(footer=DISCLAIMER)
        heading(ax, "What they interrupt")
        draw_neuron(ax, 3.6, 5.0, 0.95, highlight="#9FB4D0" if t > 0.5 else None)

        for k in range(14):
            a = fade(0.9, k / 18, k / 18 + 0.25, t)
            if a <= 0:
                continue
            ang = k * 0.9
            px = 7.4 + 1.5 * math.cos(ang) + 0.1 * k
            py = 5.0 + 1.3 * math.sin(ang)
            ax.add_patch(Circle((px, py), 0.13, facecolor="#9FB4D0",
                                edgecolor="none", alpha=a))

        ax.text(8.0, 2.9, "Adenosine builds up all day.\n"
                          "When it binds, neurons quieten down — "
                          "that is the tiredness you feel.",
                color=DIM, fontsize=13, ha="center", va="center",
                linespacing=1.7)
        clip.add(fig)
    clip.hold(2.6)

    # --- 8. the block
    steps = round(1.4 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas(footer=DISCLAIMER)
        heading(ax, "The methylxanthines get there first")

        draw_membrane(ax, 1.4, 14.6, 5.0, thickness=1.15)
        draw_receptor(ax, 5.0, 5.0, "#7FA7D8", "A1", scale=1.3,
                      occupied_by="#5AD7FF" if t > 0.55 else None)
        draw_receptor(ax, 11.0, 5.0, "#7FA7D8", "A2A", scale=1.3,
                      occupied_by="#C396FF" if t > 0.75 else None)

        for k, (px, colour) in enumerate([(5.0, "#5AD7FF"),
                                          (11.0, "#C396FF")]):
            drop = fade(1.0, 0.1 + k * 0.2, 0.6 + k * 0.2, t)
            if drop < 1.0:
                ax.add_patch(Circle((px, 7.4 - drop * 1.6), 0.20,
                                    facecolor=colour, edgecolor="none",
                                    alpha=0.95))

        if t > 0.8:
            a = fade(1.0, 0.8, 1.0, t)
            for px in (5.0, 11.0):
                ax.add_patch(Circle((px - 1.5, 6.9), 0.14,
                                    facecolor="#9FB4D0", edgecolor="none",
                                    alpha=a * 0.8))
            ax.text(8.0, 2.6, "They sit in the same pocket adenosine uses.\n"
                              "Adenosine cannot bind, so the tiredness "
                              "signal never lands.",
                    color=DIM, fontsize=13, ha="center", va="center",
                    alpha=a, linespacing=1.7)
        clip.add(fig)
    clip.hold(3.0)

    # --- 9. hand over
    steps = round(0.8 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas()
        ax.text(8, 5.2, "So which pocket do they actually fit?",
                color=INK, fontsize=27, ha="center", va="center", alpha=t)
        ax.text(8, 4.1, "AutoDock Vina  ·  10 seeds per compound and "
                        "receptor  ·  80 runs",
                color=DIM, fontsize=14, ha="center", va="center", alpha=t)
        clip.add(fig)
    clip.hold(1.6)

    clip.close()


# ---------------------------------------------------------------- outro

def build_outro():
    clip = Clip(PARTS / f"outro_{mode}.mp4")

    # --- 10. which receptor does each block
    steps = round(0.6 * FPS)
    for n in range(4):
        for i in range(steps + 1):
            t = ease(i / steps)
            fig, ax = canvas()
            heading(ax, "Which receptor does each one block?")

            ax.text(6.3, 7.0, "measured Kᵢ at A1", color=DIM, fontsize=12,
                    ha="center", va="center")
            ax.text(8.9, 7.0, "at A2A", color=DIM, fontsize=12,
                    ha="center", va="center")
            ax.text(12.4, 7.0, "verdict", color=DIM, fontsize=12,
                    ha="center", va="center")

            for k, (key, name, a1, a2a, verdict) in enumerate(AFFINITY):
                if k > n:
                    continue
                a = t if k == n else 1.0
                y = 6.0 - k * 1.2
                ax.add_patch(Circle((1.5, y), 0.16, facecolor=COMPOUND[key],
                                    edgecolor="none", alpha=a))
                ax.text(1.9, y, name, color=INK, fontsize=15,
                        ha="left", va="center", alpha=a)
                ax.text(6.3, y, f"{a1} μM", color=DIM, fontsize=14,
                        ha="center", va="center", alpha=a)
                ax.text(8.9, y, f"{a2a} μM", color=DIM, fontsize=14,
                        ha="center", va="center", alpha=a)
                ax.text(12.4, y, verdict, color=COMPOUND[key], fontsize=13,
                        ha="center", va="center", alpha=a)

            ax.text(8, 1.3, "No selectivity. Every one of them blocks both "
                            "receptors at once.",
                    color=INK, fontsize=15, ha="center", va="center",
                    alpha=fade(1.0, 0.0, 1.0, t) if n == 3 else 0.0)
            clip.add(fig)
        clip.hold(0.7)
    clip.hold(2.6)

    # --- 11. the occupancy number
    steps = round(0.9 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas(footer=DISCLAIMER)
        heading(ax, "What one coffee actually does", alpha=t)
        ax.text(8, 6.0, "blood caffeine after one cup ≈ 8–9 μM",
                color=DIM, fontsize=16, ha="center", va="center", alpha=t)
        ax.text(8, 5.2, "Kᵢ at both receptors ≈ 10 μM",
                color=DIM, fontsize=16, ha="center", va="center", alpha=t)
        ax.text(8, 3.8, "so roughly half your adenosine receptors are "
                        "occupied",
                color="#5AD7FF", fontsize=21, ha="center", va="center",
                alpha=t, fontweight="bold")
        ax.text(8, 2.7, "A1 and A2A alike", color=DIM, fontsize=15,
                ha="center", va="center", alpha=t)
        clip.add(fig)
    clip.hold(3.0)

    # --- 12. opposite signals
    steps = round(1.2 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas(footer=DISCLAIMER)
        heading(ax, "But blocking them does different things")

        draw_membrane(ax, 1.2, 14.8, 5.2, alpha=t)
        draw_receptor(ax, 4.6, 5.2, "#7FA7D8", "A1", alpha=t, scale=1.25)
        draw_receptor(ax, 11.4, 5.2, "#7FA7D8", "A2A", alpha=t, scale=1.25)

        ax.text(4.6, 3.3, "Gᵢ  ·  ↓ cAMP\nspread across "
                          "the brain",
                color=DIM, fontsize=13, ha="center", va="center", alpha=t,
                linespacing=1.6)
        ax.text(11.4, 3.3, "Gₛ  ·  ↑ cAMP\nconcentrated in "
                           "the striatum",
                color=DIM, fontsize=13, ha="center", va="center", alpha=t,
                linespacing=1.6)

        if t > 0.45:
            a = fade(1.0, 0.45, 1.0, t)
            ax.text(8, 1.5, "Blocking A2A in the striatum lifts dopamine "
                            "signalling — the basis of a real "
                            "Parkinson's drug class.",
                    color=INK, fontsize=13, ha="center", va="center", alpha=a)
        clip.add(fig)
    clip.hold(3.2)

    # --- 13. what the scores showed
    lines = [
        ("Statistically, the four score differently", "#5AE696",
         "p < 10⁻⁷ at both receptors,  η² > 0.98"),
        ("Chemically, the differences are too small", "#FFAA46",
         "spread 0.25–0.37 kcal/mol, below the 0.5 threshold"),
        ("And the ranking is inverted", "#FF7A7A",
         "Spearman ρ = −0.4 against measured affinities"),
    ]

    for n in range(3):
        steps = round(0.7 * FPS)
        for i in range(steps + 1):
            t = ease(i / steps)
            fig, ax = canvas()
            heading(ax, "What my docking found")
            for k, (head, colour, detail) in enumerate(lines):
                if k > n:
                    continue
                a = t if k == n else 1.0
                y = 6.3 - k * 1.7
                ax.add_patch(Circle((2.2, y), 0.16, facecolor=colour,
                                    edgecolor="none", alpha=a))
                ax.text(2.8, y, head, color=INK, fontsize=19,
                        ha="left", va="center", alpha=a)
                ax.text(2.8, y - 0.62, detail, color=DIM, fontsize=13,
                        ha="left", va="center", alpha=a)
            clip.add(fig)
        clip.hold(0.9)
    clip.hold(2.2)

    # --- 14. the conclusion
    steps = round(1.0 * FPS)
    for i in range(steps + 1):
        t = ease(i / steps)
        fig, ax = canvas()
        title_text(ax, [
            ("Docking found the right pose.", 30, INK, "normal"),
            ("It did not rank these four correctly.", 30, "#FFAA46", "bold"),
        ], alpha=t)
        ax.text(8, 2.9, "For small, weakly binding, closely related ligands,\n"
                        "docking scores are not a reliable measure of affinity.",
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
print("Schematic parts written to:")
print(f"  {PARTS}")
print()
print("Next: run assemble_video.py to join them around the molecular footage.")
