"""
H2 cinematic video.

Renders the four methylxanthines inside the A1 and A2A receptors
using your own docked poses, and encodes a single MP4.

Run from inside the H2_Docking folder:

    pymol -cq render_h2_video.py -- preview
    pymol -cq render_h2_video.py -- HD30

Modes:
    preview   960 x 540  @ 15 fps   (fast, use this first)
    HD30     1920 x 1080 @ 30 fps   (final, slower)
    HD60     1920 x 1080 @ 60 fps

Needs ffmpeg.exe in this folder (or on PATH) and Pillow for the
on-screen captions (pip install pillow).
"""

import csv
import io
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from pymol import cmd

try:
    from PIL import Image, ImageDraw, ImageEnhance, ImageFont
    HAVE_PIL = True
except ImportError:
    HAVE_PIL = False

# ---------------------------------------------------------------- settings

ROOT = Path.cwd()

CSV_FILE = ROOT / "05_results" / "h2_docking_scores.csv"
RECEPTOR_DIR = ROOT / "01_receptors"
RUN_DIR = ROOT / "04_docking_runs"
FIG_DIR = ROOT / "06_visuals" / "images"
MOVIE_DIR = ROOT / "06_visuals" / "movies"

RESULTS_CARD = FIG_DIR / "h2_scores_barchart.png"

RECEPTORS = ["A1", "A2A"]
COMPOUNDS = ["caffeine", "theophylline", "theobromine", "paraxanthine"]

# key pocket residues, UniProt numbering (matches the AlphaFold models)
ANCHORS = {
    "A1": {"asn": 254, "phe": 171},
    "A2A": {"asn": 253, "phe": 168},
}

COLOURS = {
    "caffeine": [0.15, 0.85, 1.00],
    "theophylline": [1.00, 0.62, 0.20],
    "theobromine": [0.25, 0.90, 0.55],
    "paraxanthine": [0.75, 0.52, 1.00],
}

# text colours for the caption overlay, brighter than the 3D colours
CAPTION_RGB = {
    "caffeine": (90, 215, 255),
    "theophylline": (255, 170, 70),
    "theobromine": (90, 230, 150),
    "paraxanthine": (195, 150, 255),
}

MODES = {
    "preview": (960, 540, 15),
    "fast": (1280, 720, 30),
    "HD30": (1920, 1080, 30),
    "HD60": (1920, 1080, 60),
}

# how far outside the pocket the ligand starts, and how long it takes
APPROACH_DISTANCE = 30.0   # Angstrom, far enough to start
                           # outside the helix bundle
APPROACH_TRANSPARENCY = 0.40   # see-through while it travels
# only the receptor within this distance of the ligand is drawn:
# ray tracing the whole transparent cartoon is what makes the
# render slow, and the far side of the protein is never in frame
CARTOON_RADIUS = 22
APPROACH_SECONDS = 2.2
FLYIN_SECONDS = 2.0
ORBIT_SECONDS = 1.4
ORBIT_DEGREES = 26
STILL_SECONDS = 5.5        # how long each finished pose sits
DISSOLVE_SECONDS = 0.6     # fade between one compound and the next

BACKGROUND = [0.05, 0.07, 0.12]
PROTEIN_COLOUR = [0.50, 0.66, 0.83]


# ---------------------------------------------------------------- ffmpeg

def find_ffmpeg():
    """
    Look for ffmpeg next to this script first, then on PATH.

    Installing ffmpeg through conda can break a Windows environment that
    already has PyMOL in it, so a standalone ffmpeg.exe dropped into the
    project folder is the safer route.
    """
    local = ROOT / ("ffmpeg.exe" if os.name == "nt" else "ffmpeg")
    if local.is_file():
        return str(local.resolve())
    return shutil.which("ffmpeg")


FFMPEG = find_ffmpeg()

if FFMPEG is None:
    print("Could not find ffmpeg.")
    print("Download a static Windows build, put ffmpeg.exe in this folder")
    print("next to vina.exe, and run this again.")
    cmd.quit(1)

print(f"Using ffmpeg: {FFMPEG}")

if not HAVE_PIL:
    print("Pillow not found: captions will be drawn in 3D instead, which")
    print("can overlap the molecule. Install with: pip install pillow")

# ---------------------------------------------------------------- mode

args = [a for a in sys.argv[1:] if not a.startswith("-")]
mode = args[0] if args else "preview"

if mode not in MODES:
    print(f"Unknown mode '{mode}'. Use: {', '.join(MODES)}")
    cmd.quit(1)

W, H, FPS = MODES[mode]
print(f"Mode {mode}: {W}x{H} @ {FPS} fps")

MOVIE_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- fonts


def load_font(size):
    """Find a usable TrueType font, falling back to PIL's built-in."""
    candidates = [
        r"C:\Windows\Fonts\segoeui.ttf",
        r"C:\Windows\Fonts\arial.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
    ]
    for path in candidates:
        if Path(path).is_file():
            try:
                return ImageFont.truetype(path, size)
            except Exception:
                continue
    return ImageFont.load_default()


if HAVE_PIL:
    FONT_TITLE = load_font(max(20, W // 34))
    FONT_SUB = load_font(max(14, W // 52))
    FONT_SMALL = load_font(max(12, W // 68))

# ---------------------------------------------------------------- pick poses

if not CSV_FILE.exists():
    print(f"Missing {CSV_FILE}. Run the docking first.")
    cmd.quit(1)

with CSV_FILE.open() as fh:
    runs = list(csv.DictReader(fh))

selected = {}

for receptor in RECEPTORS:
    for compound in COMPOUNDS:
        group = [r for r in runs
                 if r["receptor"] == receptor and r["compound"] == compound]

        if not group:
            print(f"No runs found for {compound} / {receptor}")
            cmd.quit(1)

        group.sort(key=lambda r: float(r["best_score"]))
        middle = group[len(group) // 2]

        seed = middle["seed"]
        pose = (RUN_DIR / receptor / compound
                / f"{compound}_{receptor}_seed{seed}.pdbqt")

        if not pose.exists():
            print(f"Missing pose file: {pose}")
            cmd.quit(1)

        selected[(receptor, compound)] = {
            "pose": pose,
            "seed": seed,
            "mean": sum(float(r["best_score"]) for r in group) / len(group),
        }

print(f"Selected {len(selected)} representative poses.")

# ---------------------------------------------------------------- encoder

work = Path(tempfile.mkdtemp(prefix="h2render_"))
molecular = work / "molecular.mp4"

encoder = subprocess.Popen(
    [FFMPEG, "-y", "-loglevel", "error",
     "-f", "image2pipe", "-framerate", str(FPS), "-vcodec", "png",
     "-i", "pipe:0",
     "-an", "-c:v", "libx264", "-preset", "fast", "-crf", "18",
     "-pix_fmt", "yuv420p", str(molecular)],
    stdin=subprocess.PIPE,
)

frame_path = work / "frame.png"
last_frame = None
frame_count = 0

# caption state, drawn onto each frame by the overlay
caption = {"receptor": "", "title": "", "subtitle": "", "colour": (255, 255, 255)}


def draw_overlay(raw):
    """Burn the receptor name and compound caption into the frame corners."""
    if not HAVE_PIL:
        return raw

    img = Image.open(io.BytesIO(raw)).convert("RGB")
    draw = ImageDraw.Draw(img)

    pad = max(18, W // 46)

    def text(xy, content, font, fill):
        x, y = xy
        draw.text((x + 2, y + 2), content, font=font, fill=(0, 0, 0))
        draw.text((x, y), content, font=font, fill=fill)

    if caption["receptor"]:
        text((pad, pad), caption["receptor"], FONT_SMALL, (150, 180, 210))

    bottom = H - pad
    if caption["subtitle"]:
        bbox = draw.textbbox((0, 0), caption["subtitle"], font=FONT_SUB)
        bottom -= bbox[3] - bbox[1] + max(6, H // 90)
        text((pad, bottom), caption["subtitle"], FONT_SUB, (205, 215, 230))

    if caption["title"]:
        bbox = draw.textbbox((0, 0), caption["title"], font=FONT_TITLE)
        bottom -= bbox[3] - bbox[1] + max(8, H // 70)
        text((pad, bottom), caption["title"], FONT_TITLE, caption["colour"])

    out = io.BytesIO()
    img.save(out, format="PNG")
    return out.getvalue()


def render_frame(save_as=None):
    """Ray-trace one frame and keep it, without sending it to ffmpeg yet."""
    global last_frame, frame_count

    frame_path.unlink(missing_ok=True)
    cmd.png(str(frame_path), width=W, height=H, ray=1, quiet=1)

    if not frame_path.is_file():
        raise RuntimeError("PyMOL failed to render a frame.")

    last_frame = draw_overlay(frame_path.read_bytes())
    frame_count += 1

    if save_as:
        (FIG_DIR / f"{save_as}.png").write_bytes(last_frame)


def frame(save_as=None):
    """Render one frame and send it straight out."""
    render_frame(save_as)
    encoder.stdin.write(last_frame)


def ramp(seconds, up):
    """
    Dim the held frame towards black, or bring it up from black.

    This re-uses the frame already traced, so a dissolve adds running time
    to the video without adding any rendering time.
    """
    if not HAVE_PIL or last_frame is None:
        return
    n = max(1, round(seconds * FPS))
    base = Image.open(io.BytesIO(last_frame)).convert("RGB")
    for i in range(n):
        k = (i + 1) / (n + 1)
        buf = io.BytesIO()
        ImageEnhance.Brightness(base).enhance(k if up else 1.0 - k).save(
            buf, format="PNG")
        encoder.stdin.write(buf.getvalue())


def fade_in(seconds, save_as=None):
    """Trace the next frame, then bring it up out of black."""
    render_frame(save_as)
    ramp(seconds, up=True)
    encoder.stdin.write(last_frame)


def fade_out(seconds):
    ramp(seconds, up=False)


def hold(seconds):
    """Repeat the last frame. Costs no rendering time."""
    for _ in range(round(seconds * FPS)):
        encoder.stdin.write(last_frame)


def orbit(seconds, degrees):
    n = round(seconds * FPS)
    for _ in range(n):
        cmd.turn("y", degrees / n)
        frame()


def smoothstep(t):
    return t * t * (3 - 2 * t)


# ---------------------------------------------------------------- styling

def setup():
    cmd.reinitialize()
    cmd.viewport(W, H)

    cmd.set_color("bg_dark", BACKGROUND)
    cmd.set_color("protein_blue", PROTEIN_COLOUR)

    for name, rgb in COLOURS.items():
        cmd.set_color(name, rgb)

    cmd.bg_color("bg_dark")

    cmd.set("orthoscopic", 1)
    cmd.set("ray_shadows", 0)
    cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 1)
    cmd.set("fog", 0)
    cmd.set("depth_cue", 0)

    # lighting: the earlier version rendered almost black
    cmd.set("ambient", 0.38)
    cmd.set("direct", 0.55)
    cmd.set("reflect", 0.45)
    cmd.set("specular", 0.25)
    cmd.set("shininess", 20)

    cmd.set("cartoon_fancy_helices", 0)
    cmd.set("stick_radius", 0.20)
    cmd.set("sphere_scale", 0.30)

    cmd.set("label_color", "yellow")
    cmd.set("label_size", max(17, W // 62))
    cmd.set("label_outline_color", "black")
    # offset labels off the atom, but not so far toward the camera that the
    # near clipping plane swallows them at close-up zoom
    cmd.set("label_position", (0, 1.7, 2.0))
    cmd.set("label_outline_color", "black")


def label(selection, text):
    if cmd.count_atoms(selection):
        cmd.label(f"first ({selection})", repr(text))


def load_receptor(receptor):
    cmd.load(str(RECEPTOR_DIR / f"{receptor}_AF.pdb"), "receptor")
    cmd.hide("everything", "receptor")
    cmd.remove("receptor and hydro")
    cmd.dss("receptor")
    cmd.show("cartoon", "receptor")
    cmd.color("protein_blue", "receptor")
    cmd.set("cartoon_transparency", 0.15, "receptor")


def load_pose(compound, path):
    cmd.delete("ligand")
    cmd.load(str(path), "ligand")
    cmd.remove("ligand and hydro")
    cmd.show("sticks", "ligand")
    cmd.show("spheres", "ligand")
    cmd.color(compound, "ligand")
    cmd.color("red", "ligand and elem O")
    cmd.color("skyblue", "ligand and elem N")


# ---------------------------------------------------------------- render

try:
    for receptor in RECEPTORS:
        asn = ANCHORS[receptor]["asn"]
        phe = ANCHORS[receptor]["phe"]
        pocket = f"receptor and resi {asn}+{phe}"

        setup()
        load_receptor(receptor)

        for compound in COMPOUNDS:
            info = selected[(receptor, compound)]

            cmd.hide("sticks", "receptor")
            cmd.label("receptor", "")
            # the previous compound left Asn and Phe light-coloured, which
            # shows through as pale patches in the cartoon
            cmd.color("protein_blue", "receptor")
            cmd.set("cartoon_transparency", 0.15, "receptor")

            load_pose(compound, info["pose"])

            # Evaluated now, while the ligand still sits in its docked
            # position, so the visible slab stays put while it flies in.
            cmd.hide("cartoon", "receptor")
            cmd.show("cartoon",
                     f"byres (receptor within {CARTOON_RADIUS} of ligand)")

            caption["receptor"] = f"{receptor} adenosine receptor"
            caption["title"] = compound.capitalize()
            caption["subtitle"] = "docked pose in the orthosteric pocket"
            caption["colour"] = CAPTION_RGB[compound]

            # Orient on the LIGAND so its ring faces the camera, then only
            # dolly in. Keeping one rotation for both shots means the view
            # interpolation below is a clean push, not a skewed tumble.
            cmd.orient("ligand")

            # Both camera positions are worked out now, while the ligand is
            # still in its docked place, so that moving it out for the
            # approach cannot shift the framing.
            cmd.zoom(f"ligand or ({pocket})", buffer=32)
            wide_view = list(cmd.get_view())
            cmd.zoom(f"ligand or ({pocket})", buffer=5, animate=0)
            close_view = list(cmd.get_view())
            cmd.set_view(tuple(wide_view))

            # Camera space, not model space: moving outward from the
            # protein centre is skewed by the disordered termini of an
            # AlphaFold model. In camera coordinates the ligand always
            # starts above and slightly left, where the frame is empty,
            # and descends into the pocket.
            away = [-APPROACH_DISTANCE * 0.40, APPROACH_DISTANCE * 0.82, 0.0]
            cmd.translate(away, object="ligand", camera=1)

            # --- the receptor on its own first, with nothing bound
            cmd.disable("ligand")
            caption["subtitle"] = "the empty orthosteric pocket"
            fade_in(DISSOLVE_SECONDS, f"{receptor}_{compound}_receptor")
            hold(1.8)

            # --- then the ligand arrives. This is a straight line drawn for
            # the viewer, not a computed binding path, so the caption says so.
            cmd.enable("ligand")
            cmd.set("cartoon_transparency", APPROACH_TRANSPARENCY, "receptor")
            caption["subtitle"] = "schematic approach, not a simulated path"

            steps = round(APPROACH_SECONDS * FPS)
            moved = 0.0
            for i in range(1, steps + 1):
                t = smoothstep(i / steps)
                step = t - moved
                moved = t
                cmd.translate([-c * step for c in away], object="ligand",
                              camera=1)
                frame()

            caption["subtitle"] = "docked pose in the orthosteric pocket"
            frame(f"{receptor}_{compound}_overview")
            hold(1.1)

            start = wide_view
            end = close_view
            cmd.set_view(tuple(start))

            cmd.show("sticks", pocket)
            # thicker, lighter side chains: the default was too thin to read
            cmd.set("stick_radius", 0.24, pocket)
            cmd.color("gray80", f"({pocket}) and elem C")
            cmd.color("red", f"({pocket}) and elem O")
            cmd.color("skyblue", f"({pocket}) and elem N")
            label(f"receptor and resi {asn} and name CA", f"Asn{asn}")
            label(f"receptor and resi {phe} and name CA", f"Phe{phe}")

            steps = round(FLYIN_SECONDS * FPS)
            for i in range(1, steps + 1):
                t = smoothstep(i / steps)
                view = [s + (e - s) * t for s, e in zip(start, end)]
                cmd.set_view(tuple(view))
                cmd.set("cartoon_transparency",
                        APPROACH_TRANSPARENCY + t * 0.20, "receptor")
                frame()

            caption["subtitle"] = (f"{info['mean']:.2f} kcal/mol   "
                                   f"mean of 10 seeds")

            frame(f"{receptor}_{compound}_pocket")
            hold(1.5)

            orbit(ORBIT_SECONDS, ORBIT_DEGREES)

            # the pose sits still long enough to be read and talked over,
            # then dissolves rather than cutting to the next compound
            hold(STILL_SECONDS)
            fade_out(DISSOLVE_SECONDS)

            print(f"  rendered {receptor} / {compound} "
                  f"({frame_count} frames so far)")

    encoder.stdin.close()
    if encoder.wait() != 0:
        raise RuntimeError("FFmpeg failed while encoding the molecular part.")

finally:
    if encoder.stdin and not encoder.stdin.closed:
        encoder.stdin.close()
    if encoder.poll() is None:
        encoder.terminate()
        encoder.wait()

print(f"Molecular section done: {frame_count} rendered frames.")

# ---------------------------------------------------------------- results card

final = MOVIE_DIR / f"H2_Cinematic_{mode}.mp4"

if RESULTS_CARD.exists():
    results = work / "results.mp4"

    subprocess.run(
        [FFMPEG, "-y", "-loglevel", "error",
         "-loop", "1", "-framerate", str(FPS), "-i", str(RESULTS_CARD),
         "-vf", (f"scale={W}:{H}:force_original_aspect_ratio=decrease,"
                 f"pad={W}:{H}:(ow-iw)/2:(oh-ih)/2:color=0x0D121F,"
                 f"format=yuv420p"),
         "-t", "7", "-an", "-c:v", "libx264", "-preset", "fast", "-crf", "18",
         str(results)],
        check=True,
    )

    playlist = work / "playlist.txt"
    playlist.write_text(
        f"file '{molecular.as_posix()}'\nfile '{results.as_posix()}'\n"
    )

    subprocess.run(
        [FFMPEG, "-y", "-loglevel", "error",
         "-f", "concat", "-safe", "0", "-i", str(playlist),
         "-c", "copy", "-movflags", "+faststart", str(final)],
        check=True,
    )
else:
    print(f"No results card at {RESULTS_CARD}, skipping that section.")
    final.write_bytes(molecular.read_bytes())

# ---------------------------------------------------------------- done

for leftover in work.glob("*"):
    leftover.unlink(missing_ok=True)
work.rmdir()

print()
print("VIDEO COMPLETED:")
print(f"  {final}")
print()
print("Stills also saved to 06_visuals/images/ for your slides.")

cmd.quit()
