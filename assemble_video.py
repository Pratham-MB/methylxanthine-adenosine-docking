"""
Join the schematic sections around the molecular footage.

Produces the finished video:

    intro  ->  docked poses + results card  ->  outro

Run from inside the H2_Docking folder, after render_h2_video.py and
make_schematics.py have both been run in the same mode:

    python assemble_video.py preview
    python assemble_video.py HD30
"""

import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path.cwd()
MOVIE_DIR = ROOT / "06_visuals" / "movies"
PARTS = MOVIE_DIR / "parts"

MODES = {
    "preview": (960, 540, 15),
    "fast": (1280, 720, 30),
    "HD30": (1920, 1080, 30),
    "HD60": (1920, 1080, 60),
}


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

# ---------------------------------------------------------------- inputs

pieces = [
    ("intro", PARTS / f"intro_{mode}.mp4"),
    ("molecular", MOVIE_DIR / f"H2_Cinematic_{mode}.mp4"),
    ("outro", PARTS / f"outro_{mode}.mp4"),
]

missing = [name for name, path in pieces if not path.exists()]
if missing:
    print("Missing pieces: " + ", ".join(missing))
    print()
    print("Run these first, in the same mode:")
    if "molecular" in missing:
        print(f"  pymol -cq render_h2_video.py -- {mode}")
    if "intro" in missing or "outro" in missing:
        print(f"  python make_schematics.py {mode}")
    raise SystemExit(1)


def find_ffprobe():
    """ffprobe is optional: it only makes the report nicer."""
    candidate = Path(FFMPEG).with_name(
        "ffprobe.exe" if os.name == "nt" else "ffprobe")
    if candidate.is_file():
        return str(candidate)
    return shutil.which("ffprobe")


FFPROBE = find_ffprobe()


def probe(path):
    if FFPROBE is None:
        return []
    try:
        out = subprocess.run(
            [FFPROBE, "-v", "error",
             "-select_streams", "v:0",
             "-show_entries", "stream=width,height,r_frame_rate",
             "-show_entries", "format=duration",
             "-of", "default=noprint_wrappers=1:nokey=1", str(path)],
            capture_output=True, text=True,
        )
        return out.stdout.strip().splitlines()
    except OSError:
        return []


print("Pieces found:")
for name, path in pieces:
    info = probe(path)
    detail = " ".join(info) if info else "(ffprobe unavailable)"
    print(f"  {name:<11} {path.name:<32} {detail}")

# ---------------------------------------------------------------- join

final = MOVIE_DIR / f"H2_Full_{mode}.mp4"
playlist = PARTS / f"playlist_{mode}.txt"
playlist.write_text(
    "".join(f"file '{path.as_posix()}'\n" for _, path in pieces)
)

print()
print("Joining without re-encoding...")

copy_join = subprocess.run(
    [FFMPEG, "-y", "-loglevel", "error",
     "-f", "concat", "-safe", "0", "-i", str(playlist),
     "-c", "copy", "-movflags", "+faststart", str(final)],
    capture_output=True, text=True,
)

if copy_join.returncode != 0 or not final.exists():
    # the pieces were encoded separately, so their parameters can differ
    # just enough that a stream copy will not join them cleanly
    print("  stream copy failed, re-encoding instead (slower but safe)")
    if copy_join.stderr.strip():
        print("  " + copy_join.stderr.strip().splitlines()[0])

    subprocess.run(
        [FFMPEG, "-y", "-loglevel", "error",
         "-f", "concat", "-safe", "0", "-i", str(playlist),
         "-vf", f"scale={W}:{H},fps={FPS},format=yuv420p",
         "-c:v", "libx264", "-preset", "medium", "-crf", "18",
         "-movflags", "+faststart", str(final)],
        check=True,
    )

playlist.unlink(missing_ok=True)

# ---------------------------------------------------------------- report

info = probe(final)
duration = info[-1] if info else "?"

print()
print("FINISHED VIDEO:")
print(f"  {final}")
try:
    print(f"  {float(duration):.1f} seconds, {W}x{H} @ {FPS} fps")
except (ValueError, TypeError):
    print(f"  {W}x{H} @ {FPS} fps")
print()
print("Order: context and sources -> docked poses -> results -> conclusion")
