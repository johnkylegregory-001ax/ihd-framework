"""One reel: the films of visuals/ joined in order, each behind a title card.

The order and the cards are the list REEL below.  Every clip must be 1920 x 1080 at 30 frames a second, which is how the
scenes are rendered.  Left out on purpose: echo_well and well_wave, which show on a hole without spin what well_spin shows
on the remnant itself, and well_anatomy, which is a still.

Run with:  uv run python make_reel.py            (writes ihd_reel.mp4 and the cards in cards/)
"""

import subprocess
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).parent
ROOT = HERE.parent
FFMPEG = "/path/to/ihd-wrk/miniforge3/envs/ihd-paraview/bin/ffmpeg"
BG, INK, DIM, GOLD = "#07090f", "#e8ecf4", "#7f8aa3", "#ffd27a"
CARD_SECONDS, FADE, FPS, CRF = 3.2, 0.45, 30, 23

OPENING = ("Information Horizon Dynamics", "Black holes as the research computes them", "John Kyle Gregory  ·  October 2026")
CLOSING = ("Each film states what is computed, what is to scale and what is drawn.", "The scripts and their checks are in the repository, under visuals/.", "")
REEL = (("merger", "Two black holes become one", "A simulated merger scaled to GW250114, with the count of bits written on the horizons"),
        ("kerr_remnant", "The remnant", "Its horizon, its ergosphere and the orbits of trapped light, to scale"),
        ("kerr_shadow", "What a camera would see", "Light rays traced through the remnant's geometry, then the light its films would return"),
        ("well_spin", "Inside the well", "A pulse falls 105 bits to the films; they return copies, and an echo leaves 231 ms later"),
        ("spread", "How a deposit spreads", "A charge on the floor, seen from each film above it"),
        ("echo_data", "Looking for the echo", "The record of GW250114 against the echo one version of the model predicts"),
        ("evaporation", "Evaporation in levels", "The films leave as the sky cools; then the well loses one level each time the mass halves"),
        ("floor_history", "The energy floor", "The floor through cosmic history, and the moment its band is exactly one bit wide"))


def card(path, title, line, foot, number=None):
    fig = plt.figure(figsize=(16, 9), dpi=120, facecolor=BG)
    if number is not None:
        fig.text(0.5, 0.635, f"{number} of {len(REEL)}", color=DIM, fontsize=15, ha="center", family="DejaVu Sans")
    fig.text(0.5, 0.52 if number is not None else 0.55, title, color=INK, fontsize=40 if number is not None or len(title) < 40 else 23, weight="bold", ha="center", family="DejaVu Sans")
    fig.text(0.5, 0.425 if number is not None else 0.45, line, color=GOLD, fontsize=18 if number is not None else 20, ha="center", family="DejaVu Sans")
    fig.text(0.5, 0.36 if number is None else 0.07, foot, color=DIM, fontsize=15 if number is None else 12, ha="center", family="DejaVu Sans")
    fig.savefig(path, dpi=120, facecolor=BG)
    plt.close(fig)


if __name__ == "__main__":
    cards = HERE / "cards"
    cards.mkdir(exist_ok=True)
    stills, clips = [], []
    card(cards / "00_opening.png", *OPENING)
    stills.append(cards / "00_opening.png")
    for i, (name, title, line) in enumerate(REEL, start=1):
        clip = ROOT / name / f"{name}.mp4"
        assert clip.exists(), f"missing {clip}"
        card(cards / f"{i:02d}_{name}.png", title, line, "Information Horizon Dynamics", number=i)
        stills.append(cards / f"{i:02d}_{name}.png")
        clips.append(clip)
    card(cards / "99_closing.png", *CLOSING)
    # inputs in play order: opening, then card and clip in turn, then closing
    order = [("card", stills[0])] + [x for s, c in zip(stills[1:], clips) for x in (("card", s), ("clip", c))] + [("card", cards / "99_closing.png")]
    cmd, parts = [FFMPEG, "-y", "-loglevel", "error"], []
    n_card = int(CARD_SECONDS * FPS)
    for k, (kind, path) in enumerate(order):
        if kind == "card":
            cmd += ["-loop", "1", "-framerate", str(FPS), "-t", str(CARD_SECONDS), "-i", str(path)]
            parts.append(f"[{k}:v]scale=1920:1080,fps={FPS},format=yuv420p,setsar=1,fade=t=in:st=0:d={FADE},fade=t=out:st={CARD_SECONDS - FADE}:d={FADE}[v{k}]")
        else:
            cmd += ["-i", str(path)]
            parts.append(f"[{k}:v]scale=1920:1080,fps={FPS},format=yuv420p,setsar=1,fade=t=in:st=0:d=0.3[v{k}]")
    graph = ";".join(parts) + ";" + "".join(f"[v{k}]" for k in range(len(order))) + f"concat=n={len(order)}:v=1:a=0[out]"
    cmd += ["-filter_complex", graph, "-map", "[out]", "-c:v", "libx264", "-preset", "slow", "-crf", str(CRF), "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(HERE / "ihd_reel.mp4")]
    subprocess.run(cmd, check=True)
    probe = subprocess.run([FFMPEG.replace("ffmpeg", "ffprobe"), "-v", "error", "-show_entries", "format=duration,size", "-of", "csv=p=0", str(HERE / "ihd_reel.mp4")], capture_output=True, text=True)
    print("wrote ihd_reel.mp4:", probe.stdout.strip(), "(seconds, bytes)")
