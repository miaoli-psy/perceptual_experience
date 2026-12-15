"""Export a single letter/digit patch from the main PsychoPy trials.

Edit the settings below and run this file, or use the command line:
    python generate_stimulus.py A 0.3
    python generate_stimulus.py 8 0.5 --experiment original --noise-type gray --seed 7

Requires Arial and Python packages numpy and fonttools. No PsychoPy window is needed.
"""

import argparse
import os
from pathlib import Path

import numpy as np
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.ttLib import TTFont


# ---- Edit these settings, then run the script ----
IDENTITY = "R"          # A B F G K P R Y or 2 3 4 5 6 7 8 9
NOISE_LEVEL = 0.6     # Experiment levels: 0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6
NOISE_TYPE = "binary"   # binary, gray, black
EXPERIMENT = "2tasks"   # 2tasks (3 degrees) or original (1.4 degrees)
SEED = 42               # Same seed = same noise pattern. None = fresh random seed.
OUTPUT_DIR = Path(__file__).resolve().parent / "stimuli"
ARIAL = Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts" / "arial.ttf"
# ------------------------------------------------

IDENTITIES = "ABFGKPRY23456789"
PATCH_DEG = {"2tasks": 3.0, "original": 1.4}
GRID = 32


def character_path(identity, patch_deg):
    """Scale all Arial outlines using one reference, preserving their relative sizes."""
    if not ARIAL.is_file():
        raise FileNotFoundError("Set ARIAL in generate_stimulus.py to your Arial.ttf file.")

    with TTFont(ARIAL) as font:
        cmap = font.getBestCmap()
        glyphs = font.getGlyphSet()
        glyph = glyphs[cmap[ord(identity)]]
        pen = SVGPathPen(glyphs)
        glyph.draw(pen)

        # TextStim.height is not the ink height. In the original experiment's
        # temp_screenshots/binary_noise/trial_006_3_noise0.0.png, the clean 3
        # spans approximately y=8.3..41.3 within a 48 px, 1.4 degree patch.
        # This reference already includes Stim.pos's +0.02 degree offset.
        ref = font["glyf"][cmap[ord("3")]]
        units_per_pixel = GRID * (1.4 / patch_deg) / 48
        scale = 33 * units_per_pixel / (ref.yMax - ref.yMin)
        baseline = GRID / 2 + (41.3 - 24) * units_per_pixel + ref.yMin * scale
        left = (GRID - glyph.width * scale) / 2
        transform = f"translate({left:.8f} {baseline:.8f}) scale({scale:.10f} {-scale:.10f})"
        return f'  <path id="target" fill="black" transform="{transform}" d="{pen.getCommands()}"/>'


def noise_checks(level, noise_type, seed):
    """Yield the selected checks, including white ones that cover the character."""
    # Match the two np.random.rand calls in Builder without changing global RNG state.
    rng = np.random.RandomState(seed)
    selected = rng.rand(GRID, GRID) < level
    y, x = np.ogrid[:GRID, :GRID]
    center = (GRID - 1) / 2
    selected &= (x - center) ** 2 + (y - center) ** 2 <= (GRID / 2) ** 2
    if noise_type == "binary":
        black = rng.rand(GRID, GRID) < 0.5
    for row, col in zip(*np.nonzero(selected)):
        if noise_type == "binary":
            color = "black" if black[row, col] else "white"
        else:
            color = noise_type
        yield col, row, color


def generate_stimulus(identity, noise_level, *, noise_type=NOISE_TYPE,
                      experiment=EXPERIMENT, seed=SEED, output=None):
    """Write a standalone vector SVG and return its path. Noise is a probability."""
    identity = str(identity).strip().upper()
    if len(identity) != 1 or identity not in IDENTITIES:
        raise ValueError(f"Choose one identity from {', '.join(IDENTITIES)}.")
    level = float(noise_level)
    if not 0 <= level <= 1:
        raise ValueError("Noise level must be between 0 and 1.")
    noise_type = noise_type.lower().replace("grey", "gray")
    if noise_type not in ("binary", "gray", "black"):
        raise ValueError("Choose binary, gray or black noise.")
    if experiment not in PATCH_DEG:
        raise ValueError("Choose 2tasks or original.")
    if seed is None:
        seed = int.from_bytes(os.urandom(4), "little")

    name = f"{identity}_{noise_type}_{level}_{experiment}_seed{seed}"
    path = Path(output) if output is not None else OUTPUT_DIR / f"{name}.svg"
    if path.suffix.lower() != ".svg":
        raise ValueError("Output filename must end in .svg.")

    # The noise background and opaque overlay use identical checks. Drawing
    # them once over the target produces the same result on white.
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="512" height="512" viewBox="0 0 {GRID} {GRID}">',
        f'  <title>{identity}, {noise_type} noise {level}, {experiment}, seed {seed}</title>',
        '  <rect id="background" width="100%" height="100%" fill="white"/>',
        character_path(identity, PATCH_DEG[experiment]),
        '  <g id="noise" shape-rendering="crispEdges">',
    ]
    for x, y, color in noise_checks(level, noise_type, seed):
        lines.append(f'    <rect x="{x}" y="{y}" width="1" height="1" fill="{color}"/>')
    lines.extend(["  </g>", "</svg>", ""])
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Export a PsychoPy letter/digit patch as SVG.")
    parser.add_argument("identity", nargs="?", default=IDENTITY, help="One of " + IDENTITIES)
    parser.add_argument("noise_level", nargs="?", type=float, default=NOISE_LEVEL, help="Probability from 0 to 1")
    parser.add_argument("--noise-type", default=NOISE_TYPE, help="binary, gray or black")
    parser.add_argument("--experiment", choices=PATCH_DEG, default=EXPERIMENT)
    parser.add_argument("--seed", type=int, default=SEED, help="Integer from 0 to 4294967295")
    parser.add_argument("-o", "--output", type=Path, help="Custom .svg path")
    args = parser.parse_args()
    try:
        print(generate_stimulus(**vars(args)))
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
