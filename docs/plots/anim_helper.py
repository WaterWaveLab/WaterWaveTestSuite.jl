# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Reusable house-style GIF encoder helper for WaterWaveLab tutorial animations.

Renders matplotlib frames with fixed canvas geometry on warm house-style paper
(#FBF9F4), quantizes with a shared global palette (crisp, zero-flicker text and
lines), and optimizes losslessly with gifsicle when installed.
"""
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np
from PIL import Image


def fig_to_rgb(fig):
    """Rasterize a matplotlib Figure to a contiguous uint8 RGB array (fixed size)."""
    fig.canvas.draw()
    buf = np.asarray(fig.canvas.buffer_rgba())
    return np.ascontiguousarray(buf[:, :, :3])


def save_gif(frames, path, fps=16, end_hold_ms=0, max_colors=64, dither=False,
             keep_background=False):
    """Save a sequence of uint8 RGB arrays as an optimized looping house-style GIF.

    Parameters
    ----------
    frames : list[np.ndarray]
        Sequence of equal-shape (H, W, 3) uint8 RGB arrays.
    path : str | Path
        Destination `.gif` file path.
    fps : int | float
        Frame rate in frames per second (typical: 15-20).
    end_hold_ms : int
        Extra dwell time in milliseconds on the final frame for non-periodic evolutions
        (use 0 for seamless periodic wave loops).
    max_colors : int
        Palette size (48-64 for 1D curves, 96-128 for 2D contour/field plots).
    dither : bool
        Enable Bayer/Sierra dithering (False for crisp 1D line art, True for smooth 2D colormaps).
    keep_background : bool
        Preserve the exact RGB of a uniform canvas sampled at the top left.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not frames:
        raise ValueError("save_gif requires at least one frame")
    base_ms = max(20, int(round(1000.0 / fps)))
    durations = [base_ms] * len(frames)
    if end_hold_ms > 0:
        durations[-1] = base_ms + int(end_hold_ms)

    # Build one shared global palette from evenly spaced sample frames to eliminate flicker.
    step = max(1, len(frames) // 12)
    samples = frames[::step]
    if samples[-1] is not frames[-1]:
        samples.append(frames[-1])
    h, w, _ = frames[0].shape
    strip = Image.fromarray(np.vstack(samples), mode="RGB")
    palette_img = strip.quantize(
        colors=max_colors,
        method=Image.Quantize.MEDIANCUT,
        dither=Image.Dither.NONE,
    )
    dither_mode = Image.Dither.FLOYDSTEINBERG if dither else Image.Dither.NONE
    paletted = [
        Image.fromarray(fr, mode="RGB").quantize(palette=palette_img, dither=dither_mode)
        for fr in frames
    ]

    if keep_background:
        # Median cut can average the paper with neighbouring antialiased pixels.
        palette = paletted[0].getpalette()
        offset = 3 * paletted[0].getpixel((0, 0))
        palette[offset:offset+3] = frames[0][0, 0].tolist()
        for frame in paletted:
            frame.putpalette(palette)

    with tempfile.TemporaryDirectory() as tmp:
        raw_gif = Path(tmp) / "raw.gif"
        paletted[0].save(
            raw_gif,
            save_all=True,
            append_images=paletted[1:],
            duration=durations,
            loop=0,
            optimize=False,
            disposal=2,
        )
        gifsicle = shutil.which("gifsicle")
        if gifsicle:
            opt_gif = Path(tmp) / "opt.gif"
            cmd = [gifsicle, "-O3", "--no-warnings", str(raw_gif), "-o", str(opt_gif)]
            res = subprocess.run(cmd, capture_output=True)
            if res.returncode == 0 and opt_gif.exists():
                # Only apply mild lossy compression if still heavy (> 500 KB).
                if opt_gif.stat().st_size > 500_000:
                    lossy_gif = Path(tmp) / "lossy.gif"
                    res2 = subprocess.run(
                        [gifsicle, "-O3", "--lossy=25", "--no-warnings", str(raw_gif), "-o", str(lossy_gif)],
                        capture_output=True,
                    )
                    if res2.returncode == 0 and lossy_gif.exists() and lossy_gif.stat().st_size < opt_gif.stat().st_size:
                        opt_gif = lossy_gif
                shutil.copy2(opt_gif, path)
                return path
        shutil.copy2(raw_gif, path)
        return path


def draw_sequence(key, description, data, selected, draw, stamp, xlabel, ylabel,
                  *, periodic=False, height=2.3):
    """Draw each still and its corresponding GIF frame with the same renderer and limits."""
    from style import docs, hs, plt, save

    def check(fig):
        problems = hs.check_overlaps(fig)
        if problems:
            raise ValueError((key, problems))

    if not 36 <= len(data) <= 56 or len(selected) != 3:
        raise ValueError(f"Check the frame selection for {key}")
    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(hs.WIDTH, height))
    for ax, i in zip(axes, selected):
        draw(ax, data[i])
        ax.set_title(stamp(data[i]), loc="center", fontsize=10, pad=5)
    axes[0].set_ylabel(ylabel)
    axes[1].set_xlabel(xlabel)
    handles, labels = axes[0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc="outside upper center", ncol=len(handles))
    check(fig)
    save(fig, key, description)

    frames = []
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 3.15), dpi=150, layout="none")
    fig.patch.set_facecolor(hs.PAPER)
    fig.subplots_adjust(left=.155, bottom=.205, top=.815, right=.96)
    for i, frame in enumerate(data):
        ax.clear()
        ax.set_facecolor(hs.PAPER)
        draw(ax, frame)
        ax.set(xlabel=xlabel, ylabel=ylabel)
        # Reserve a strip above the data for the key and the changing parameter.
        if handles:
            ax.legend(loc="center left", bbox_to_anchor=(.07, .91), bbox_transform=fig.transFigure,
                      ncol=len(handles), borderaxespad=0, fontsize=9.5)
        label = ax.text(.945, .91, stamp(frame), transform=fig.transFigure,
                        va="center", ha="right", color=hs.INK, fontsize=10,
                        bbox=dict(boxstyle="round,pad=.29", fc=hs.PAPER, ec=hs.MIST, lw=.8))
        check(fig)
        renderer = fig.canvas.get_renderer()
        for box in (ax.get_tightbbox(renderer), label.get_bbox_patch().get_window_extent(renderer)):
            if not fig.bbox.contains(*box.min) or not fig.bbox.contains(*box.max):
                raise ValueError(f"{key} frame {i} extends beyond the canvas")
        limits = ax.get_xlim(), ax.get_ylim()
        if i and limits != fixed:
            raise ValueError(f"Changing scale in {key} frame {i}")
        fixed = limits
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    path = save_gif(frames, docs / "figures" / (key + ".gif"), fps=16,
                    end_hold_ms=0 if periodic else 500, max_colors=64, dither=False)
    if path.stat().st_size >= 650_000:
        raise ValueError(f"{path} exceeds the size limit")
    print(f"{key}: {len(frames)} frames, {path.stat().st_size:,} bytes")
