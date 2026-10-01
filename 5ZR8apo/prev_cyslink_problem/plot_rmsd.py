#!/usr/bin/env python3
"""Plot a two-column GROMACS RMSD .xvg file and save SVG/PNG without extra deps."""
import argparse
import math
import os
import re
import struct
import zlib
from typing import Dict, Iterable, List, Tuple


FONT_5x7: Dict[str, Tuple[int, ...]] = {
    " ": (0, 0, 0, 0, 0, 0, 0),
    "0": (0b01110, 0b10001, 0b10011, 0b10101, 0b11001, 0b10001, 0b01110),
    "1": (0b00100, 0b01100, 0b00100, 0b00100, 0b00100, 0b00100, 0b01110),
    "2": (0b01110, 0b10001, 0b00001, 0b00110, 0b01000, 0b10000, 0b11111),
    "3": (0b11110, 0b00001, 0b00001, 0b01110, 0b00001, 0b00001, 0b11110),
    "4": (0b00010, 0b00110, 0b01010, 0b10010, 0b11111, 0b00010, 0b00010),
    "5": (0b11111, 0b10000, 0b11110, 0b00001, 0b00001, 0b10001, 0b01110),
    "6": (0b00110, 0b01000, 0b10000, 0b11110, 0b10001, 0b10001, 0b01110),
    "7": (0b11111, 0b00001, 0b00010, 0b00100, 0b01000, 0b01000, 0b01000),
    "8": (0b01110, 0b10001, 0b10001, 0b01110, 0b10001, 0b10001, 0b01110),
    "9": (0b01110, 0b10001, 0b10001, 0b01111, 0b00001, 0b00010, 0b01100),
    "A": (0b01110, 0b10001, 0b10001, 0b11111, 0b10001, 0b10001, 0b10001),
    "B": (0b11110, 0b10001, 0b10001, 0b11110, 0b10001, 0b10001, 0b11110),
    "C": (0b01110, 0b10001, 0b10000, 0b10000, 0b10000, 0b10001, 0b01110),
    "D": (0b11100, 0b10010, 0b10001, 0b10001, 0b10001, 0b10010, 0b11100),
    "E": (0b11111, 0b10000, 0b10000, 0b11110, 0b10000, 0b10000, 0b11111),
    "F": (0b11111, 0b10000, 0b10000, 0b11110, 0b10000, 0b10000, 0b10000),
    "G": (0b01110, 0b10001, 0b10000, 0b10111, 0b10001, 0b10001, 0b01110),
    "H": (0b10001, 0b10001, 0b10001, 0b11111, 0b10001, 0b10001, 0b10001),
    "I": (0b01110, 0b00100, 0b00100, 0b00100, 0b00100, 0b00100, 0b01110),
    "J": (0b00001, 0b00001, 0b00001, 0b00001, 0b10001, 0b10001, 0b01110),
    "K": (0b10001, 0b10010, 0b10100, 0b11000, 0b10100, 0b10010, 0b10001),
    "L": (0b10000, 0b10000, 0b10000, 0b10000, 0b10000, 0b10000, 0b11111),
    "M": (0b10001, 0b11011, 0b10101, 0b10101, 0b10001, 0b10001, 0b10001),
    "N": (0b10001, 0b10001, 0b11001, 0b10101, 0b10011, 0b10001, 0b10001),
    "O": (0b01110, 0b10001, 0b10001, 0b10001, 0b10001, 0b10001, 0b01110),
    "P": (0b11110, 0b10001, 0b10001, 0b11110, 0b10000, 0b10000, 0b10000),
    "Q": (0b01110, 0b10001, 0b10001, 0b10001, 0b10101, 0b10010, 0b01101),
    "R": (0b11110, 0b10001, 0b10001, 0b11110, 0b10100, 0b10010, 0b10001),
    "S": (0b01111, 0b10000, 0b10000, 0b01110, 0b00001, 0b00001, 0b11110),
    "T": (0b11111, 0b00100, 0b00100, 0b00100, 0b00100, 0b00100, 0b00100),
    "U": (0b10001, 0b10001, 0b10001, 0b10001, 0b10001, 0b10001, 0b01110),
    "V": (0b10001, 0b10001, 0b10001, 0b10001, 0b01010, 0b01010, 0b00100),
    "W": (0b10001, 0b10001, 0b10001, 0b10101, 0b10101, 0b11011, 0b10001),
    "X": (0b10001, 0b01010, 0b00100, 0b00100, 0b00100, 0b01010, 0b10001),
    "Y": (0b10001, 0b10001, 0b01010, 0b00100, 0b00100, 0b00100, 0b00100),
    "Z": (0b11111, 0b00001, 0b00010, 0b00100, 0b01000, 0b10000, 0b11111),
    ".": (0b00000, 0b00000, 0b00000, 0b00000, 0b00000, 0b01100, 0b01100),
    "-": (0b00000, 0b00000, 0b00000, 0b01110, 0b00000, 0b00000, 0b00000),
    "+": (0b00000, 0b00100, 0b00100, 0b11111, 0b00100, 0b00100, 0b00000),
    "(": (0b00010, 0b00100, 0b01000, 0b01000, 0b01000, 0b00100, 0b00010),
    ")": (0b01000, 0b00100, 0b00010, 0b00010, 0b00010, 0b00100, 0b01000),
    "/": (0b00001, 0b00010, 0b00100, 0b01000, 0b10000, 0b00000, 0b00000),
    "?": (0b01110, 0b10001, 0b00001, 0b00010, 0b00100, 0b00000, 0b00100),
    ":": (0b00000, 0b01100, 0b01100, 0b00000, 0b01100, 0b01100, 0b00000),
}


class Canvas:
    """Simple RGB canvas with basic drawing primitives."""

    def __init__(self, width: int, height: int, background: Tuple[int, int, int]):
        self.width = width
        self.height = height
        self.data = bytearray(bytes(background) * (width * height))

    def set_pixel(self, x: int, y: int, color: Tuple[int, int, int]) -> None:
        if 0 <= x < self.width and 0 <= y < self.height:
            idx = (y * self.width + x) * 3
            self.data[idx : idx + 3] = bytes(color)

    def draw_line(
        self, x0: float, y0: float, x1: float, y1: float, color: Tuple[int, int, int], thickness: int = 1
    ) -> None:
        x0_i = int(round(x0))
        y0_i = int(round(y0))
        x1_i = int(round(x1))
        y1_i = int(round(y1))
        dx = abs(x1_i - x0_i)
        dy = abs(y1_i - y0_i)
        sx = 1 if x0_i < x1_i else -1
        sy = 1 if y0_i < y1_i else -1
        err = dx - dy

        while True:
            for tx in range(-(thickness // 2), thickness // 2 + 1):
                for ty in range(-(thickness // 2), thickness // 2 + 1):
                    self.set_pixel(x0_i + tx, y0_i + ty, color)
            if x0_i == x1_i and y0_i == y1_i:
                break
            e2 = err * 2
            if e2 > -dy:
                err -= dy
                x0_i += sx
            if e2 < dx:
                err += dx
                y0_i += sy

    def draw_polyline(self, points: Iterable[Tuple[float, float]], color: Tuple[int, int, int], thickness: int = 1) -> None:
        iterator = iter(points)
        try:
            prev = next(iterator)
        except StopIteration:
            return
        for current in iterator:
            self.draw_line(prev[0], prev[1], current[0], current[1], color, thickness=thickness)
            prev = current


def draw_char(canvas: Canvas, x: int, y: int, ch: str, color: Tuple[int, int, int], scale: int = 2) -> None:
    glyph = FONT_5x7.get(ch.upper(), FONT_5x7.get("?", (0,) * 7))
    for row, bits in enumerate(glyph):
        for col in range(5):
            if bits & (1 << (4 - col)):
                for dy in range(scale):
                    for dx in range(scale):
                        canvas.set_pixel(x + col * scale + dx, y + row * scale + dy, color)


def draw_text(
    canvas: Canvas,
    x: int,
    y: int,
    text: str,
    color: Tuple[int, int, int],
    scale: int = 2,
    align: str = "left",
) -> None:
    if not text:
        return
    advance = 6 * scale
    width = advance * len(text) - scale
    if align == "center":
        x -= width // 2
    elif align == "right":
        x -= width
    cursor_x = x
    for ch in text:
        draw_char(canvas, cursor_x, y, ch, color, scale=scale)
        cursor_x += advance


def draw_text_vertical(
    canvas: Canvas,
    x: int,
    y: int,
    text: str,
    color: Tuple[int, int, int],
    scale: int = 2,
    align: str = "center",
) -> None:
    if not text:
        return
    line_height = 8 * scale
    height = line_height * len(text) - scale
    if align == "center":
        y -= height // 2
    elif align == "bottom":
        y -= height
    cursor_y = y
    for ch in text:
        draw_char(canvas, x, cursor_y, ch, color, scale=scale)
        cursor_y += line_height


def write_png(path: str, width: int, height: int, data: bytearray) -> None:
    """Write raw RGB data (row-major) to a PNG file."""
    raw = bytearray()
    stride = width * 3
    for row in range(height):
        raw.append(0)  # no filter
        start = row * stride
        raw.extend(data[start : start + stride])
    compressed = zlib.compress(bytes(raw))

    def chunk(tag: bytes, chunk_data: bytes) -> bytes:
        return (
            struct.pack("!I", len(chunk_data))
            + tag
            + chunk_data
            + struct.pack("!I", zlib.crc32(tag + chunk_data) & 0xFFFFFFFF)
        )

    with open(path, "wb") as handle:
        handle.write(b"\x89PNG\r\n\x1a\n")
        handle.write(
            chunk(
                b"IHDR",
                struct.pack("!IIBBBBB", width, height, 8, 2, 0, 0, 0),
            )
        )
        handle.write(chunk(b"IDAT", compressed))
        handle.write(chunk(b"IEND", b""))


def parse_xvg(path: str) -> Tuple[List[str], List[float], List[float]]:
    """Return header metadata (list[str]) and numeric data as (xs, ys)."""
    header: List[str] = []
    xs: List[float] = []
    ys: List[float] = []
    with open(path, "r", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith("#") or line.startswith("@"):
                header.append(line)
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            try:
                x = float(parts[0])
                y = float(parts[1])
            except ValueError:
                continue
            xs.append(x)
            ys.append(y)
    if not xs:
        raise ValueError(f"No numeric data found in {path}")
    return header, xs, ys


def extract_labels(header: Iterable[str]) -> Tuple[str, str, str]:
    """Extract axis labels and title from XVG header lines."""
    xlabel = "Time"
    ylabel = "RMSD"
    title = None
    pattern = re.compile(r'"([^"]+)"')
    for line in header:
        lowered = line.lower()
        match = pattern.search(line)
        if not match:
            continue
        text = match.group(1)
        if "xaxis" in lowered and "label" in lowered:
            xlabel = text
        elif "yaxis" in lowered and "label" in lowered:
            ylabel = text
        elif "title" in lowered:
            title = text
    return xlabel, ylabel, title


def nice_ticks(min_val: float, max_val: float, target_count: int = 5) -> List[float]:
    """Return tick positions covering min..max with human-friendly spacing."""
    if math.isclose(min_val, max_val):
        return [min_val]
    span = max_val - min_val
    rough_step = span / max(target_count - 1, 1)
    exponent = math.floor(math.log10(rough_step))
    fraction = rough_step / (10**exponent)
    if fraction < 1.5:
        nice_fraction = 1.0
    elif fraction < 3.0:
        nice_fraction = 2.0
    elif fraction < 7.0:
        nice_fraction = 5.0
    else:
        nice_fraction = 10.0
    step = nice_fraction * (10**exponent)
    start = math.floor(min_val / step) * step
    end = math.ceil(max_val / step) * step
    ticks = []
    value = start
    # add small epsilon to avoid floating drift
    epsilon = step * 0.001
    while value <= end + epsilon:
        ticks.append(value)
        value += step
    return ticks


def format_tick(value: float) -> str:
    """Format tick value without excessive trailing zeros."""
    if math.isclose(value, 0.0, abs_tol=1e-10):
        value = 0.0
    if abs(value) >= 100 or abs(value) < 0.01:
        return f"{value:.2e}"
    # trim trailing zeros
    return f"{value:.4f}".rstrip("0").rstrip(".")


def step_positions(min_val: float, max_val: float, step: float) -> List[float]:
    """Return positions separated by `step` that overlap the interval [min, max]."""
    if step <= 0:
        return []
    epsilon = step * 0.001
    start = math.floor((min_val - epsilon) / step) * step
    positions = []
    value = start
    while value < min_val - epsilon:
        value += step
    while value <= max_val + epsilon:
        positions.append(value)
        value += step
    return positions


def build_svg(
    xs: List[float],
    ys: List[float],
    xlabel: str,
    title: str,
    out_path: str,
) -> None:
    """Render a simple SVG line plot."""
    width = 1000
    height = 420
    margin_left = 80
    margin_right = 20
    margin_top = 40
    margin_bottom = 60
    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom

    x_min = min(xs)
    x_max = max(xs)
    y_min = min(ys)
    y_max = max(ys)

    if math.isclose(x_max, x_min):
        x_max = x_min + 1.0
    if math.isclose(y_max, y_min):
        y_max = y_min + 1.0

    def map_x(val: float) -> float:
        return margin_left + (val - x_min) / (x_max - x_min) * plot_width

    def map_y(val: float) -> float:
        return margin_top + plot_height - (val - y_min) / (y_max - y_min) * plot_height

    x_grid = step_positions(x_min, x_max, 10.0)
    x_ticks = step_positions(x_min, x_max, 20.0)
    if not x_ticks:
        x_ticks = nice_ticks(x_min, x_max)

    y_ticks = nice_ticks(y_min, y_max)

    polyline_points = " ".join(f"{map_x(x):.2f},{map_y(y):.2f}" for x, y in zip(xs, ys))

    svg_parts = [
        '<?xml version="1.0" encoding="UTF-8" standalone="no"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<style>text{font-family:Arial,Helvetica,sans-serif;font-size:14px;fill:#222} .title{font-size:18px;font-weight:bold}</style>',
    ]

    if title:
        svg_parts.append(
            f'<text class="title" x="{width/2:.1f}" y="{margin_top/2:.1f}" text-anchor="middle">{title}</text>'
        )

    # axes
    svg_parts.append(
        f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{height - margin_bottom}" stroke="#000" stroke-width="1.5"/>'
    )
    svg_parts.append(
        f'<line x1="{margin_left}" y1="{height - margin_bottom}" x2="{width - margin_right}" y2="{height - margin_bottom}" stroke="#000" stroke-width="1.5"/>'
    )

    # grid and ticks
    for xpos_val in x_grid:
        xpos = map_x(xpos_val)
        svg_parts.append(
            f'<line x1="{xpos:.2f}" y1="{margin_top}" x2="{xpos:.2f}" y2="{height - margin_bottom}" stroke="#ccc" stroke-width="1" />'
        )
    for xtick in x_ticks:
        xpos = map_x(xtick)
        svg_parts.append(
            f'<line x1="{xpos:.2f}" y1="{height - margin_bottom}" x2="{xpos:.2f}" y2="{height - margin_bottom + 6}" stroke="#000" stroke-width="1.5" />'
        )
        svg_parts.append(
            f'<text x="{xpos:.2f}" y="{height - margin_bottom + 24}" text-anchor="middle">{format_tick(xtick)}</text>'
        )

    for ytick in y_ticks:
        ypos = map_y(ytick)
        svg_parts.append(
            f'<line x1="{margin_left}" y1="{ypos:.2f}" x2="{width - margin_right}" y2="{ypos:.2f}" stroke="#ccc" stroke-width="1" />'
        )
        svg_parts.append(
            f'<line x1="{margin_left - 6}" y1="{ypos:.2f}" x2="{margin_left}" y2="{ypos:.2f}" stroke="#000" stroke-width="1.5" />'
        )
        svg_parts.append(
            f'<text x="{margin_left - 10}" y="{ypos + 4:.2f}" text-anchor="end">{format_tick(ytick)}</text>'
        )

    # Angstrom axis label
    svg_parts.append(
        f'<text x="{margin_left - 50}" y="{margin_top + plot_height/2:.1f}" text-anchor="middle" transform="rotate(-90 {margin_left - 50},{margin_top + plot_height/2:.1f})">Angstrom</text>'
    )
    svg_parts.append(
        f'<text x="{margin_left + plot_width/2:.1f}" y="{height - margin_bottom + 45}" text-anchor="middle">{xlabel}</text>'
    )

    svg_parts.append(
        f'<polyline fill="none" stroke="#1565C0" stroke-width="2" points="{polyline_points}"/>'
    )

    svg_parts.append("</svg>")

    with open(out_path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(svg_parts))


def build_png(
    xs: List[float],
    ys: List[float],
    xlabel: str,
    title: str,
    out_path: str,
) -> None:
    """Render a simple PNG line plot using the lightweight canvas."""
    width = 1000
    height = 420
    margin_left = 80
    margin_right = 20
    margin_top = 40
    margin_bottom = 70
    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom

    x_min = min(xs)
    x_max = max(xs)
    y_min = min(ys)
    y_max = max(ys)

    if math.isclose(x_max, x_min):
        x_max = x_min + 1.0
    if math.isclose(y_max, y_min):
        y_max = y_min + 1.0

    def map_x(val: float) -> float:
        return margin_left + (val - x_min) / (x_max - x_min) * plot_width

    def map_y(val: float) -> float:
        return margin_top + plot_height - (val - y_min) / (y_max - y_min) * plot_height

    x_grid = step_positions(x_min, x_max, 10.0)
    x_ticks = step_positions(x_min, x_max, 20.0)
    if not x_ticks:
        x_ticks = nice_ticks(x_min, x_max)
    y_ticks = nice_ticks(y_min, y_max)

    canvas = Canvas(width, height, (255, 255, 255))

    # grid lines
    for grid_val in x_grid:
        xpos = map_x(grid_val)
        canvas.draw_line(xpos, margin_top, xpos, margin_top + plot_height, (220, 220, 220))
    for ytick in y_ticks:
        ypos = map_y(ytick)
        canvas.draw_line(margin_left, ypos, margin_left + plot_width, ypos, (220, 220, 220))

    axis_color = (0, 0, 0)

    # axes
    canvas.draw_line(
        margin_left,
        margin_top,
        margin_left,
        margin_top + plot_height,
        axis_color,
        thickness=2,
    )
    canvas.draw_line(
        margin_left,
        margin_top + plot_height,
        margin_left + plot_width,
        margin_top + plot_height,
        axis_color,
        thickness=2,
    )

    # ticks and labels
    tick_color = (0, 0, 0)
    label_color = (34, 34, 34)
    for xtick in x_ticks:
        xpos = map_x(xtick)
        canvas.draw_line(
            xpos,
            margin_top + plot_height,
            xpos,
            margin_top + plot_height + 6,
            tick_color,
        )
        text = format_tick(xtick).upper()
        draw_text(
            canvas,
            int(round(xpos)),
            margin_top + plot_height + 10,
            text,
            label_color,
            scale=2,
            align="center",
        )
    for ytick in y_ticks:
        ypos = map_y(ytick)
        canvas.draw_line(
            margin_left - 6,
            ypos,
            margin_left,
            ypos,
            tick_color,
        )
        text = format_tick(ytick).upper()
        draw_text(
            canvas,
            margin_left - 10,
            int(round(ypos)) - 7 * 2 // 2,
            text,
            label_color,
            scale=2,
            align="right",
        )

    # axis labels
    draw_text(
        canvas,
        margin_left + plot_width // 2,
        margin_top + plot_height + 40,
        xlabel.upper(),
        label_color,
        scale=2,
        align="center",
    )
    draw_text_vertical(
        canvas,
        margin_left - 55,
        margin_top + plot_height // 2,
        "ANGSTROM",
        label_color,
        scale=2,
        align="center",
    )

    if title:
        draw_text(
            canvas,
            width // 2,
            margin_top - 28,
            title.upper(),
            label_color,
            scale=2,
            align="center",
        )

    points = [(map_x(x_val), map_y(y_val)) for x_val, y_val in zip(xs, ys)]
    canvas.draw_polyline(points, (21, 101, 192), thickness=2)

    write_png(out_path, width, height, canvas.data)


def main():
    parser = argparse.ArgumentParser(
        description="Plot RMSD from a GROMACS .xvg file with Angstrom Y axis."
    )
    parser.add_argument(
        "xvg",
        nargs="?",
        default="rmsd_L3loop.xvg",
        help="Input .xvg file (default: rmsd_L3loop.xvg)",
    )
    parser.add_argument(
        "--out",
        "-o",
        default=None,
        help="Output PNG file path (default: <input_basename>_rmsd.png)",
    )
    parser.add_argument(
        "--svg",
        action="store_true",
        help="Also save an SVG alongside the PNG output.",
    )
    args = parser.parse_args()

    xvg_path = args.xvg
    if not os.path.isabs(xvg_path):
        xvg_path = os.path.join(os.getcwd(), xvg_path)
    if not os.path.exists(xvg_path):
        raise FileNotFoundError(f"Input file not found: {xvg_path}")

    header, xs, ys_nm = parse_xvg(xvg_path)
    xlabel, _, title = extract_labels(header)

    # Convert nm to Angstrom (1 nm = 10 Angstrom)
    ys_ang = [value * 10.0 for value in ys_nm]

    base_root = None
    if args.out:
        out_png = args.out
        if out_png.lower().endswith(".png"):
            base_root = os.path.splitext(out_png)[0]
        else:
            base_root = out_png
            out_png = out_png + ".png"
    else:
        base_root = os.path.splitext(xvg_path)[0] + "_rmsd"
        out_png = base_root + ".png"

    build_png(xs, ys_ang, xlabel, title or "RMSD", out_png)
    outputs = [out_png]

    if args.svg:
        out_svg = base_root + ".svg"
        build_svg(xs, ys_ang, xlabel, title or "RMSD", out_svg)
        outputs.append(out_svg)

    for path in outputs:
        print(f"Saved RMSD plot to {path}")


if __name__ == "__main__":
    main()
