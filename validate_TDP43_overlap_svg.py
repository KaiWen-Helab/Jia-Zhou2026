#!/usr/bin/env python3
"""Approximate SVG text collision and canvas-boundary validation at 72 dpi."""

from __future__ import annotations

import argparse
import json
import math
import re
import xml.etree.ElementTree as ET
from pathlib import Path

from PIL import ImageFont


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("svg", type=Path)
    parser.add_argument("--padding", type=float, default=0.25)
    return parser.parse_args()


def style_value(style: str, key: str, default: str = "") -> str:
    for item in style.split(";"):
        if ":" not in item:
            continue
        k, value = item.split(":", 1)
        if k.strip() == key:
            return value.strip()
    return default


def rotate_point(x: float, y: float, angle_deg: float) -> tuple[float, float]:
    angle = math.radians(angle_deg)
    return (
        x * math.cos(angle) - y * math.sin(angle),
        x * math.sin(angle) + y * math.cos(angle),
    )


def text_bbox(element: ET.Element, regular: ImageFont.FreeTypeFont, bold: ImageFont.FreeTypeFont):
    label = "".join(element.itertext())
    style = element.attrib.get("style", "")
    font = bold if style_value(style, "font-weight") == "bold" else regular
    local = font.getbbox(label, anchor="ls")
    anchor = element.attrib.get("text-anchor", "start")
    width = local[2] - local[0]
    shift_x = 0.0
    if anchor == "middle":
        shift_x = -width / 2
    elif anchor == "end":
        shift_x = -width
    corners = [
        (local[0] + shift_x, local[1]),
        (local[2] + shift_x, local[1]),
        (local[2] + shift_x, local[3]),
        (local[0] + shift_x, local[3]),
    ]
    transform = element.attrib.get("transform", "")
    if transform:
        match = re.search(
            r"translate\(([-+0-9.eE]+),\s*([-+0-9.eE]+)\)\s*rotate\(([-+0-9.eE]+)\)",
            transform,
        )
        if not match:
            raise ValueError(f"Unsupported text transform: {transform}")
        tx, ty, angle = map(float, match.groups())
        points = []
        for x, y in corners:
            rx, ry = rotate_point(x, y, angle)
            points.append((rx + tx, ry + ty))
    else:
        tx = float(element.attrib.get("x", 0))
        ty = float(element.attrib.get("y", 0))
        points = [(x + tx, y + ty) for x, y in corners]
    xs = [point[0] for point in points]
    ys = [point[1] for point in points]
    return label, (min(xs), min(ys), max(xs), max(ys))


def intersects(a, b, padding: float) -> bool:
    return not (
        a[2] + padding <= b[0]
        or b[2] + padding <= a[0]
        or a[3] + padding <= b[1]
        or b[3] + padding <= a[1]
    )


def main() -> None:
    args = parse_args()
    tree = ET.parse(args.svg)
    root = tree.getroot()
    view_box = [float(value) for value in root.attrib["viewBox"].split()]
    _, _, canvas_width, canvas_height = view_box
    regular = ImageFont.truetype("C:/Windows/Fonts/arial.ttf", 14)
    bold = ImageFont.truetype("C:/Windows/Fonts/arialbd.ttf", 14)
    text_nodes = [node for node in root.iter() if node.tag.endswith("text")]
    boxes = []
    for node in text_nodes:
        label, bbox = text_bbox(node, regular, bold)
        boxes.append({"label": label, "bbox": bbox})

    boundary = []
    for item in boxes:
        x0, y0, x1, y1 = item["bbox"]
        if x0 < 0 or y0 < 0 or x1 > canvas_width or y1 > canvas_height:
            boundary.append(item)

    collisions = []
    for i, first in enumerate(boxes):
        for second in boxes[i + 1 :]:
            if intersects(first["bbox"], second["bbox"], args.padding):
                collisions.append(
                    {
                        "first": first["label"],
                        "second": second["label"],
                        "first_bbox": first["bbox"],
                        "second_bbox": second["bbox"],
                    }
                )

    result = {
        "file": str(args.svg.resolve()),
        "canvas": [canvas_width, canvas_height],
        "text_count": len(boxes),
        "padding_points": args.padding,
        "boundary_conflict_count": len(boundary),
        "text_text_collision_count": len(collisions),
        "boundary_conflicts": boundary,
        "text_text_collisions": collisions,
    }
    print(json.dumps(result, indent=2))
    if boundary or collisions:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
