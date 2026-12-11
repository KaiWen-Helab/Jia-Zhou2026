#!/usr/bin/env python3
"""Build an A4 portrait vector layout from the TDP43 heatmap and STRING/KEGG network.

The script changes only layout and graphical geometry. It preserves the heatmap
SVG, the 41 network nodes, all 54 network edges, disease categories, labels,
and edge-weight styling.
"""

from __future__ import annotations

import copy
import math
import re
import xml.etree.ElementTree as ET
from pathlib import Path


SVG = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG)

HEATMAP_SOURCE = Path(
    r"\\192.168.202.66\1\Zhou Zi-Yue\Zhou Zi-Yue 2026.3\SD3D subcellular proteomics project-collaborated with JZR\proteomics data\20260629-subcellular-proteomics-reanalysis\outputs\TDP43_overlap_partition_heatmap_full_224x168mm.svg"
)
NETWORK_SOURCE = Path(
    r"C:\Users\admin\AppData\Local\Temp\STRING_KEGG_network_uniform_nodes_centered_spaced_edges_280x120mm (1).svg"
)
OUTPUT_DIR = HEATMAP_SOURCE.parent
COMPACT_NETWORK_SVG = OUTPUT_DIR / "STRING_KEGG_network_compact_for_A4_194x110mm.svg"
A4_SVG = OUTPUT_DIR / "TDP43_heatmap_STRING_network_A4_portrait.svg"


def qname(tag: str) -> str:
    return f"{{{SVG}}}{tag}"


def parse_style(style: str) -> dict[str, str]:
    result: dict[str, str] = {}
    for item in style.split(";"):
        if ":" in item:
            key, value = item.split(":", 1)
            result[key.strip()] = value.strip()
    return result


def fmt(value: float) -> str:
    return f"{value:.3f}".rstrip("0").rstrip(".")


def build_compact_network() -> tuple[ET.Element, dict[str, object]]:
    root = ET.parse(NETWORK_SOURCE).getroot()

    nodes: list[dict[str, object]] = []
    for circle in root.findall(qname("circle")):
        gene = circle.get("data-gene")
        if not gene:
            continue
        cls = circle.get("class", "")
        category = {"st26": "cns", "st15": "disease", "st17": "unassociated"}[cls]
        nodes.append(
            {
                "gene": gene,
                "category": category,
                "x0": float(circle.get("cx", "0")),
                "y0": float(circle.get("cy", "0")),
            }
        )

    by_old_position = {
        (round(float(node["x0"]), 3), round(float(node["y0"]), 3)): str(node["gene"])
        for node in nodes
    }
    edges: list[dict[str, object]] = []
    for polyline in root.findall(qname("polyline")):
        values = [float(x) for x in re.split(r"[ ,]+", polyline.get("points", "").strip()) if x]
        if len(values) != 4:
            continue
        first = (round(values[0], 3), round(values[1], 3))
        second = (round(values[2], 3), round(values[3], 3))
        if first not in by_old_position or second not in by_old_position:
            raise ValueError(f"Cannot map edge endpoints: {first} -> {second}")
        style = parse_style(polyline.get("style", ""))
        edges.append(
            {
                "a": by_old_position[first],
                "b": by_old_position[second],
                "width": float(style.get("stroke-width", "1.6px").replace("px", "")),
                "opacity": float(style.get("stroke-opacity", "0.53")),
            }
        )

    if len(nodes) != 41 or len(edges) != 54:
        raise ValueError(f"Unexpected network content: {len(nodes)} nodes, {len(edges)} edges")

    width = 733.228  # 194 mm at 96 dpi
    height = 415.748  # 110 mm at 96 dpi
    radius = 26.0
    min_distance = 56.0
    left, right = 28.0, width - 28.0
    top, bottom = 28.0, 333.0

    x_values = [float(node["x0"]) for node in nodes]
    y_values = [float(node["y0"]) for node in nodes]
    xmin, xmax = min(x_values), max(x_values)
    ymin, ymax = min(y_values), max(y_values)

    targets: dict[str, list[float]] = {}
    for node in nodes:
        x = left + (float(node["x0"]) - xmin) / (xmax - xmin) * (right - left)
        y = top + (float(node["y0"]) - ymin) / (ymax - ymin) * (bottom - top)
        targets[str(node["gene"])] = [x, y]
    positions = {gene: coords[:] for gene, coords in targets.items()}
    genes = [str(node["gene"]) for node in nodes]

    # Preserve the original global arrangement, while resolving the collisions
    # produced by compressing the vertical direction.
    for iteration in range(5000):
        attraction = 0.012 if iteration < 3600 else 0.0
        if attraction:
            for gene in genes:
                positions[gene][0] += attraction * (targets[gene][0] - positions[gene][0])
                positions[gene][1] += attraction * (targets[gene][1] - positions[gene][1])

        max_overlap = 0.0
        for i, gene_a in enumerate(genes):
            for gene_b in genes[i + 1 :]:
                ax, ay = positions[gene_a]
                bx, by = positions[gene_b]
                dx, dy = bx - ax, by - ay
                distance = math.hypot(dx, dy)
                if distance >= min_distance:
                    continue
                if distance < 1e-8:
                    angle = ((i + 1) * 2.399963229728653) % (2 * math.pi)
                    dx, dy, distance = math.cos(angle), math.sin(angle), 1.0
                overlap = min_distance - distance
                max_overlap = max(max_overlap, overlap)
                push = 0.505 * overlap
                ux, uy = dx / distance, dy / distance
                positions[gene_a][0] -= ux * push
                positions[gene_a][1] -= uy * push
                positions[gene_b][0] += ux * push
                positions[gene_b][1] += uy * push

        for gene in genes:
            positions[gene][0] = min(right, max(left, positions[gene][0]))
            positions[gene][1] = min(bottom, max(top, positions[gene][1]))

        if iteration > 3600 and max_overlap < 0.01:
            break

    compact = ET.Element(
        qname("svg"),
        {
            "version": "1.1",
            "viewBox": f"0 0 {fmt(width)} {fmt(height)}",
            "width": "194mm",
            "height": "110mm",
        },
    )
    compact.append(
        ET.Comment(
            "Compact A4 network: 41 nodes; 54 STRING edges; labels 8 pt Arial; "
            "uniform node radius 26 SVG units. Long labels wrap inside nodes without renaming."
        )
    )
    ET.SubElement(compact, qname("rect"), {"x": "0", "y": "0", "width": fmt(width), "height": fmt(height), "fill": "#FFFFFF"})

    # Edges are clipped visually at the node boundary and retain the original
    # widths/opacities so they remain visible after compaction.
    for edge in edges:
        ax, ay = positions[str(edge["a"])]
        bx, by = positions[str(edge["b"])]
        dx, dy = bx - ax, by - ay
        distance = math.hypot(dx, dy)
        ux, uy = dx / distance, dy / distance
        x1, y1 = ax + ux * radius, ay + uy * radius
        x2, y2 = bx - ux * radius, by - uy * radius
        ET.SubElement(
            compact,
            qname("line"),
            {
                "x1": fmt(x1),
                "y1": fmt(y1),
                "x2": fmt(x2),
                "y2": fmt(y2),
                "stroke": "#4B5966",
                "stroke-width": fmt(float(edge["width"])),
                "stroke-opacity": fmt(float(edge["opacity"])),
                "stroke-linecap": "round",
            },
        )

    colors = {"cns": "#7B4FA1", "disease": "#DCE8EF", "unassociated": "#BDBDBD"}
    node_by_gene = {str(node["gene"]): node for node in nodes}
    wrapped_labels = {
        "FAM171A2": ("FAM171", "A2"),
        "UHRF1BP1L": ("UHRF1", "BP1L"),
        "HNRNPUL1": ("HNRNP", "UL1"),
    }
    for gene in genes:
        x, y = positions[gene]
        category = str(node_by_gene[gene]["category"])
        ET.SubElement(
            compact,
            qname("circle"),
            {
                "cx": fmt(x),
                "cy": fmt(y),
                "r": fmt(radius),
                "fill": colors[category],
                "stroke": "#7F7F7F",
                "stroke-width": "0.9",
                "data-gene": gene,
                "data-category": category,
            },
        )
        text = ET.SubElement(
            compact,
            qname("text"),
            {
                "x": fmt(x),
                "text-anchor": "middle",
                "font-family": "Arial, Helvetica, sans-serif",
                "font-size": "8pt",
                "font-weight": "normal",
                "fill": "#FFFFFF" if category == "cns" else "#111111",
                "data-gene": gene,
            },
        )
        if gene in wrapped_labels:
            first, second = wrapped_labels[gene]
            tspan1 = ET.SubElement(text, qname("tspan"), {"x": fmt(x), "y": fmt(y - 2.0)})
            tspan1.text = first
            tspan2 = ET.SubElement(text, qname("tspan"), {"x": fmt(x), "y": fmt(y + 8.7)})
            tspan2.text = second
        else:
            tspan = ET.SubElement(text, qname("tspan"), {"x": fmt(x), "y": fmt(y + 3.8)})
            tspan.text = gene

    # A small conventional key saves vertical space; it is not a network node.
    legend_y = 382.0
    legend_items = [
        (40.0, "cns", ("CNS disease-associated",)),
        (276.0, "disease", ("Disease-associated",)),
        (481.0, "unassociated", ("Unassociated with", "disease in KEGG")),
    ]
    for x, category, lines in legend_items:
        ET.SubElement(
            compact,
            qname("circle"),
            {
                "cx": fmt(x),
                "cy": fmt(legend_y),
                "r": "8",
                "fill": colors[category],
                "stroke": "#7F7F7F",
                "stroke-width": "0.8",
            },
        )
        if len(lines) == 1:
            text = ET.SubElement(
                compact,
                qname("text"),
                {
                    "x": fmt(x + 14),
                    "y": fmt(legend_y + 3.7),
                    "text-anchor": "start",
                    "font-family": "Arial, Helvetica, sans-serif",
                    "font-size": "8pt",
                    "font-weight": "normal",
                    "fill": "#111111",
                },
            )
            text.text = lines[0]
        else:
            for line_no, line_text in enumerate(lines):
                text = ET.SubElement(
                    compact,
                    qname("text"),
                    {
                        "x": fmt(x + 14),
                        "y": fmt(legend_y - 2.3 + line_no * 11.0),
                        "text-anchor": "start",
                        "font-family": "Arial, Helvetica, sans-serif",
                        "font-size": "8pt",
                        "font-weight": "normal",
                        "fill": "#111111",
                    },
                )
                text.text = line_text

    # Programmatic layout checks.
    pairwise_distances = []
    for i, gene_a in enumerate(genes):
        for gene_b in genes[i + 1 :]:
            pairwise_distances.append(math.dist(positions[gene_a], positions[gene_b]))
    min_observed = min(pairwise_distances)
    if min_observed < min_distance - 0.05:
        raise ValueError(f"Node collision remains: minimum center distance {min_observed:.3f}")
    for gene in genes:
        x, y = positions[gene]
        if not (radius <= x <= width - radius and radius <= y <= bottom + radius):
            raise ValueError(f"Node outside canvas: {gene}")

    report = {
        "node_count": len(nodes),
        "edge_count": len(edges),
        "radius": radius,
        "min_center_distance": min_observed,
        "wrapped_labels": tuple(wrapped_labels),
        "width_mm": 194,
        "height_mm": 110,
    }
    return compact, report


def write_svg(root: ET.Element, path: Path) -> None:
    ET.ElementTree(root).write(path, encoding="utf-8", xml_declaration=True)


def build_a4_page(compact_network: ET.Element) -> ET.Element:
    page_width = 793.701  # 210 mm at 96 dpi
    page_height = 1122.520  # 297 mm at 96 dpi
    margin_x = 30.236  # 8 mm
    heat_y = 30.236  # 8 mm
    heat_width = 733.228  # 194 mm
    heat_height = heat_width * 476.2 / 635.0
    gap = 30.236  # 8 mm
    network_y = heat_y + heat_height + gap
    network_height = 415.748  # 110 mm

    page = ET.Element(
        qname("svg"),
        {
            "version": "1.1",
            "viewBox": f"0 0 {fmt(page_width)} {fmt(page_height)}",
            "width": "210mm",
            "height": "297mm",
        },
    )
    page.append(
        ET.Comment(
            "A4 portrait layout. Upper panel: original TDP43 overlap heatmap, scaled proportionally. "
            "Lower panel: compact 41-protein STRING/KEGG network with 8 pt labels."
        )
    )
    ET.SubElement(page, qname("rect"), {"x": "0", "y": "0", "width": fmt(page_width), "height": fmt(page_height), "fill": "#FFFFFF"})

    heat_root = ET.parse(HEATMAP_SOURCE).getroot()
    heat_nested = ET.SubElement(
        page,
        qname("svg"),
        {
            "x": fmt(margin_x),
            "y": fmt(heat_y),
            "width": fmt(heat_width),
            "height": fmt(heat_height),
            "viewBox": heat_root.get("viewBox", "0 0 635 476.2"),
            "overflow": "visible",
            "data-panel": "TDP43-overlap-heatmap",
        },
    )
    for child in list(heat_root):
        heat_nested.append(copy.deepcopy(child))

    network_nested = ET.SubElement(
        page,
        qname("svg"),
        {
            "x": fmt(margin_x),
            "y": fmt(network_y),
            "width": fmt(heat_width),
            "height": fmt(network_height),
            "viewBox": compact_network.get("viewBox", "0 0 733.228 415.748"),
            "overflow": "visible",
            "data-panel": "STRING-KEGG-network",
        },
    )
    for child in list(compact_network):
        network_nested.append(copy.deepcopy(child))

    if network_y + network_height > page_height - 20:
        raise ValueError("A4 layout exceeds the page boundary")
    return page


def main() -> None:
    compact_network, report = build_compact_network()
    write_svg(compact_network, COMPACT_NETWORK_SVG)
    a4_page = build_a4_page(compact_network)
    write_svg(a4_page, A4_SVG)
    print(f"compact_network={COMPACT_NETWORK_SVG}")
    print(f"a4_svg={A4_SVG}")
    print("validation=" + repr(report))


if __name__ == "__main__":
    main()
