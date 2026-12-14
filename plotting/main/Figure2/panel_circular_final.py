"""Circular final-content panel; all dimensions are millimetres at print size.

The public ``draw`` function adds one panel to a caller-owned Matplotlib figure.
Importing this module neither reads project data nor writes an output file.
"""

import math
import textwrap

from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path


GROUPS = (
    ("Lipids / inositol phosphates", "#3F718C"),
    ("Amino acids", "#A96049"),
    ("Nucleotides", "#428775"),
    ("Central carbon", "#80698F"),
    ("Sugars", "#688368"),
    ("Cofactors", "#8F7055"),
    ("Xenobiotics", "#697887"),
)
GROUP_SIZES = (8, 6, 1, 3, 1, 1, 1)
GROUP_CODES = ("L", "AA", "N", "C", "S", "F", "X")
INK = "#242424"
SECONDARY = "#62676A"


def _group_name(value):
    key = " ".join(str(value).lower().replace("/", " ").split())
    for name, _ in GROUPS:
        if key == " ".join(name.lower().replace("/", " ").split()):
            return name
    if "lipid" in key or "inositol" in key:
        return GROUPS[0][0]
    if "amino" in key:
        return "Amino acids"
    if "nucleotid" in key:
        return "Nucleotides"
    if "central" in key or key == "carbon":
        return "Central carbon"
    if "sugar" in key:
        return "Sugars"
    if "cofactor" in key:
        return "Cofactors"
    if "xenobiotic" in key or "drug" in key:
        return "Xenobiotics"
    raise ValueError(f"Unknown circular-panel display group: {value!r}")


def _label(value):
    value = str(value)
    if any(len(word) > 23 and "/" in word for word in value.split()):
        value = value.replace("/", "/\n")
    return "\n".join(
        line for part in value.splitlines()
        for line in textwrap.wrap(part, width=23, break_long_words=False,
                                  break_on_hyphens=False)
    )


def _point(cx, cy, radius, clockwise_degrees):
    angle = math.radians(clockwise_degrees)
    return cx + radius * math.sin(angle), cy - radius * math.cos(angle)


def _annulus(cx, cy, inner, outer, start, stop, **kwargs):
    # Explicit paths keep the geometric definition independent of axis direction.
    steps = max(6, int(abs(stop - start) / 1.5) + 1)
    angles = [start + (stop - start) * i / steps for i in range(steps + 1)]
    vertices = [_point(cx, cy, outer, a) for a in angles]
    vertices += [_point(cx, cy, inner, a) for a in reversed(angles)]
    vertices.append(vertices[0])
    codes = [Path.MOVETO] + [Path.LINETO] * (len(vertices) - 2) + [Path.CLOSEPOLY]
    return PathPatch(Path(vertices, codes), **kwargs)


def _space_labels(items, low=5.0, high=82.0, gap=0.8):
    """Preserve angular order while separating the horizontal label banks."""
    ordered = sorted(items, key=lambda item: item["anchor"][1])
    for item in ordered:
        item["halfheight"] = 1.31 * (item["label"].count("\n") + 1)
        item["label_y"] = min(high - item["halfheight"],
                              max(low + item["halfheight"], item["anchor"][1]))
    for previous, item in zip(ordered, ordered[1:]):
        item["label_y"] = max(
            item["label_y"], previous["label_y"] + previous["halfheight"]
            + gap + item["halfheight"])
    if ordered:
        overflow = ordered[-1]["label_y"] + ordered[-1]["halfheight"] - high
        if overflow > 0:
            ordered[-1]["label_y"] -= overflow
            for item, following in reversed(list(zip(ordered, ordered[1:]))):
                item["label_y"] = min(
                    item["label_y"], following["label_y"] - following["halfheight"]
                    - gap - item["halfheight"])
        if ordered[0]["label_y"] - ordered[0]["halfheight"] < low - 0.01:
            raise ValueError("Circular family labels exceed the available label bank")
    return ordered


def draw(fig, data, top_mm, figure_height_mm):
    """Draw a 180 × 100-mm circular panel and return serializable metadata.

    ``data['selected_families']`` contains name, count, display_group and
    display_label. Counts denote distinct reactions within each family;
    families can overlap and no domain or whole-model sum is drawn.
    """
    rows = [dict(row) for row in data["selected_families"]]
    if len(rows) != 21:
        raise ValueError("Expected the top-20 selection including ties: 21 families")
    for row in rows:
        row["count"] = int(row["count"])
        row["group"] = _group_name(row["display_group"])
        row["label"] = _label(row.get("display_label") or row["name"])
        if not 0 < row["count"] <= 1250:
            raise ValueError(f"Reaction count outside the 0–1,250 scale: {row!r}")
    if min(row["count"] for row in rows) != 84:
        raise ValueError("Selection threshold changed; expected the 84-reaction tie")

    ax = fig.add_axes([3 / 180, 1 - (top_mm + 100) / figure_height_mm,
                       174 / 180, 100 / figure_height_mm])
    ax.set_xlim(0, 174)
    ax.set_ylim(100, 0)
    ax.set_aspect("equal", adjustable="box")
    ax.set_axis_off()
    cx, cy = 87.0, 44.0
    inner, outer, label_anchor = 19.5, 37.0, 41.0
    radius_per_reaction = (outer - inner) / 1250

    def text(x, y, value, size=7, color=INK, **kwargs):
        return ax.text(x, y, value, fontsize=size, fontfamily="Arial", color=color,
                       va="center", linespacing=1.05, clip_on=False, **kwargs)

    # All sector bars use radial LENGTH, never annular area, for the count.
    for tick in (0, 500, 1000, 1250):
        radius = inner + tick * radius_per_reaction
        angles = [15 + 330 * i / 250 for i in range(251)]
        points = [_point(cx, cy, radius, angle) for angle in angles]
        ax.add_line(Line2D([p[0] for p in points], [p[1] for p in points],
                          color="#BCC3C7" if tick == 0 else "#DDE1E3",
                          lw=0.55 if tick == 0 else 0.35, zorder=1))
        y = cy - radius
        ax.add_line(Line2D([cx - 0.65, cx + 0.65], [y, y], color="#969FA4",
                          lw=0.4, zorder=2))
        text(cx + 1.8, y, f"{tick:,}", size=6.5, color=SECONDARY, ha="left")
    ax.add_line(Line2D([cx, cx], [cy - inner, cy - outer],
                      color="#969FA4", lw=0.4, zorder=2))
    text(cx, 2.0, "Reaction count", size=6.5, color=SECONDARY, ha="center")

    # A 30-degree opening houses the radial axis. Six identical group gaps
    # leave the remaining sector width proportional to the number of families.
    gap = 3.0
    slot = (330 - gap * (len(GROUPS) - 1)) / len(rows)
    angle = 15.0
    placed = []
    sector_metadata = []
    count_artists = []
    for (group, color), expected_size, code in zip(GROUPS, GROUP_SIZES, GROUP_CODES):
        members = sorted((r for r in rows if r["group"] == group),
                         key=lambda r: (-r["count"], r["name"]))
        if len(members) != expected_size:
            raise ValueError(f"{group}: expected {expected_size} families, got {len(members)}")
        end = angle + len(members) * slot
        ax.add_patch(_annulus(cx, cy, inner - 2.3, inner - 0.8, angle, end,
                              facecolor=color, edgecolor="none", zorder=3))
        code_xy = _point(cx, cy, inner - 5.5, (angle + end) / 2)
        text(*code_xy, code, size=7, ha="center", fontweight="bold", zorder=5)
        sector_metadata.append({"name": group, "family_count": len(members),
                                "start_degrees": angle, "end_degrees": end,
                                "color": color, "code": code,
                                "code_position_mm": list(code_xy)})
        for index, row in enumerate(members):
            theta = angle + (index + 0.5) * slot
            radius = inner + row["count"] * radius_per_reaction
            ax.add_patch(_annulus(cx, cy, inner, radius,
                                  theta - slot * 0.30, theta + slot * 0.30,
                                  facecolor=color, edgecolor="none", zorder=3))
            count_xy = _point(cx, cy, radius + 2.0, theta)
            count_artists.append(text(*count_xy, f"{row['count']:,}", size=7,
                                      ha="center", zorder=5))
            row.update({"angle": theta, "outer_radius_mm": radius,
                        "anchor": _point(cx, cy, label_anchor, theta),
                        "color": color, "count_xy": count_xy})
            placed.append(row)
        angle = end + gap

    # Fine radial label leaders leave a gap around the exact count, then meet
    # the outside label bank. They identify angles rather than reaction links.
    label_artists = []
    for side in ("left", "right"):
        members = [row for row in placed
                   if (row["anchor"][0] < cx) == (side == "left")]
        for row in _space_labels(members):
            y = row["label_y"]
            label_x, end_x, elbow_x = (31, 33, 37) if side == "left" else (143, 141, 137)
            start = _point(cx, cy, row["outer_radius_mm"] + 4.5, row["angle"])
            ax.add_line(Line2D([start[0], row["anchor"][0], elbow_x, end_x],
                              [start[1], row["anchor"][1], y, y], color="#C0C7CC",
                              lw=0.4, zorder=2, solid_capstyle="round"))
            label_artists.append(text(label_x, y, row["label"],
                                      ha="right" if side == "left" else "left", zorder=5))
            row["label_x"] = label_x

    # A compact categorical key, without domain totals or a central headline.
    legend_positions = [(5, 90), (59, 90), (94, 90), (132, 90),
                        (42, 97), (77, 97), (112, 97)]
    for (group, color), (x, y), code in zip(GROUPS, legend_positions, GROUP_CODES):
        ax.add_patch(Rectangle((x, y - 0.85), 2.0, 1.7, facecolor=color,
                               edgecolor="none", zorder=3))
        text(x + 3.4, y, f"{code}: {group}", size=7, ha="left")

    return {
        "panel": "circular_family_architecture",
        "region_mm": {"left": 3, "top": top_mm, "width": 174, "height": 100},
        "count_scale": {"minimum": 0, "maximum": 1250, "encoding": "radial_length",
                        "inner_radius_mm": inner, "maximum_radius_mm": outer,
                        "radius_mm_per_reaction": radius_per_reaction},
        "selection": {"rule": "top 20 including ties", "families_shown": len(placed),
                      "minimum_count": 84},
        "sectors": sector_metadata,
        "families": [{"name": r["name"], "count": r["count"],
                      "display_group": r["group"], "display_label": r["label"],
                      "angle_degrees": r["angle"], "outer_radius_mm": r["outer_radius_mm"],
                      "count_position_mm": list(r["count_xy"]),
                      "label_position_mm": [r["label_x"], r["label_y"]]}
                     for r in placed],
        "interpretation": "Distinct reactions within each family; families may overlap. "
                          "Sector width represents the number of displayed families, "
                          "not reaction quantity or a partition of the whole model.",
    }
