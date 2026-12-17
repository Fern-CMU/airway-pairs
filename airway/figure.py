"""Generate the README graphic without third-party packages."""
from html import escape

from .analysis import Analysis


def example_figure(a: Analysis):
    """Show both examples on the same log2 scale, with geometric means."""
    return render_figure(a.donors, a.settings, a.plot_values())


def render_figure(donors, settings, examples):
    """Render from a small plot input, independent of the full count matrix."""
    ink, muted, teal, rust = "#162f40", "#4a6171", "#006b65", "#ae441e"
    threshold = settings.log2fc_threshold
    offset = settings.pseudocount
    missing = [name for name in ("CRISPLD2", "GLI1") if name not in examples]
    description = ("CRISPLD2 rose in all donors. GLI1 fell in three and rose slightly in N61311."
                   if not missing and offset == 0.5 else
                   "Treated/control ratios for retained examples by donor.")
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="600" '
        'viewBox="0 0 1080 600" role="img" aria-labelledby="title desc">',
        '<title id="title">Dexamethasone response by donor</title>',
        f'<desc id="desc">{description}</desc>',
        '<rect width="1080" height="600" fill="#f9fbfb"/>',
        '<g font-family="Arial, Helvetica, sans-serif">',
    ]

    def text(x, y, label, size=18, color=ink, weight=400, anchor="start"):
        parts.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" '
                     f'font-weight="{weight}" text-anchor="{anchor}">{escape(label)}</text>')

    def line(x1, y1, x2, y2, color="#d5e0e4", dash="none"):
        parts.append(f'<path d="M{x1},{y1} L{x2},{y2}" stroke="{color}" '
                     f'stroke-dasharray="{dash}"/>')

    def marker(x, y, name):
        if name == "CRISPLD2":
            parts.append(f'<circle cx="{x}" cy="{y}" r="8" fill="{teal}"/>')
        else:
            parts.append(f'<path d="M{x},{y-10}l10,10 -10,10 -10,-10Z" fill="{rust}"/>')

    def position(effect):
        return round(590 + 112 * effect, 2)

    text(36, 41, "AIRWAY PAIRS     /     GSE52778", 16, teal, 700)
    title = "An average can hide disagreement" if not missing else "Donor-level expression ratios"
    text(36, 85, title, 34, ink, 700)
    subtitle = ("Filtered out: " + ", ".join(missing) if missing else
                "Expression after dexamethasone relative to untreated cells")
    text(36, 119, subtitle, 20, muted)
    for x, name, color in [(795, "GLI1", rust), (898, "CRISPLD2", teal)]:
        if name not in examples:
            continue
        marker(x, 80, name)
        text(x + 18, 87, name, 20, color, 700)
    # Keep the ratio axis fixed for comparisons. Clip out-of-range guides.
    half_width = min(411, round(112 * threshold, 2))
    parts.append(f'<rect x="{590-half_width:g}" y="182" width="{2*half_width:g}" '
                 'height="322" fill="#e9eff1"/>')
    for power, label in enumerate(["0.125×", "0.25×", "0.5×", "1×", "2×", "4×", "8×"], -3):
        x = position(power)
        text(x, 168, label, 18, muted, 700, "middle")
        line(x, 182, x, 504, muted if power == 0 or abs(power) == threshold else "#d5e0e4",
             "5 5" if abs(power) == threshold else "none")
    if threshold not in (1, 2, 3) and threshold * 112 <= 411:
        for x in (position(-threshold), position(threshold)):
            line(x, 182, x, 504, muted, "5 5")
    for i, donor in enumerate(donors + ["Geo. mean"]):
        y = 215 + 60 * i + (18 if i == 4 else 0)
        text(36, y + 6, donor, 20, ink, 700 if i == 4 else 400)
        if i == 4:
            line(36, y - 43, 1044, y - 43, muted)
        else:
            line(179, y, 1044, y)
        for name, row in examples.items():
            effect = row[i]
            x = position(effect)
            marker(x, y, name)
            left = effect < 0
            text(x - 16 if left else x + 16, y + 6, f"{2**effect:.2f}×",
                 18, rust if name == "GLI1" else teal, 700, "end" if left else "start")
    caption = ("The shaded band spans 0.5× to 2×. Dashed lines mark the twofold cutoffs."
               if threshold == 1 else
               f"Shading marks the region below the absolute log2 cutoff of {threshold:g}.")
    text(36, 549, caption, 18, muted)
    text(36, 577, f"Ratios use normalized counts plus {offset:g}. "
         "Equal horizontal steps represent a doubling.", 17, muted)
    return "\n".join(parts + ["</g>", "</svg>", ""])
