"""Generate the README graphic without third-party packages."""
from html import escape

from .analysis import Analysis, EXAMPLES


def example_figure(a: Analysis):
    """Show both examples on the same log2 scale, with geometric means."""
    ink, muted, teal, rust = "#162f40", "#4a6171", "#006b65", "#ae441e"
    examples = {EXAMPLES[r.gene]: r for r in a.rows if r.gene in EXAMPLES}
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="600" '
        'viewBox="0 0 1080 600" role="img" aria-labelledby="title desc">',
        '<title id="title">Dexamethasone response by donor</title>',
        '<desc id="desc">CRISPLD2 rose in all donors. GLI1 fell in three and '
        'rose slightly in N61311.</desc>',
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
    text(36, 85, "An average can hide disagreement", 34, ink, 700)
    text(36, 119, "Expression after dexamethasone relative to untreated cells", 20, muted)
    for x, name, color in [(795, "GLI1", rust), (898, "CRISPLD2", teal)]:
        marker(x, 80, name)
        text(x + 18, 87, name, 20, color, 700)
    parts.append('<rect x="478" y="182" width="224" height="322" fill="#e9eff1"/>')
    for power, label in enumerate(["0.125×", "0.25×", "0.5×", "1×", "2×", "4×", "8×"], -3):
        x = position(power)
        text(x, 168, label, 18, muted, 700, "middle")
        line(x, 182, x, 504, muted if abs(power) <= 1 else "#d5e0e4",
             "5 5" if abs(power) == 1 else "none")
    for i, donor in enumerate(a.donors + ["Geo. mean"]):
        y = 215 + 60 * i + (18 if i == 4 else 0)
        text(36, y + 6, donor, 20, ink, 700 if i == 4 else 400)
        if i == 4:
            line(36, y - 43, 1044, y - 43, muted)
        else:
            line(179, y, 1044, y)
        for name, row in examples.items():
            effect = (*row.effects, row.mean)[i]
            x = position(effect)
            marker(x, y, name)
            left = effect < 0
            text(x - 16 if left else x + 16, y + 6, f"{2**effect:.2f}×",
                 18, rust if name == "GLI1" else teal, 700, "end" if left else "start")
    text(36, 549, "The shaded band spans 0.5× to 2×. Dashed lines mark the twofold cutoffs.", 18, muted)
    text(36, 577, "Ratios use normalized counts plus 0.5. Equal horizontal steps represent a doubling.", 17, muted)
    return "\n".join(parts + ["</g>", "</svg>", ""])
