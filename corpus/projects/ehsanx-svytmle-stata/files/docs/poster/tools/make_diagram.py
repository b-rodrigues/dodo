"""Draw the poster's cross-fitting diagram (assets/fig_folds.svg).

Two panels with the same toy design (3 strata x 2 PSUs x 10 rows):
  left  - row-level folds: rows of one PSU land in both folds (what svytmle avoids);
  right - svytmle: each whole PSU goes to one fold, balanced within each stratum.
Fold 1 = blue circle, fold 2 = aqua square (shape repeats the colour).

Usage:  python tools/make_diagram.py [OUT]
"""
import sys

OUT = sys.argv[1] if len(sys.argv) > 1 else "assets/fig_folds.svg"

BLUE, AQUA = "#2a78d6", "#1baf7a"
INK, INK2, BOX = "#15171c", "#4a4d55", "#9aa0a8"
BAD, GOOD = "#b42318", "#1a7f37"
FONT = "'Source Sans Pro', 'Segoe UI', Arial, sans-serif"

W, H = 1400, 575
PANEL_W = 660
PANEL_X = (0, 740)
ROW_Y = (124, 254, 384)
LABEL_W = 150
BOX_W, BOX_H = 245, 106
BOX_GAP = 20

# row-level folds: a scrambled pattern per PSU (1 = fold 1, 2 = fold 2)
ROW_PATTERNS = ["1211212112", "2121121221", "1122121212",
                "2112212121", "1212211212", "2211212121"]
# whole-PSU folds: one fold per PSU, a permutation of (1, 2) within each stratum
PSU_FOLDS = [(1, 2), (2, 1), (1, 2)]


def mark(x, y, fold):
    if fold == 1:
        return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="14" fill="{BLUE}"/>'
    return (f'<rect x="{x - 13:.1f}" y="{y - 13:.1f}" width="26" height="26" rx="4" '
            f'fill="{AQUA}"/>')


def psu_box(x, y, folds):
    out = [f'<rect x="{x}" y="{y}" width="{BOX_W}" height="{BOX_H}" rx="16" '
           f'fill="#ffffff" stroke="{BOX}" stroke-width="3"/>']
    for i, f in enumerate(folds):
        cx = x + 33 + (i % 5) * 45
        cy = y + 32 + (i // 5) * 42
        out.append(mark(cx, cy, f))
    return "\n".join(out)


def panel(px, title, title_col, sub, row_level):
    out = [f'<text x="{px}" y="40" font-size="40" font-weight="700" fill="{title_col}">{title}</text>',
           f'<text x="{px}" y="84" font-size="30" fill="{INK2}">{sub}</text>']
    k = 0
    for h, ry in enumerate(ROW_Y):
        out.append(f'<text x="{px}" y="{ry + BOX_H / 2 + 10:.0f}" font-size="30" '
                   f'fill="{INK}">Stratum {h + 1}</text>')
        for j in range(2):
            bx = px + LABEL_W + j * (BOX_W + BOX_GAP)
            if row_level:
                folds = [int(c) for c in ROW_PATTERNS[k]]
            else:
                folds = [PSU_FOLDS[h][j]] * 10
            out.append(psu_box(bx, ry, folds))
            k += 1
    return "\n".join(out)


parts = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" '
         f'font-family="{FONT}">',
         '<title>Cross-fitting folds: row-level versus whole PSUs within strata</title>',
         panel(PANEL_X[0], "✗ Row-level folds", BAD,
               "one PSU's rows end up in both folds", True),
         f'<line x1="{PANEL_W + 40}" y1="14" x2="{PANEL_W + 40}" y2="500" '
         f'stroke="#d9dbe0" stroke-width="3"/>',
         panel(PANEL_X[1], "✓ svytmle: whole PSUs", GOOD,
               "each PSU in one fold, balanced per stratum", False)]

# legend
ly = 556
parts.append(mark(170, ly - 10, 1))
parts.append(f'<text x="195" y="{ly}" font-size="30" fill="{INK}">fold 1</text>')
parts.append(mark(330, ly - 10, 2))
parts.append(f'<text x="355" y="{ly}" font-size="30" fill="{INK}">fold 2</text>')
parts.append(f'<rect x="490" y="{ly - 32}" width="64" height="40" rx="10" fill="#fff" '
             f'stroke="{BOX}" stroke-width="3"/>')
parts.append(f'<text x="566" y="{ly}" font-size="30" fill="{INK}">PSU: its rows are correlated, '
             f'so it is never split</text>')
parts.append("</svg>")

with open(OUT, "w", encoding="utf-8") as fh:
    fh.write("\n".join(parts) + "\n")
print(f"wrote {OUT}")
