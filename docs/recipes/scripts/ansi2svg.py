"""Render ANSI terminal output as an SVG on a fixed character grid, styled like a terminal window, as squint's README does."""

import re
import sys
from html import escape

FONT = 14.0
CELL_W = FONT * 0.6
CELL_H = FONT * 1.35
PAD_X, PAD_TOP, PAD_BOTTOM = 18.0, 44.0, 16.0

BG = "#1d1f24"
FG = "#c9d1d9"
BASIC = {
    0: "#2d3139", 1: "#ff6b6b", 2: "#4fd18b", 3: "#f2c14e", 4: "#58a6ff", 5: "#d2a8ff", 6: "#56d4dd", 7: "#c9d1d9",
    8: "#6e7681", 9: "#ff8787", 10: "#7ee2a8", 11: "#f7d87c", 12: "#79c0ff", 13: "#e2c5ff", 14: "#7ee7ee", 15: "#f0f6fc",
}


# Block elements as (bottom, top) fractions of the cell, drawn as rectangles so bars have no seams.
BLOCKS = {chr(0x2581 + i): (0.0, (i + 1) / 8) for i in range(8)}
BLOCKS["▀"] = (0.5, 1.0)
BLOCKS["▄"] = (0.0, 0.5)


# Box drawing as (left, right, up, down) arms, with a stroke width, drawn as lines so borders join across rows.
LINES = {
    "─": ("1100", 1.0), "━": ("1100", 3.0), "│": ("0011", 1.0), "┴": ("1110", 1.0),
    "├": ("0111", 1.0), "┤": ("1011", 1.0), "╭": ("0101", 1.0), "╮": ("1001", 1.0),
    "╰": ("0110", 1.0), "╯": ("1010", 1.0), "┄": ("1100", 1.0),
}


def xterm(n):
    if n < 16:
        return BASIC[n]
    if n < 232:
        n -= 16
        steps = [0, 95, 135, 175, 215, 255]
        return f"#{steps[n // 36]:02x}{steps[(n // 6) % 6]:02x}{steps[n % 6]:02x}"
    v = 8 + (n - 232) * 10
    return f"#{v:02x}{v:02x}{v:02x}"


def parse(text):
    """Rows of (char, fg, bg, bold, dim) cells."""
    text = re.sub(r"\x1b\]8;;.*?\x1b\\", "", text)
    rows = []
    for line in text.rstrip("\n").split("\n"):
        state = {"fg": None, "bg": None, "bold": False, "dim": False, "rev": False}
        cells = []
        for part in re.split(r"(\x1b\[[0-9;]*m)", line):
            if part.startswith("\x1b["):
                codes = [int(c) for c in part[2:-1].split(";") if c] or [0]
                i = 0
                while i < len(codes):
                    c = codes[i]
                    if c == 0:
                        state = {"fg": None, "bg": None, "bold": False, "dim": False, "rev": False}
                    elif c == 1:
                        state["bold"] = True
                    elif c == 2:
                        state["dim"] = True
                    elif c == 7:
                        state["rev"] = True
                    elif 30 <= c <= 37:
                        state["fg"] = BASIC[c - 30]
                    elif 90 <= c <= 97:
                        state["fg"] = BASIC[c - 90 + 8]
                    elif 40 <= c <= 47:
                        state["bg"] = BASIC[c - 40]
                    elif 100 <= c <= 107:
                        state["bg"] = BASIC[c - 100 + 8]
                    elif c in (38, 48) and i + 2 < len(codes) and codes[i + 1] == 5:
                        state["fg" if c == 38 else "bg"] = xterm(codes[i + 2])
                        i += 2
                    i += 1
                continue
            for ch in part:
                fg, bg = state["fg"] or FG, state["bg"]
                if state["rev"]:
                    fg, bg = bg or BG, fg
                cells.append((ch, fg, bg, state["bold"], state["dim"]))
        rows.append(cells)
    return rows


def render(rows, title):
    cols = max((len(r) for r in rows), default=1)
    width = PAD_X * 2 + cols * CELL_W
    height = PAD_TOP + len(rows) * CELL_H + PAD_BOTTOM
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0f}" height="{height:.0f}" viewBox="0 0 {width:.1f} {height:.1f}" role="img">',
        f"<title>{escape(title)}</title>",
        f'<rect width="100%" height="100%" rx="10" fill="{BG}"/>',
        '<circle cx="20" cy="18" r="6" fill="#ff5f57"/><circle cx="40" cy="18" r="6" fill="#febc2e"/><circle cx="60" cy="18" r="6" fill="#28c840"/>',
        f'<g font-family="\'FiraCode Nerd Font Mono\', \'Fira Code\', \'JetBrains Mono\', SFMono-Regular, Menlo, Consolas, monospace" font-size="{FONT}" text-anchor="middle" xml:space="preserve">',
    ]
    for y, cells in enumerate(rows):
        top = PAD_TOP + y * CELL_H
        base = top + CELL_H * 0.75
        x = 0
        while x < len(cells):
            bg = cells[x][2]
            if bg:
                start = x
                while x < len(cells) and cells[x][2] == bg:
                    x += 1
                out.append(f'<rect x="{PAD_X + start * CELL_W:.2f}" y="{top:.2f}" width="{(x - start) * CELL_W:.2f}" height="{CELL_H:.2f}" fill="{bg}"/>')
            else:
                x += 1
        x = 0
        while x < len(cells):
            ch, fg, bg, bold, dim = cells[x]
            block = BLOCKS.get(ch)
            if block:
                start = x
                while x < len(cells) and cells[x][0] == ch and cells[x][1:] == (fg, bg, bold, dim):
                    x += 1
                lo, hi = block
                opacity = ' opacity="0.55"' if dim else ""
                out.append(
                    f'<rect x="{PAD_X + start * CELL_W:.2f}" y="{top + CELL_H * (1 - hi):.2f}" width="{(x - start) * CELL_W:.2f}" height="{CELL_H * (hi - lo):.2f}" fill="{fg}"{opacity}/>'
                )
                continue
            if ch in "─━":
                start = x
                while x < len(cells) and cells[x][0] == ch and cells[x][1:] == (fg, bg, bold, dim):
                    x += 1
                cy = top + CELL_H / 2
                opacity = ' opacity="0.55"' if dim else ""
                out.append(
                    f'<path d="M{PAD_X + start * CELL_W:.2f} {cy:.2f}H{PAD_X + x * CELL_W:.2f}" stroke="{fg}" stroke-width="{LINES[ch][1]}" fill="none"{opacity}/>'
                )
                continue
            line = LINES.get(ch)
            if line:
                arms, stroke = line
                cx, cy = PAD_X + x * CELL_W + CELL_W / 2, top + CELL_H / 2
                x0, x1 = PAD_X + x * CELL_W, PAD_X + (x + 1) * CELL_W
                ends = [(x0, cy), (x1, cy), (cx, top), (cx, top + CELL_H)]
                d = "".join(f"M{cx:.2f} {cy:.2f}L{ex:.2f} {ey:.2f}" for arm, (ex, ey) in zip(arms, ends) if arm == "1")
                dash = ' stroke-dasharray="2 2"' if ch == "┄" else ""
                opacity = ' opacity="0.55"' if dim else ""
                out.append(f'<path d="{d}" stroke="{fg}" stroke-width="{stroke}" stroke-linecap="square" fill="none"{dash}{opacity}/>')
                x += 1
                continue
            if ch == " ":
                x += 1
                continue
            start, run = x, []
            while (
                x < len(cells)
                and cells[x][1:] == (fg, bg, bold, dim)
                and cells[x][0] != " "
                and cells[x][0] not in BLOCKS
                and cells[x][0] not in LINES
            ):
                run.append(cells[x][0])
                x += 1
            attrs = f' fill="{fg}"'
            if bold:
                attrs += ' font-weight="700"'
            if dim:
                attrs += ' opacity="0.55"'
            glyphs = "".join(
                f'<tspan x="{PAD_X + (start + i + 0.5) * CELL_W:.1f}">{escape(c)}</tspan>' for i, c in enumerate(run)
            )
            out.append(f'<text y="{base:.2f}"{attrs}>{glyphs}</text>')
    out.append("</g></svg>")
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    title = sys.argv[1] if len(sys.argv) > 1 else "squint"
    sys.stdout.write(render(parse(sys.stdin.read()), title))
