#!/usr/bin/env python3
"""
FlaGs-like interactive HTML from an operon TSV + domain summary file.

Updates in this version:
- Domain label printed under each domain rectangle uses:
    domain_name (col 2) if available, else dom_id (col 3)
- Legend (PFAM/PDB/CDD) moved to the LEFT side
"""

import argparse
import colorsys
import random
import plotly.graph_objs as go


# -------------------- Helpers: colors --------------------
def random_rgb_tuple(h=None):
    if h is None:
        h = random.random()
    s = 0.5 + random.random() / 2.0
    l = 0.4 + random.random() / 5.0
    r, g, b = colorsys.hls_to_rgb(h, l, s)
    return (int(255 * r), int(255 * g), int(255 * b))


def rgb_str(rgb):
    r, g, b = rgb
    return f"rgb({r},{g},{b})"


def darker(rgb):
    r, g, b = rgb
    return (r // 2, g // 2, b // 2)


def strip_protein_id(pid: str) -> str:
    return pid.split("#", 1)[0]


# -------------------- Helpers: domains parsing --------------------
def parse_aa_range(s: str):
    if not s or "-" not in s:
        return None
    a, b = s.split("-", 1)
    try:
        return int(a), int(b)
    except ValueError:
        return None


def load_domains(domain_path: str):
    """
    Returns: dict protein_id -> list of hits
    Each hit: (source, dom_id, dom_label, aa_start, aa_end, evalue)

    Expected (0-indexed) in morons_dom_summary_tbl_filtered.out:
      0 protein (WP_...)
      1 source  (pfam/pdb/cdd)
      2 domain_name (OPTIONAL; used if present)
      3 domain_id
      5 i-evalue (kept for hover)
      10 query_range (aa-aa)
    """
    hits = {}
    with open(domain_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 11:
                continue

            prot = parts[0].strip()
            source = parts[1].strip().lower()

            # Robust label: use col2 if it looks like a name; else fall back to dom_id
            dom_name = parts[2].strip() if len(parts) > 2 else ""
            dom_id = parts[3].strip() if len(parts) > 3 else ""
            dom_label = dom_name if dom_name and dom_name != "-" else dom_id

            evalue = parts[5].strip() if len(parts) > 5 else ""
            rng = parse_aa_range(parts[10].strip())

            if source not in ("pfam", "pdb", "cdd"):
                continue
            if not dom_id:
                continue
            if rng is None:
                continue

            aa_start, aa_end = rng
            hits.setdefault(prot, []).append((source, dom_id, dom_label, aa_start, aa_end, evalue))
    return hits


# -------------------- Helpers: AA -> bp mapping --------------------
def aa_to_genome_bp_interval(gene_start_bp: int, gene_end_bp: int, strand: str,
                            aa_start: int, aa_end: int):
    left = min(gene_start_bp, gene_end_bp)
    right = max(gene_start_bp, gene_end_bp)

    start_off = (aa_start - 1) * 3
    end_off = aa_end * 3

    if strand == "-":
        dom_right = right - start_off
        dom_left = right - end_off
    else:
        dom_left = left + start_off
        dom_right = left + end_off

    dom_left = max(left, min(right, dom_left))
    dom_right = max(left, min(right, dom_right))
    if dom_left > dom_right:
        dom_left, dom_right = dom_right, dom_left

    return dom_left, dom_right


# -------------------- Helpers: shapes as traces --------------------
def rect_trace(x0, x1, y0, y1, color, hovertext, opacity=0.9):
    x = [x0, x1, x1, x0, x0]
    y = [y0, y0, y1, y1, y0]
    return go.Scatter(
        x=x,
        y=y,
        fill="toself",
        fillcolor=color,
        opacity=opacity,
        line=dict(color=color),
        mode="lines",
        hoverinfo="text",
        text=hovertext,
        showlegend=False,
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("operon_tsv", help="Input operon TSV (blocks separated by 4 newlines)")
    ap.add_argument("domains_out", help="Domain file (morons_dom_summary_tbl_filtered.out)")
    ap.add_argument("-o", "--out", default="flags_domains.html", help="Output HTML")
    ap.add_argument("--left_font", type=int, default=12, help="Left y-axis label font size")
    ap.add_argument("--seed", type=int, default=None, help="Random seed for stable gene colors")
    args = ap.parse_args()

    if args.seed is not None:
        random.seed(args.seed)

    dom_hits = load_domains(args.domains_out)

    text = open(args.operon_tsv, "r", encoding="utf-8", errors="ignore").read()
    blocks = [b for b in text.split("\n\n\n\n") if b.strip()]

    fig = go.Figure()

    # Gene family colors
    family_color = {}  # int -> (r,g,b)

    # Domain tracks below the gene (gene is y-1..y+1)
    track = {
        "pfam": (-2.8, -2.0),
        "pdb":  (-4.2, -3.4),
        "cdd":  (-5.6, -4.8),
    }

    # Color-coded domain sources
    track_color = {
        "pfam": "rgb(120,120,120)",   # grey
        "pdb":  "rgb(70,130,180)",    # blue
        "cdd":  "rgb(230,140,50)",    # orange
    }

    # --- Legend entries for domain sources (dummy traces) ---
    # Legend will be positioned on the LEFT in layout.
    for src, label in [("pfam", "PFAM"), ("pdb", "PDB"), ("cdd", "CDD")]:
        fig.add_trace(
            go.Scatter(
                x=[None],
                y=[None],
                mode="markers",
                marker=dict(size=12, color=track_color[src]),
                name=label,
                showlegend=True,
                hoverinfo="skip",
            )
        )

    # Y placement: ONE row per operon block
    y_start = 610
    y_step = 10
    y = y_start

    y_tick_marks = []
    labels = []

    # TSV columns assumed:
    # 0 label
    # 3 strand (+/-)
    # 4 family (int)
    # 5 start (int)
    # 6 end (int)
    # 9 protein id
    for block in blocks:
        lines = [ln for ln in block.splitlines() if ln.strip()]
        if not lines:
            continue

        first_items = lines[0].split("\t")
        labels.append(first_items[0] if first_items else "")
        y_tick_marks.append(y)

        for line in lines:
            items = line.split("\t")
            if len(items) < 10:
                continue

            strand = items[3].strip()
            try:
                fam = int(items[4])
                start = int(items[5])
                end = int(items[6])
            except ValueError:
                continue

            protein_raw = items[9].strip()
            protein_key = strip_protein_id(protein_raw)

            if fam not in family_color:
                family_color[fam] = (255, 255, 255) if fam == 0 else random_rgb_tuple()

            fill = rgb_str(family_color[fam])
            outline = rgb_str(darker(family_color[fam]))

            # short gene padding
            if (end - start) < 100:
                start -= 50
                end += 50

            # Gene arrow polygon (thin: y±1)
            if strand == "-":
                x = [start + 100, start, start + 100, end, end, start + 100]
                yy = [y - 1, y, y + 1, y + 1, y - 1, y - 1]
            else:
                x = [start, start, end - 100, end, end - 100, start]
                yy = [y - 1, y + 1, y + 1, y, y - 1, y - 1]

            # Gene trace (no legend)
            fig.add_trace(
                go.Scatter(
                    x=x,
                    y=yy,
                    fill="toself",
                    fillcolor=fill,
                    opacity=0.5,
                    line=dict(color=outline),
                    mode="lines",
                    name=protein_raw,
                    hoverinfo="text",
                    text=protein_raw,
                    showlegend=False,
                )
            )

            # Family number annotation
            mid_x = min(start, end) + (abs(end - start) / 2.2)
            fig.add_annotation(
                x=mid_x,
                y=y,
                xref="x",
                yref="y",
                text=str(fam),
                font=dict(color="black", size=10, family="Open Sans"),
                showarrow=False,
            )

            # Domains for this gene
            hits = dom_hits.get(protein_key, [])
            for source, dom_id, dom_label, aa_start, aa_end, evalue in hits:
                x0, x1 = aa_to_genome_bp_interval(start, end, strand, aa_start, aa_end)

                y0 = y + track[source][0]
                y1 = y + track[source][1]
                hover = (
                    f"{protein_key}"
                    f"<br>{source}: {dom_id}"
                    f"<br>AA: {aa_start}-{aa_end}"
                    f"<br>E: {evalue}"
                )

                # rectangle
                fig.add_trace(
                    rect_trace(
                        x0=x0, x1=x1, y0=y0, y1=y1,
                        color=track_color[source],
                        hovertext=hover,
                        opacity=0.9,
                    )
                )

                # label under rectangle (domain NAME if present, else dom_id)
                label_x = (x0 + x1) / 2
                label_y = (y0 + y1) / 2
                # choose high-contrast text color per source
                label_color = "black"
                fig.add_trace(
                    go.Scatter(
                        x=[label_x],
                        y=[label_y],
                        mode="text",
                        text=[dom_id],  # <-- this is the ID you want printed
                        textfont=dict(size=11, family="Open Sans", color=label_color),
                        hoverinfo="skip",
                        showlegend=False,
                        cliponaxis=False,  # <-- IMPORTANT: prevents labels disappearing
                    )
                )

        y -= y_step

    # Axes
    fig.update_xaxes(visible=False)
    fig.update_yaxes(
        showgrid=False,
        showline=False,
        tickmode="array",
        tickvals=y_tick_marks,
        ticktext=labels,
        tickfont=dict(family="Open Sans", size=args.left_font),
    )

    # Layout: legend moved to LEFT
    # Increase left margin to fit legend + y labels.
    fig.update_layout(
        showlegend=True,
        legend=dict(
            x=0.0, y=1.0,
            xanchor="left", yanchor="top",
            bgcolor="rgba(255,255,255,0.7)",
            bordercolor="rgba(0,0,0,0.2)",
            borderwidth=1,
            font=dict(size=12),
        ),
        margin=dict(l=220, r=20, b=0, t=0, pad=4),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
    )

    config = {"toImageButtonOptions": {"format": "svg", "filename": "FlaGs", "scale": 1}}
    fig.write_html(args.out, config=config, include_plotlyjs="cdn")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
