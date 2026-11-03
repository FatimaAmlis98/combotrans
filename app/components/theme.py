"""Visual tokens for the dashboard (validated reference data-viz palette).

Categorical slots are assigned in fixed order; synergy uses a diverging scale with a gray
neutral midpoint (red = synergy, blue = antagonism, as in SynergyFinder); magnitude uses a
single blue ramp; status colours are reserved and always shown with a text label.
"""

SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6",
          "#e34948"]
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
SURFACE = "#fcfcfb"

SEQUENTIAL = [[0.0, "#f0efec"], [0.25, "#cde2fb"], [0.5, "#6da7ec"], [0.75, "#2a78d6"],
              [1.0, "#104281"]]
DIVERGING = [[0.0, "#184f95"], [0.25, "#86b6ef"], [0.5, "#f0efec"], [0.75, "#ec8a83"],
             [1.0, "#a32626"]]

STATUS = {"favourable": "#0ca30c", "context_dependent": "#fab219",
          "insufficient": "#898781", "unfavourable": "#d03b3b"}
STATUS_LABEL = {"favourable": "Favourable", "context_dependent": "Context-dependent",
                "insufficient": "Insufficient evidence", "unfavourable": "Unfavourable"}

CATEGORY_LABEL = {
    "strong_preclinical_translational_evidence": "Strong preclinical translational evidence",
    "promising_but_incomplete_evidence": "Promising but incomplete evidence",
    "context_dependent_evidence": "Context-dependent evidence",
    "limited_or_conflicting_evidence": "Limited or conflicting evidence",
    "insufficient_evidence": "Insufficient evidence",
    "unclassified": "Unclassified (critical information unavailable)",
}

CSS = f"""
<style>
:root {{ --ink:{INK}; --ink2:{INK_2}; --muted:{MUTED}; --grid:{GRID}; }}
.block-container {{ padding-top: 1.6rem; max-width: 1280px; }}
h1, h2, h3 {{ letter-spacing: -0.01em; }}
h1 {{ font-size: 1.65rem !important; font-weight: 650 !important; }}
h2 {{ font-size: 1.2rem !important; font-weight: 620 !important; margin-top: 1.2rem; }}
h3 {{ font-size: 1.0rem !important; font-weight: 620 !important; }}
.ct-kicker {{ color: var(--muted); font-size: .78rem; text-transform: uppercase;
             letter-spacing: .06em; margin: -.6rem 0 .6rem; }}
.ct-banner {{ border: 1px solid #ec835a; background: #fdf1ea; color: #7a2e10;
             padding: .45rem .8rem; border-radius: 6px; font-size: .85rem; margin: .3rem 0 .8rem; }}
.ct-note {{ color: var(--ink2); font-size: .86rem; }}
.ct-badge {{ display:inline-flex; align-items:center; gap:.35rem; padding:.12rem .55rem;
            border-radius: 999px; border:1px solid var(--grid); font-size:.8rem; color: var(--ink); }}
.ct-dot {{ width:.6rem; height:.6rem; border-radius:50%; display:inline-block; }}
.ct-card {{ border:1px solid var(--grid); border-radius:8px; padding:.7rem .9rem; height:100%; }}
.ct-card h4 {{ margin:0 0 .3rem 0; font-size:.82rem; color:var(--muted); font-weight:600;
              text-transform:uppercase; letter-spacing:.05em; }}
.ct-card .v {{ font-size:1.0rem; font-weight:620; color:var(--ink); }}
[data-testid="stMetricValue"] {{ font-size: 1.5rem; }}
</style>
"""
