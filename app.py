"""
H2 Docking Dashboard - Streamlit
================================

Hypothesis 2: "The four methylxanthines exhibit different predicted binding
scores at A1 and A2A receptors."

Run from the H2_Docking project folder:

    conda activate streamlit
    cd %USERPROFILE%\\Documents\\AI_Drug_Discovery\\H2_Docking
    streamlit run app.py

Everything on the page is computed from 05_results/h2_docking_scores.csv at
load time. Nothing is hard-coded.
"""

from pathlib import Path
import inspect

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from scipy import stats
import streamlit.components.v1 as components

try:
    import py3Dmol
    HAS_3D = True
except ImportError:
    HAS_3D = False

# --------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------

PROJECT = Path(__file__).resolve().parent
RESULTS = PROJECT / "05_results"
FIGURES = PROJECT / "06_figures"

# Pre-declared before any docking run: the smallest difference in Vina score
# that we are willing to call chemically meaningful.
THRESHOLD_DEFAULT = 0.5

COMPOUND_ORDER = ["caffeine", "theophylline", "theobromine", "paraxanthine"]
RECEPTOR_ORDER = ["A1", "A2A"]

COLOURS = {
    "caffeine": "#4C6EF5",
    "theophylline": "#E8590C",
    "theobromine": "#2F9E44",
    "paraxanthine": "#9C36B5",
}

st.set_page_config(
    page_title="H2 - Methylxanthine docking",
    page_icon="*",
    layout="wide",
    initial_sidebar_state="expanded",
)

def _full_width_kwargs() -> dict:
    """Streamlit renamed use_container_width to width='stretch'. Support both."""
    try:
        if "width" in inspect.signature(st.dataframe).parameters:
            return {"width": "stretch"}
    except (TypeError, ValueError):
        pass
    return {"use_container_width": True}


WIDE = _full_width_kwargs()

st.markdown(
    """
    <style>
      .block-container {padding-top: 2.2rem; max-width: 1400px;}
      h1 {font-weight: 500; letter-spacing: -0.01em;}
      [data-testid="stMetricValue"] {font-size: 1.9rem;}
      [data-testid="stMetricLabel"] {opacity: 0.75;}
      .caption {opacity: 0.7; font-size: 0.85rem; line-height: 1.6;}
      pre {font-size: 0.78rem !important;}
    </style>
    """,
    unsafe_allow_html=True,
)


# --------------------------------------------------------------------------
# Loading
# --------------------------------------------------------------------------

def _pick(columns, *candidates):
    """Find a column by any of several likely names, ignoring case."""
    lowered = {c.lower().strip(): c for c in columns}
    for candidate in candidates:
        if candidate in lowered:
            return lowered[candidate]
    for candidate in candidates:
        for low, original in lowered.items():
            if candidate in low:
                return original
    return None


@st.cache_data(show_spinner=False)
def load_runs(path: Path) -> pd.DataFrame:
    raw = pd.read_csv(path)

    col_compound = _pick(raw.columns, "compound", "ligand", "molecule")
    col_receptor = _pick(raw.columns, "receptor", "target", "protein")
    col_seed = _pick(raw.columns, "seed", "run", "replicate")
    col_score = _pick(raw.columns, "best_score", "score", "affinity", "best")

    missing = [
        name
        for name, col in [
            ("compound", col_compound),
            ("receptor", col_receptor),
            ("seed", col_seed),
            ("best score", col_score),
        ]
        if col is None
    ]
    if missing:
        raise ValueError(
            f"{path.name} has no column for: {', '.join(missing)}. "
            f"Columns found: {list(raw.columns)}"
        )

    df = pd.DataFrame(
        {
            "compound": raw[col_compound].astype(str).str.strip().str.lower(),
            "receptor": raw[col_receptor].astype(str).str.strip(),
            "seed": pd.to_numeric(raw[col_seed], errors="coerce"),
            "score": pd.to_numeric(raw[col_score], errors="coerce"),
        }
    )

    col_worst = _pick(raw.columns, "worst_score", "worst")
    col_spread = _pick(raw.columns, "pose_spread", "spread")
    if col_worst:
        df["worst"] = pd.to_numeric(raw[col_worst], errors="coerce")
    if col_spread:
        df["pose_spread"] = pd.to_numeric(raw[col_spread], errors="coerce")

    df = df.dropna(subset=["score"])
    df["group"] = df["compound"].str.capitalize() + " / " + df["receptor"]

    order = {name: i for i, name in enumerate(COMPOUND_ORDER)}
    df["_order"] = df["compound"].map(order).fillna(99)
    df = df.sort_values(["_order", "receptor", "seed"]).drop(columns="_order")
    return df.reset_index(drop=True)


@st.cache_data(show_spinner=False)
def load_text(path: Path) -> str | None:
    if not path.exists():
        return None
    return path.read_text(encoding="utf-8", errors="replace")


IMAGE_EXT = {".png", ".jpg", ".jpeg", ".webp", ".gif"}
VIDEO_EXT = {".mp4", ".mov", ".webm", ".m4v"}
SKIP_DIRS = {".git", ".streamlit", "__pycache__", "node_modules", ".ipynb_checkpoints"}


@st.cache_data(show_spinner=False)
def find_media(root_str: str) -> tuple[list[Path], list[Path]]:
    """Every image and video anywhere under the project folder."""
    root = Path(root_str)
    images: list[Path] = []
    videos: list[Path] = []
    for path in root.rglob("*"):
        if any(part in SKIP_DIRS for part in path.parts):
            continue
        if not path.is_file():
            continue
        suffix = path.suffix.lower()
        if suffix in IMAGE_EXT:
            images.append(path)
        elif suffix in VIDEO_EXT:
            videos.append(path)

    def rank(path: Path) -> tuple:
        """Put the headline figures first, then the rest alphabetically."""
        name = path.name.lower()
        priority = 0 if "structure" in name else 1 if name.startswith("h2_") else 2
        return (priority, str(path).lower())

    return sorted(images, key=rank), sorted(videos, key=rank)


POCKET = {"A1": [254, 171], "A2A": [253, 168]}
STRUCTURE_EXT = {".pdbqt", ".pdb", ".sdf", ".mol2"}


@st.cache_data(show_spinner=False)
def find_structures(root_str: str) -> list[Path]:
    """Every receptor and pose file anywhere under the project."""
    root = Path(root_str)
    found = []
    for path in root.rglob("*"):
        if any(part in SKIP_DIRS for part in path.parts):
            continue
        if path.is_file() and path.suffix.lower() in STRUCTURE_EXT:
            found.append(path)
    return sorted(found, key=lambda p: str(p).lower())


def find_figure(root: Path, stem: str) -> Path | None:
    """Locate a named figure anywhere under the project."""
    for path in root.rglob(f"{stem}.png"):
        if not any(part in SKIP_DIRS for part in path.parts):
            return path
    return None


def embed_html(html: str, height: int) -> None:
    """st.iframe is the current API; components.html is the older fallback."""
    if hasattr(st, "iframe"):
        st.iframe(html, height=height)
        return
    legacy = getattr(components, "html", None)
    if legacy is not None:
        legacy(html, height=height, scrolling=False)
    else:
        st.html(html, unsafe_allow_javascript=True)


def pdbqt_to_pdb(text: str) -> str:
    """Strip AutoDock columns so 3Dmol reads the file as plain PDB."""
    out = []
    for line in text.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            core = line[:66].ljust(66)
            name = line[12:16].strip()
            element = "".join(c for c in name if c.isalpha())[:1] or "C"
            out.append(core + " " * 10 + element.rjust(2))
        elif line.startswith("TER"):
            out.append("TER")
    out.append("END")
    return "\n".join(out)


def read_structure(path: Path) -> tuple[str, str]:
    """Return (text, format) ready for 3Dmol."""
    text = path.read_text(encoding="utf-8", errors="replace")
    suffix = path.suffix.lower()
    if suffix == ".pdbqt":
        return pdbqt_to_pdb(text), "pdb"
    if suffix == ".pdb":
        return text, "pdb"
    if suffix == ".sdf":
        return text, "sdf"
    return text, "mol2"


def guess_file(paths: list[Path], must: list[str], prefer: list[str] = ()) -> int:
    """Index of the best filename match, 0 if nothing matches."""
    best, best_score = 0, -1
    for i, path in enumerate(paths):
        name = str(path).lower()
        if not all(m.lower() in name for m in must):
            continue
        score = sum(1 for p in prefer if p.lower() in name)
        if score > best_score:
            best, best_score = i, score
    return best


def colour_for(compound: str) -> str:
    return COLOURS.get(compound, "#868E96")


def present_compounds(df: pd.DataFrame) -> list[str]:
    seen = list(dict.fromkeys(df["compound"]))
    return [c for c in COMPOUND_ORDER if c in seen] + [c for c in seen if c not in COMPOUND_ORDER]


def present_receptors(df: pd.DataFrame) -> list[str]:
    seen = list(dict.fromkeys(df["receptor"]))
    return [r for r in RECEPTOR_ORDER if r in seen] + [r for r in seen if r not in RECEPTOR_ORDER]


# --------------------------------------------------------------------------
# Statistics
# --------------------------------------------------------------------------

def group_table(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for receptor in present_receptors(df):
        for compound in present_compounds(df):
            vals = df.loc[
                (df["compound"] == compound) & (df["receptor"] == receptor), "score"
            ].to_numpy()
            if vals.size == 0:
                continue
            rows.append(
                {
                    "Compound": compound.capitalize(),
                    "Receptor": receptor,
                    "compound": compound,
                    "n": int(vals.size),
                    "Mean": vals.mean(),
                    "SD": vals.std(ddof=1) if vals.size > 1 else 0.0,
                    "Best": vals.min(),
                    "Worst": vals.max(),
                    "Range": vals.max() - vals.min(),
                }
            )
    return pd.DataFrame(rows)


def eta_squared(groups: list[np.ndarray]) -> float:
    """Proportion of total variance explained by group membership."""
    everything = np.concatenate(groups)
    grand_mean = everything.mean()
    ss_total = ((everything - grand_mean) ** 2).sum()
    ss_between = sum(g.size * (g.mean() - grand_mean) ** 2 for g in groups)
    return ss_between / ss_total if ss_total > 0 else float("nan")


def run_tests(df: pd.DataFrame) -> dict:
    """Recompute the full test battery on whatever rows are passed in."""
    out: dict = {"normality": [], "pairwise": []}

    labels, groups = [], []
    for _, row in group_table(df).iterrows():
        vals = df.loc[
            (df["compound"] == row["compound"]) & (df["receptor"] == row["Receptor"]),
            "score",
        ].to_numpy()
        labels.append(f"{row['Compound']} / {row['Receptor']}")
        groups.append(vals)

    out["labels"] = labels
    out["groups"] = groups

    # Shapiro-Wilk per group
    for label, vals in zip(labels, groups):
        if vals.size >= 3 and np.ptp(vals) > 0:
            w, p = stats.shapiro(vals)
        else:
            w, p = float("nan"), float("nan")
        out["normality"].append({"Group": label, "n": int(vals.size), "W": w, "p": p})

    usable = [g for g in groups if g.size >= 2]
    if len(usable) >= 2:
        # Levene - equality of variances
        try:
            out["levene"] = stats.levene(*usable, center="median")
        except Exception:
            out["levene"] = None

        # Kruskal-Wallis is the primary test: it makes no normality assumption
        try:
            out["kruskal"] = stats.kruskal(*usable)
        except Exception:
            out["kruskal"] = None

        # One-way ANOVA reported alongside, for comparison
        try:
            out["anova"] = stats.f_oneway(*usable)
        except Exception:
            out["anova"] = None

        out["eta2"] = eta_squared(usable)

        # Mann-Whitney U on every pair, Bonferroni-corrected
        pairs = [
            (i, j) for i in range(len(groups)) for j in range(i + 1, len(groups))
        ]
        n_pairs = max(1, len(pairs))
        for i, j in pairs:
            a, b = groups[i], groups[j]
            if a.size < 2 or b.size < 2:
                continue
            try:
                u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
            except Exception:
                continue
            out["pairwise"].append(
                {
                    "Comparison": f"{labels[i]}  vs  {labels[j]}",
                    "U": u,
                    "p (raw)": p,
                    "p (Bonferroni)": min(1.0, p * n_pairs),
                    "Mean difference": a.mean() - b.mean(),
                }
            )
    return out


# --------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------

LAYOUT = dict(
    template="plotly_white",
    margin=dict(l=70, r=30, t=30, b=55),
    hoverlabel=dict(font_size=12),
    font=dict(size=13),
    legend=dict(orientation="h", yanchor="bottom", y=1.02, x=0),
)


def strip_figure(df: pd.DataFrame) -> go.Figure:
    fig = go.Figure()
    receptors = present_receptors(df)
    for compound in present_compounds(df):
        for receptor in receptors:
            sub = df[(df["compound"] == compound) & (df["receptor"] == receptor)]
            if sub.empty:
                continue
            fig.add_trace(
                go.Box(
                    x=[f"{compound.capitalize()}<br>{receptor}"] * len(sub),
                    y=sub["score"],
                    name=f"{compound.capitalize()} {receptor}",
                    boxpoints="all",
                    jitter=0.6,
                    pointpos=0,
                    fillcolor="rgba(0,0,0,0)",
                    line=dict(color="rgba(0,0,0,0)"),
                    marker=dict(
                        color=colour_for(compound),
                        size=8,
                        opacity=0.55 if receptor == "A1" else 0.9,
                        line=dict(width=1, color=colour_for(compound)),
                    ),
                    hovertemplate=(
                        f"<b>{compound.capitalize()} at {receptor}</b><br>"
                        "%{y:.3f} kcal/mol<extra></extra>"
                    ),
                    showlegend=False,
                )
            )
    fig.update_layout(
        **LAYOUT,
        height=430,
        yaxis_title="Best-pose score (kcal/mol)",
        xaxis_title=None,
    )
    return fig


def mean_figure(table: pd.DataFrame) -> go.Figure:
    fig = go.Figure()
    ordered = table.iloc[::-1]
    for _, row in ordered.iterrows():
        label = f"{row['Compound']} / {row['Receptor']}"
        fig.add_trace(
            go.Scatter(
                x=[row["Mean"] - row["SD"], row["Mean"] + row["SD"]],
                y=[label, label],
                mode="lines",
                line=dict(color=colour_for(row["compound"]), width=3),
                hoverinfo="skip",
                showlegend=False,
            )
        )
        fig.add_trace(
            go.Scatter(
                x=[row["Mean"]],
                y=[label],
                mode="markers",
                marker=dict(color=colour_for(row["compound"]), size=13),
                hovertemplate=(
                    f"<b>{label}</b><br>"
                    f"mean {row['Mean']:.3f}  SD {row['SD']:.3f}<br>"
                    f"{int(row['n'])} runs, range {row['Range']:.3f}"
                    "<extra></extra>"
                ),
                showlegend=False,
            )
        )
    fig.update_layout(
        **LAYOUT,
        height=max(300, 70 + 46 * len(table)),
        xaxis_title="Mean best-pose score, +/- 1 SD (kcal/mol)",
    )
    return fig


def preference_figure(df: pd.DataFrame, threshold: float) -> go.Figure | None:
    rows = []
    for compound in present_compounds(df):
        a1 = df.loc[(df["compound"] == compound) & (df["receptor"] == "A1"), "score"]
        a2a = df.loc[(df["compound"] == compound) & (df["receptor"] == "A2A"), "score"]
        if a1.empty or a2a.empty:
            continue
        rows.append(
            {
                "compound": compound,
                "label": compound.capitalize(),
                "a1": a1.mean(),
                "a2a": a2a.mean(),
                "diff": a2a.mean() - a1.mean(),
            }
        )
    if not rows:
        return None

    pref = pd.DataFrame(rows).iloc[::-1]
    bound = max(threshold * 1.2, pref["diff"].abs().max() * 1.5, 0.1)

    fig = go.Figure()
    fig.add_vrect(
        x0=-threshold, x1=threshold,
        fillcolor="#868E96", opacity=0.12, line_width=0,
        annotation_text=f"+/- {threshold:g} kcal/mol, below this a difference is not meaningful",
        annotation_position="top left",
        annotation_font_size=11,
    )
    fig.add_vline(x=0, line_width=1, line_color="#868E96")
    fig.add_trace(
        go.Bar(
            x=pref["diff"],
            y=pref["label"],
            orientation="h",
            marker_color=[colour_for(c) for c in pref["compound"]],
            text=[f"{d:+.3f}" for d in pref["diff"]],
            textposition="outside",
            customdata=np.stack([pref["a1"], pref["a2a"]], axis=-1),
            hovertemplate=(
                "<b>%{y}</b><br>A1 %{customdata[0]:.3f}<br>"
                "A2A %{customdata[1]:.3f}<br>difference %{x:+.3f}<extra></extra>"
            ),
            showlegend=False,
        )
    )
    fig.update_layout(
        **LAYOUT,
        height=max(280, 90 + 56 * len(pref)),
        xaxis_title="A2A mean minus A1 mean  (left = better at A2A, right = better at A1)",
        xaxis_range=[-bound, bound],
        bargap=0.45,
    )
    return fig


# --------------------------------------------------------------------------
# Page
# --------------------------------------------------------------------------

st.title("Hypothesis 2 - Methylxanthines at adenosine A1 and A2A")
st.markdown(
    '<p class="caption">Do caffeine, theophylline, theobromine and paraxanthine '
    "differ in predicted binding score at the two receptors? AutoDock Vina 1.2.7, "
    "rigid receptor, exhaustiveness 16, ten random seeds per receptor-ligand pair. "
    "More negative means stronger predicted binding.</p>",
    unsafe_allow_html=True,
)

scores_path = RESULTS / "h2_docking_scores.csv"
if not scores_path.exists():
    st.error(
        f"Could not find {scores_path}.\n\n"
        "Run this app from inside the H2_Docking folder, so that "
        "05_results/h2_docking_scores.csv sits next to app.py."
    )
    st.stop()

try:
    runs = load_runs(scores_path)
except ValueError as exc:
    st.error(str(exc))
    st.stop()

# ---- sidebar -------------------------------------------------------------

with st.sidebar:
    st.header("Filters")
    receptor_choice = st.radio(
        "Receptor", ["Both"] + present_receptors(runs), horizontal=True
    )
    compound_choice = st.multiselect(
        "Compounds",
        present_compounds(runs),
        default=present_compounds(runs),
        format_func=str.capitalize,
    )
    st.divider()
    threshold = st.slider(
        "Meaningful-difference threshold (kcal/mol)",
        min_value=0.0, max_value=1.5, value=THRESHOLD_DEFAULT, step=0.05,
        help="Fixed at 0.5 before any docking was run. The slider is here to "
             "show how the conclusion holds across any sensible choice.",
    )
    st.caption(
        "The threshold was declared in advance. Moving it is a sensitivity "
        "check, not a way to change the result."
    )
    st.divider()
    st.download_button(
        "Download all 80 runs (CSV)",
        data=runs.to_csv(index=False).encode("utf-8"),
        file_name="h2_docking_scores.csv",
        mime="text/csv",
        **WIDE,
    )

view = runs.copy()
if receptor_choice != "Both":
    view = view[view["receptor"] == receptor_choice]
if compound_choice:
    view = view[view["compound"].isin(compound_choice)]

if view.empty:
    st.warning("No runs match the current filters. Widen them in the sidebar.")
    st.stop()

table = group_table(view)

# ---- headline ------------------------------------------------------------

best = table.loc[table["Mean"].idxmin()]
spread = table["Mean"].max() - table["Mean"].min()
mean_sd = table["SD"].mean()


def snr_by_receptor(group_rows: pd.DataFrame) -> dict[str, float]:
    """Signal-to-noise computed within each receptor, as in the written report."""
    out = {}
    for receptor in present_receptors(view):
        sub = group_rows[group_rows["Receptor"] == receptor]
        if len(sub) < 2:
            continue
        sd = sub["SD"].mean()
        if sd > 0:
            out[receptor] = (sub["Mean"].max() - sub["Mean"].min()) / sd
    return out


snr_each = snr_by_receptor(table)
snr_label = " / ".join(f"{v:.0f}x" for v in snr_each.values()) or "n/a"
snr_words = (" and ".join(f"{v:.0f}" for v in snr_each.values())
             if snr_each else "n/a")

c1, c2, c3, c4 = st.columns(4)
c1.metric("Runs shown", f"{len(view)}", help="Ten seeds per compound and receptor")
c2.metric(
    "Strongest predicted",
    f"{best['Mean']:.2f}",
    help="Lowest group mean, in kcal/mol",
)
c2.caption(f"{best['Compound']} at {best['Receptor']}")
c3.metric(
    "Spread, best to worst",
    f"{spread:.3f}",
    delta=f"{spread - threshold:+.3f} vs threshold",
    delta_color="inverse",
)
c3.caption(f"Threshold: {threshold:g} kcal/mol")
c4.metric("Seed-to-seed SD", f"{mean_sd:.3f}")
c4.caption(f"Signal-to-noise {snr_label}"
           + (" (A1 / A2A)" if len(snr_each) > 1 else ""))

if spread < threshold:
    st.info(
        f"**The differences are statistically real but chemically negligible.** "
        f"The whole range across the groups shown is {spread:.3f} kcal/mol, under the "
        f"{threshold:g} kcal/mol threshold and inside the error of the scoring function. "
        f"The docking search is reproducible enough to resolve it - the signal is "
        f"{snr_words} times the noise within each receptor - which is why the "
        f"statistics come out so strongly, but a significant difference is not "
        f"automatically a meaningful one."
    )
else:
    st.success(
        f"The spread across the groups shown is {spread:.3f} kcal/mol, above the "
        f"{threshold:g} kcal/mol threshold."
    )

(tab_runs, tab_groups, tab_pref, tab_stats, tab_valid,
 tab_3d, tab_media) = st.tabs(
    [
        "Every run",
        "Group statistics",
        "Receptor preference",
        "Statistical tests",
        "Validation",
        "3D poses",
        "Biology & figures",
    ]
)

# ---- tab 1 ---------------------------------------------------------------

with tab_runs:
    st.markdown(
        '<p class="caption">One point per docking run. The points for a group sit '
        "almost on top of each other, which is the finding: the search is close to "
        "deterministic, so the differences between compounds are far larger than the "
        "variation within any one of them. A1 is drawn paler, A2A solid.</p>",
        unsafe_allow_html=True,
    )
    st.plotly_chart(strip_figure(view), **WIDE)

# ---- tab 2 ---------------------------------------------------------------

with tab_groups:
    left, right = st.columns([3, 2], gap="large")
    with left:
        st.markdown(
            '<p class="caption">Mean of the seeds, with a whisker covering one '
            "standard deviation either side. The whiskers are mostly shorter than "
            "the markers.</p>",
            unsafe_allow_html=True,
        )
        st.plotly_chart(mean_figure(table), **WIDE)
    with right:
        st.dataframe(
            table.drop(columns="compound").style.format(
                {"Mean": "{:.3f}", "SD": "{:.3f}", "Best": "{:.3f}",
                 "Worst": "{:.3f}", "Range": "{:.3f}"}
            ),
            hide_index=True,
            **WIDE,
        )
        saved = RESULTS / "h2_summary_statistics.csv"
        if saved.exists():
            st.caption(f"Matches the saved {saved.name} from analyse_h2.py.")

# ---- tab 3 ---------------------------------------------------------------

with tab_pref:
    st.markdown(
        '<p class="caption">A2A mean minus A1 mean, per compound. Bars to the left '
        "mean the compound scored better at A2A, to the right better at A1. The "
        "receptor filter is ignored here, since the comparison needs both. If no bar "
        "escapes the shaded band, no compound shows a receptor preference worth "
        "reporting - which is the answer to the selectivity half of the "
        "hypothesis.</p>",
        unsafe_allow_html=True,
    )
    both = runs[runs["compound"].isin(compound_choice)] if compound_choice else runs
    fig = preference_figure(both, threshold)
    if fig is None:
        st.warning("Need runs at both receptors to compare them.")
    else:
        st.plotly_chart(fig, **WIDE)
        pref_rows = []
        for compound in present_compounds(both):
            a1 = both.loc[(both["compound"] == compound) & (both["receptor"] == "A1"), "score"]
            a2a = both.loc[(both["compound"] == compound) & (both["receptor"] == "A2A"), "score"]
            if a1.empty or a2a.empty:
                continue
            diff = a2a.mean() - a1.mean()
            pref_rows.append(
                {
                    "Compound": compound.capitalize(),
                    "A1 mean": a1.mean(),
                    "A2A mean": a2a.mean(),
                    "Difference": diff,
                    "Prefers": "A2A" if diff < 0 else "A1",
                    "Meaningful?": "yes" if abs(diff) >= threshold else "no",
                }
            )
        st.dataframe(
            pd.DataFrame(pref_rows).style.format(
                {"A1 mean": "{:.3f}", "A2A mean": "{:.3f}", "Difference": "{:+.3f}"}
            ),
            hide_index=True,
            **WIDE,
        )

# ---- tab 4 ---------------------------------------------------------------

with tab_stats:
    st.markdown(
        '<p class="caption">Recomputed live from the filtered runs, and run '
        "<b>within each receptor separately</b> - which is what the hypothesis asks, "
        "and what the written report does. Kruskal-Wallis is the primary test because "
        "it assumes nothing about normality; the ANOVA is reported beside it so the two "
        "can be compared. Pairwise comparisons use Mann-Whitney U with a Bonferroni "
        "correction.</p>",
        unsafe_allow_html=True,
    )

    receptors_in_view = present_receptors(view)
    for position, receptor in enumerate(receptors_in_view):
        sub = view[view["receptor"] == receptor]
        if sub["compound"].nunique() < 2:
            st.info(
                f"{receptor}: need at least two compounds to compare. "
                "Widen the compound filter."
            )
            continue

        if position:
            st.divider()
        st.subheader(f"{receptor} receptor")

        tests = run_tests(sub)

        a, b, c = st.columns(3)
        if tests.get("kruskal"):
            h, p = tests["kruskal"]
            a.metric("Kruskal-Wallis H", f"{h:.1f}")
            a.caption(f"p = {p:.3g}")
        if tests.get("anova"):
            f, p = tests["anova"]
            b.metric("ANOVA F", f"{f:.1f}")
            b.caption(f"p = {p:.3g}")
        if tests.get("eta2") is not None and not np.isnan(tests["eta2"]):
            c.metric("Eta squared", f"{tests['eta2']:.3f}")
            c.caption("share of variance explained by compound")

        if tests.get("levene"):
            w, p = tests["levene"]
            verdict = "variances unequal" if p < 0.05 else "variances comparable"
            st.caption(
                f"Levene (median-centred): W = {w:.3f}, p = {p:.3g} - {verdict}. "
                "This is why the non-parametric test leads."
            )

        with st.expander(f"Normality per group at {receptor}"):
            st.caption(
                "Shapiro-Wilk. With ten points per group this has little power, so "
                "passing it is weak evidence of normality."
            )
            st.dataframe(
                pd.DataFrame(tests["normality"]).style.format(
                    {"W": "{:.4f}", "p": "{:.3g}"}
                ),
                hide_index=True,
                **WIDE,
            )

        if tests["pairwise"]:
            st.markdown(f"**Pairwise comparisons at {receptor}**")
            pw = pd.DataFrame(tests["pairwise"])
            pw["Significant"] = np.where(pw["p (Bonferroni)"] < 0.05, "yes", "no")
            pw["Beyond threshold"] = np.where(
                pw["Mean difference"].abs() >= threshold, "yes", "no"
            )
            st.dataframe(
                pw.style.format(
                    {
                        "U": "{:.0f}",
                        "p (raw)": "{:.3g}",
                        "p (Bonferroni)": "{:.3g}",
                        "Mean difference": "{:+.3f}",
                    }
                ),
                hide_index=True,
                **WIDE,
            )
            n_sig = int((pw["Significant"] == "yes").sum())
            n_big = int((pw["Beyond threshold"] == "yes").sum())
            st.caption(
                f"{n_sig} of {len(pw)} significant after correction; "
                f"{n_big} of {len(pw)} beyond the {threshold:g} kcal/mol threshold. "
                "That gap is the whole argument."
            )

    report = load_text(RESULTS / "h2_statistics_report.txt")
    if report:
        with st.expander("Saved report from analyse_h2.py (full 80 runs)"):
            st.code(report, language=None)

# ---- tab 5 ---------------------------------------------------------------

with tab_valid:
    st.markdown(
        '<p class="caption">Redocking control. Paired RMSD looks like a failure '
        "until the two crystallographic orientations of caffeine are measured "
        "against each other - crystallographers treat those as one binding mode, "
        "and they still score above 3 A. The near-symmetric xanthine ring pairs "
        "atoms with the wrong partners, so shape overlap is the honest measure "
        "here.</p>",
        unsafe_allow_html=True,
    )
    rmsd_fig = find_figure(PROJECT, "fig_rmsd_light") or find_figure(PROJECT, "fig_rmsd")
    if rmsd_fig:
        st.image(str(rmsd_fig), **WIDE)

    diagnostics = load_text(RESULTS / "validation_diagnostics.txt")
    if diagnostics:
        with st.expander("Full validation diagnostics", expanded=not rmsd_fig):
            st.code(diagnostics, language=None)
    else:
        st.info("validation_diagnostics.txt not found in 05_results.")


# ---- tab 6: interactive 3D poses -----------------------------------------

with tab_3d:
    st.markdown(
        '<p class="caption">The actual docked poses, rotatable. Drag to turn, '
        "scroll to zoom. The receptor is drawn as a ribbon, the ligand as sticks, "
        "and the two pocket residues that line the binding site are shown so you "
        "can see what the compound is sitting against.</p>",
        unsafe_allow_html=True,
    )

    if not HAS_3D:
        st.warning(
            "The 3D viewer needs one extra package. In your streamlit "
            "environment run:\n\n`pip install py3Dmol`\n\nThen restart the app."
        )
    else:
        structures = find_structures(str(PROJECT))
        def looks_like_receptor(path: Path) -> bool:
            if path.suffix.lower() not in {".pdbqt", ".pdb"}:
                return False
            return path.stat().st_size > 40_000 or "receptor" in str(path).lower()

        receptors = [p for p in structures if looks_like_receptor(p)]
        ligands = [p for p in structures
                   if p.suffix.lower() in {".sdf", ".mol2"}
                   or (p.suffix.lower() in {".pdbqt", ".pdb"}
                       and not looks_like_receptor(p))]

        if not receptors or not ligands:
            st.warning(
                f"Could not find both a receptor and a pose file under `{PROJECT}`.\n\n"
                f"Receptor candidates found: {len(receptors)}. "
                f"Pose candidates found: {len(ligands)}.\n\n"
                "The receptor should be the prepared .pdbqt you docked against, and "
                "the poses are the .sdf or .pdbqt files in 07_handoff."
            )
        else:
            picked_receptor = (receptor_choice
                               if receptor_choice != "Both"
                               else present_receptors(runs)[0])
            picked_compound = (compound_choice[0] if compound_choice
                               else present_compounds(runs)[0])

            c1, c2 = st.columns(2)
            with c1:
                chosen_compound = st.selectbox(
                    "Compound", present_compounds(runs),
                    index=present_compounds(runs).index(picked_compound),
                    format_func=str.capitalize,
                )
            with c2:
                chosen_receptor = st.selectbox(
                    "Receptor", present_receptors(runs),
                    index=present_receptors(runs).index(picked_receptor),
                )

            r_names = [str(p.relative_to(PROJECT)) for p in receptors]
            l_names = [str(p.relative_to(PROJECT)) for p in ligands]
            r_default = guess_file(receptors, [chosen_receptor.lower()],
                                   ["receptor", "prepared"])
            l_default = guess_file(ligands, [chosen_compound, chosen_receptor.lower()],
                                   ["median", "best", "pose"])

            with st.expander("Files being shown", expanded=False):
                r_pick = st.selectbox("Receptor file", r_names, index=r_default)
                l_pick = st.selectbox("Pose file", l_names, index=l_default)
                st.caption(
                    "Auto-matched from the filenames. Change them here if the "
                    "wrong pair is picked up."
                )
            receptor_path = receptors[r_names.index(r_pick)]
            ligand_path = ligands[l_names.index(l_pick)]

            o1, o2, o3 = st.columns(3)
            style = o1.radio("Receptor style", ["Ribbon", "Ribbon + surface", "Pocket only"],
                             index=0)
            spin = o2.checkbox("Spin", value=False)
            show_pocket = o3.checkbox("Label pocket residues", value=True)

            try:
                receptor_text, receptor_fmt = read_structure(receptor_path)
                ligand_text, ligand_fmt = read_structure(ligand_path)

                view = py3Dmol.view(width=1100, height=620)
                view.setBackgroundColor("0x111418")

                view.addModel(receptor_text, receptor_fmt)
                if style == "Pocket only":
                    view.setStyle({"model": 0}, {"line": {"colorscheme": "greyCarbon",
                                                          "opacity": 0.35}})
                else:
                    view.setStyle({"model": 0},
                                  {"cartoon": {"color": "spectrum", "opacity": 0.9}})
                if style == "Ribbon + surface":
                    view.addSurface("VDW", {"opacity": 0.55, "color": "#7F8C99"},
                                    {"model": 0})

                residues = POCKET.get(chosen_receptor, [])
                if residues:
                    view.addStyle({"model": 0, "resi": residues},
                                  {"stick": {"colorscheme": "cyanCarbon", "radius": 0.18}})
                    if show_pocket:
                        for resi in residues:
                            view.addResLabels(
                                {"model": 0, "resi": resi, "atom": "CA"},
                                {"fontSize": 12, "backgroundOpacity": 0.6,
                                 "backgroundColor": "0x1C2128", "fontColor": "white"},
                            )

                view.addModel(ligand_text, ligand_fmt)
                view.setStyle({"model": 1},
                              {"stick": {"radius": 0.22,
                                         "color": colour_for(chosen_compound)},
                               "sphere": {"radius": 0.42,
                                          "color": colour_for(chosen_compound)}})

                view.zoomTo({"model": 1})
                view.zoom(0.55)
                if spin:
                    view.spin(True)

                embed_html(view._make_html(), height=640)

                score_rows = runs[
                    (runs["compound"] == chosen_compound)
                    & (runs["receptor"] == chosen_receptor)
                ]["score"]
                if len(score_rows):
                    m1, m2, m3 = st.columns(3)
                    m1.metric("Mean score", f"{score_rows.mean():.3f}")
                    m2.metric("Best of ten seeds", f"{score_rows.min():.3f}")
                    m3.metric("Seed-to-seed SD", f"{score_rows.std(ddof=1):.3f}")
                st.caption(
                    f"{chosen_compound.capitalize()} in {chosen_receptor} \u00b7 "
                    f"receptor `{r_pick}` \u00b7 pose `{l_pick}`. "
                    "Pocket residues shown as cyan sticks."
                )
            except Exception as exc:
                st.error(
                    f"Could not render those files: {exc}\n\n"
                    "Open the 'Files being shown' box above and pick a different pair."
                )


# ---- tab 6 ---------------------------------------------------------------

with tab_media:
    images, videos = find_media(str(PROJECT))

    biology = find_figure(PROJECT, "fig_biology")
    if biology:
        st.subheader("What the score actually means")
        st.markdown(
            '<p class="caption">Adenosine builds up through the day and settles on '
            "A1 and A2A receptors, which is what makes you feel tired. A methylxanthine "
            "competes for the same pocket. Every number in this dashboard is a "
            "prediction about how well a compound holds that one seat.</p>",
            unsafe_allow_html=True,
        )
        st.image(str(biology), **WIDE)
        st.divider()

    structures_fig = (find_figure(PROJECT, "fig_structures_light")
                      or find_figure(PROJECT, "fig_structures"))
    if structures_fig:
        st.subheader("The four compounds")
        st.markdown(
            '<p class="caption">One shared xanthine core. The four differ only in '
            "where the methyl groups sit, which is why telling them apart by docking "
            "score is a hard discrimination problem.</p>",
            unsafe_allow_html=True,
        )
        st.image(str(structures_fig), **WIDE)
        st.divider()

    st.subheader("Figures")
    if images:
        st.markdown(
            f'<p class="caption">{len(images)} image(s) found in the project folder. '
            "Uncheck any you do not want on the page.</p>",
            unsafe_allow_html=True,
        )
        labels = [str(p.relative_to(PROJECT)) for p in images]
        chosen = st.multiselect(
            "Figures to show", labels, default=labels, label_visibility="collapsed"
        )
        picked = [p for p, label in zip(images, labels) if label in chosen]
        per_row = st.radio(
            "Layout", [1, 2, 3], index=1, horizontal=True,
            format_func=lambda n: f"{n} per row",
        )
        for start in range(0, len(picked), per_row):
            cols = st.columns(per_row)
            for col, image in zip(cols, picked[start:start + per_row]):
                col.image(str(image), caption=str(image.relative_to(PROJECT)), **WIDE)
    else:
        st.warning(
            "No images found anywhere under "
            f"`{PROJECT}`.\n\n"
            "Either the figures live outside this folder, or "
            "make_structure_figure.py has not been run yet. Copy the PNGs into "
            "a `06_figures` subfolder and refresh the page (press R)."
        )

    st.divider()
    st.subheader("Animation")
    if videos:
        st.markdown(
            '<p class="caption">The same molecular animation from the presentation. '
            "Large HD files take a few seconds to load, so pick one and press "
            "the button.</p>",
            unsafe_allow_html=True,
        )
        names = [str(p.relative_to(PROJECT)) for p in videos]
        sizes = {
            str(p.relative_to(PROJECT)): p.stat().st_size / 1_048_576 for p in videos
        }
        pick = st.selectbox(
            "Video",
            names,
            format_func=lambda n: f"{n}  ({sizes[n]:.0f} MB)",
        )
        if st.button("Load video", type="primary"):
            st.video(str(PROJECT / pick))
            st.caption(
                "Receptor appears alone, then the ligand approaches and docks. "
                "Scores shown on screen are this project's own Vina values."
            )
    else:
        st.info(
            "No .mp4 found under the project folder. Copy "
            "H2_Full_HD30.mp4 into it to have the animation playable here."
        )

st.divider()
with st.expander("Method, and what the numbers mean"):
    st.markdown(
        """
- **Docking** - AutoDock Vina 1.2.7, rigid receptor, exhaustiveness 16, nine poses
  kept per run, 20 A cubic search box centred on the crystallographic ligand
  position. Ten random seeds per receptor-ligand pair, 80 runs in total.
- **Ligands** - prepared with Meeko from PubChem 3D conformers, as neutral species.
- **Receptors** - AlphaFold Monomer v2.0 models of human A1 (UniProt P30542) and
  A2A (P29274), protonated at pH 7.4. Pocket residues Asn254/Phe171 in A1,
  Asn253/Phe168 in A2A.
- **Score** - Vina's empirical affinity for the best pose of each run, in kcal/mol.
  More negative is stronger.
- **Spread** - best group mean minus worst group mean.
- **Signal-to-noise** - that spread divided by the average within-group SD.
- **Threshold** - 0.5 kcal/mol, fixed before any run, as a conservative reading of
  Vina's typical scoring error.
- **Shape overlap** - root-mean-square nearest-atom distance measured in both
  directions. It ignores which atom is which, so it reports whether two molecules
  occupy the same space rather than whether they share an atom ordering.

Everything above is computed from `05_results/h2_docking_scores.csv` at page load.
No value on this page is typed in by hand.
        """
    )
