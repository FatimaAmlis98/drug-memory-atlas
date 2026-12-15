"""Presentation helpers for the Streamlit app: styling, page headers, cards and callouts.

Colours for the light and dark themes live in .streamlit/config.toml. The custom panels here never
hard-code a background or text colour: they tint with `currentColor`, so they follow whichever theme
the viewer picks in the app menu (⋮ → Settings) without a rerun. Charts use Streamlit's own Plotly
theme, which also switches on the client.

Only presentation lives here. Every number passed in comes from app/data.py, which reads the
pipeline's result files.
"""

from __future__ import annotations

import re
from collections.abc import Iterable
from dataclasses import dataclass
from html import escape
from pathlib import Path

import streamlit as st

ASSETS = Path(__file__).resolve().parent / "assets"
REPO_URL = "https://github.com/FatimaAmlis98/drug-memory-atlas"

_CSS = "<style>" + (ASSETS / "style.css").read_text() + "</style>"


def setup(title: str, icon: str = ":material/biotech:") -> None:
    """Page config plus the shared stylesheet. Safe to call from every page (and more than once)."""
    st.set_page_config(
        page_title=f"{title} · Drug Memory Atlas" if title != "Drug Memory Atlas" else title,
        page_icon=icon,
        layout="wide",
        menu_items={
            "About": (
                "**Drug Memory Atlas** is an evidence-graded re-analysis of post-treatment cell-state persistence "
                f"in public cancer data. Code, results and methods: {REPO_URL}"
            ),
            "Report a bug": f"{REPO_URL}/issues",
        },
    )
    st.html(_CSS)


def _md(text: str) -> str:
    """Escape text, then allow **bold** and `code` so captions keep their emphasis."""

    out = escape(text)
    out = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", out)
    out = re.sub(r"`(.+?)`", r"<code>\1</code>", out)
    return out


def hero(title: str, lead: str, eyebrow: str, pills: Iterable[str | tuple[str, str]] = ()) -> None:
    chips = []
    for p in pills:
        if isinstance(p, tuple):
            chips.append(f'<span class="dma-pill"><a href="{escape(p[1])}" target="_blank">{escape(p[0])}</a></span>')
        else:
            chips.append(f'<span class="dma-pill">{escape(p)}</span>')
    st.html(
        f'<div class="dma-hero"><div class="dma-eyebrow">{escape(eyebrow)}</div>'
        f"<h1>{escape(title)}</h1><p class='dma-lead'>{_md(lead)}</p>"
        f'<div class="dma-pills">{"".join(chips)}</div></div>'
    )


def page_header(title: str, lead: str = "", eyebrow: str = "") -> None:
    """Page title block. Uses st.title so the page keeps a real <h1> and its anchor."""
    if eyebrow:
        st.html(f'<div class="dma-eyebrow" style="margin-bottom:-.6rem">{escape(eyebrow)}</div>')
    st.title(title, anchor=False)
    if not lead:
        st.html("<div style='height:.4rem'></div>")
    if lead:
        st.html(f"<p class='dma-lead' style='margin:-.4rem 0 1.2rem'>{_md(lead)}</p>")


def section(title: str, hint: str = "") -> None:
    st.html(f'<div class="dma-section"><h3>{escape(title)}</h3><span>{_md(hint)}</span></div>')


@dataclass
class Metric:
    label: str
    value: str
    unit: str = ""
    note: str = ""
    color: str | None = None


def metric_cards(items: Iterable[Metric]) -> None:
    cards = []
    for m in items:
        style = f' style="--stripe:{m.color}"' if m.color else ""
        unit = f"<small>{escape(m.unit)}</small>" if m.unit else ""
        note = f'<div class="dma-metric-note">{_md(m.note)}</div>' if m.note else ""
        cards.append(
            f'<div class="dma-card dma-stripe"{style}><div class="dma-metric-label">{escape(m.label)}</div>'
            f'<div class="dma-metric-value">{escape(m.value)}{unit}</div>{note}</div>'
        )
    st.html(f'<div class="dma-grid">{"".join(cards)}</div>')


def findings(items: Iterable[tuple[str, str]]) -> None:
    cards = [
        f'<div class="dma-card dma-finding"><div class="dma-num">{i}</div>'
        f"<div><h4>{escape(h)}</h4><p>{_md(body)}</p></div></div>"
        for i, (h, body) in enumerate(items, 1)
    ]
    grid = "grid-template-columns:repeat(auto-fit,minmax(340px,1fr))"
    st.html(f'<div class="dma-grid" style="{grid}">{"".join(cards)}</div>')


def evidence_ladder(levels: Iterable[tuple[str, str]], footnote: str = "") -> None:
    steps = [
        f'<div class="dma-step" style="--lvl:{i}"><b>{escape(code)}</b><span>{_md(text)}</span></div>'
        for i, (code, text) in enumerate(levels)
    ]
    foot = f'<div class="dma-metric-note" style="margin-top:.6rem">{_md(footnote)}</div>' if footnote else ""
    st.html(f'<div class="dma-ladder">{"".join(steps)}</div>{foot}')


_TONES = {"caveat": ("var(--dma-amber)", "!"), "note": ("var(--dma-blue)", "i"), "stop": ("var(--dma-red)", "×")}


def callout(body: str, title: str = "", kind: str = "caveat", bullets: Iterable[str] = ()) -> None:
    """A tinted panel for caveats and limits. `kind` is caveat (amber), note (blue) or stop (red)."""
    tone, icon = _TONES[kind]
    ttl = f'<b class="dma-ttl">{escape(title)}</b>' if title else ""
    lis = "".join(f"<li>{_md(b)}</li>" for b in bullets)
    ul = f"<ul>{lis}</ul>" if lis else ""
    text = _md(body) if body else ""
    st.html(
        f'<div class="dma-callout" style="--tone:{tone}"><div class="dma-ico">{icon}</div>'
        f"<div>{ttl}{text}{ul}</div></div>"
    )


def link_cards(items: Iterable[tuple[str, str, str]]) -> None:
    """Cards that link to other pages: (title, description, url path)."""
    cards = [
        f'<a class="dma-link" href="{escape(url)}" target="_self"><div class="dma-card">'
        f'<h4>{escape(t)}<span class="dma-arrow">→</span></h4><p>{_md(d)}</p></div></a>'
        for t, d, url in items
    ]
    st.html(f'<div class="dma-links">{"".join(cards)}</div>')


def sidebar_footer() -> None:
    st.sidebar.html(
        '<div class="dma-side-foot"><b>Light or dark?</b> Open the menu <span class="dma-kbd">⋮</span> at the top '
        "right, choose <b>Settings</b>, then <b>Light</b>, <b>Dark</b> or <b>System</b>.<br><br>"
        f'Every value is read from the pipeline\'s result files. <a href="{REPO_URL}" target="_blank">Code and '
        "results on GitHub ↗</a></div>"
    )


def fmt(x: float, nd: int = 2) -> str:
    return f"{x:.{nd}f}"
