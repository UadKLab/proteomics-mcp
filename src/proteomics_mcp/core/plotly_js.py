"""How an HTML output loads plotly.js: from the CDN (the default), or embedded for offline and archival use."""

from __future__ import annotations

from functools import lru_cache

PLOTLY_CDN_URL = "https://cdn.plot.ly/plotly-2.35.2.min.js"


@lru_cache(maxsize=1)
def _bundled_plotly_js() -> tuple[str, str]:
    """The plotly.js the plotly package ships (no download), and its version."""
    from plotly.offline import get_plotlyjs, get_plotlyjs_version

    source = get_plotlyjs()
    # the bundle is placed inside a <script> element; a closing tag in it would end the element early
    return source.replace("</script", "<\\/script"), get_plotlyjs_version()


def plotly_script(embed_plotly: bool = False) -> str:
    """The <script> element that loads plotly.js.

    By default the page loads plotly.js from the CDN when it is opened (a network request; the page stays small).
    With embed_plotly the library is written into the page (about 4.8 MB), so it opens offline and keeps working if the
    CDN changes: for archives, supplements and machines without internet access.
    """
    if not embed_plotly:
        return f'<script src="{PLOTLY_CDN_URL}"></script>'
    source, version = _bundled_plotly_js()
    return f"<!-- plotly.js {version}, embedded (embed_plotly) -->\n<script>{source}</script>"
