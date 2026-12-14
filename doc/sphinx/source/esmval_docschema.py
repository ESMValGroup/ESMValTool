"""Write the ESMValTool/ESMValCore overview SVG during the docs build.

The ESMValCore links in the diagram point to the docs of the ESMValCore release
that matches the ESMValTool ``release`` set in ``conf.py`` (the two projects
share version numbers), e.g. ``.../ESMValCore/en/v2.15.0/``.
"""

from pathlib import Path
from string import Template

from packaging.version import InvalidVersion, Version

CORE_DOCS = "https://docs.esmvaltool.org/projects/ESMValCore/en/"


def core_docs_url(release):
    """Base URL of the ESMValCore docs for a release; 'latest' for dev builds."""
    try:
        version = Version(release)
    except InvalidVersion:
        return f"{CORE_DOCS}latest/"
    if version.is_devrelease or version.local is not None:
        return f"{CORE_DOCS}latest/"
    return f"{CORE_DOCS}v{version.public}/"


def write_svg(app, exception):
    if exception is not None or app.builder.format != "html":
        return
    template = Path(app.confdir) / "figures" / "esmval_diagram.svg.in"
    output = Path(app.outdir) / "_static" / "esmval_diagram.svg"
    svg = Template(template.read_text(encoding="utf-8")).substitute(
        esmvalcore_url=core_docs_url(app.config.release)
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(svg, encoding="utf-8")


def setup(app):
    # build-finished runs after Sphinx has copied html_static_path, so the
    # generated file is not overwritten and nothing is written to the source tree.
    app.connect("build-finished", write_svg)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
