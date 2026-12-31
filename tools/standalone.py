"""Emit one offline lab document. Verify embedded script bytes and asset references."""

import argparse
import base64
import hashlib
import re
from html.parser import HTMLParser
from pathlib import Path

WEB = Path(__file__).resolve().parents[1] / "lightcone/web"


def uri(mime, name):
    return "data:" + mime + ";base64," + base64.b64encode((WEB / name).read_bytes()).decode("ascii")


class Validate(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = set()
        self.sources = []
        self.scripts = []
        self.active = False

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            if attrs["id"] in self.ids:
                raise ValueError("duplicate element " + attrs["id"])
            self.ids.add(attrs["id"])
        for key in ["src", "href"]:
            if key in attrs and not attrs[key].startswith("data:"):
                if (
                    tag == "a"
                    and key == "href"
                    and attrs[key] == "https://github.com/nazeeh111/LIGHTCONE"
                ):
                    continue
                self.sources.append(attrs[key])
        self.active = tag == "script" and "type" not in attrs

    def handle_data(self, data):
        if self.active:
            self.scripts.append(hashlib.sha256(data.encode()).hexdigest())

    def handle_endtag(self, tag):
        if tag == "script":
            self.active = False


def build(destination=None):
    html = (WEB / "index.html").read_text()
    css, count = re.subn(
        r"""url\(\s*["']?PublicSans\.ttf["']?\s*\)""",
        lambda _: 'url("' + uri("font/ttf", "PublicSans.ttf") + '")',
        (WEB / "lab.css").read_text(),
    )
    if count != 1 or re.search(
        r"""url\(\s*["']?(?!["']?data:)""", css.replace('url("data:', "url(data:")
    ):
        raise ValueError("unresolved asset in laboratory CSS")
    html = re.sub(
        r'<link rel="stylesheet" href="lab.css"\s*/?>', lambda _: "<style>" + css + "</style>", html
    )
    html = html.replace('href="mark.svg"', 'href="' + uri("image/svg+xml", "mark.svg") + '"')
    html = html.replace('src="mark.svg"', 'src="' + uri("image/svg+xml", "mark.svg") + '"')
    scripts = re.findall(r'<script defer src="([^"]+)"></script>', html)
    if len(scripts) != 12 or len(set(scripts)) != len(scripts):
        raise ValueError("incomplete or duplicate laboratory script list")
    signature = []
    for file in scripts:
        html = html.replace('<script defer src="' + file + '"></script>', "")
        code = (WEB / file).read_text()
        if "</script" in code.lower():
            raise ValueError("unexpected script terminator")
        signature.append(hashlib.sha256(code.encode()).hexdigest())
        html = html.replace("</body>", "<script>" + code + "</script>\n</body>")
    html = html.replace(
        "<head>",
        """<head>
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src data:; style-src 'unsafe-inline'; script-src 'unsafe-inline'; font-src data:; connect-src 'none'">""",
    )
    html = html.replace("<body>", '<body data-offline="true">')
    license_text = (WEB / "PublicSans-OFL.txt").read_text()
    html = html.replace(
        "</body>",
        '<script type="text/plain" id="font-license">' + license_text + "</script></body>",
    )
    # Include attribution and the complete program license in the single-file distribution.
    from html import escape

    legal = "\n\n".join((WEB.parents[1] / f).read_text() for f in ("NOTICE.md", "LICENSE"))
    html = html.replace(
        "</body>", '<pre id="source-license" hidden>' + escape(legal) + "</pre></body>"
    )
    check = Validate()
    check.feed(html)
    check.close()
    if check.sources or check.scripts != signature:
        raise ArithmeticError("incomplete standalone assets")
    for name in ("scene.js", "lab.js", "experiments.js"):
        source = (WEB / name).read_text()
        lookups = set(re.findall(r"""(?:\$|el)\(["']([a-zA-Z0-9_-]+)["']\)""", source))
        dynamic = set(re.findall(r'id="([a-zA-Z0-9_-]+)"', source))
        missing = lookups - check.ids - dynamic
        if missing:
            raise ValueError(str(missing))
    if (
        "url(PublicSans.ttf)" in html
        or "<script defer src=" in html
        or 'data-offline="true"' not in html
    ):
        raise ValueError("document has external dependencies")
    destination = destination or WEB.parents[1] / "dist" / "LIGHTCONE.html"
    destination.parent.mkdir(exist_ok=True)
    destination.write_text(html)
    print(destination, len(check.ids), len(check.scripts), destination.stat().st_size)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    build(parser.parse_args().output)
