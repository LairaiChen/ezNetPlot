"""Keep the two standalone ezNetPlot files in sync. Requires only Python 3."""
import argparse
import base64
from pathlib import Path
import re
import zlib

ROOT = Path(__file__).resolve().parents[1]
HTML = ROOT / "website/index.html"
R = ROOT / "R/ezNetPlot.R"
R_END = "# The small compressed web template below"
WEB_START = ".ez_web <- function() paste0("


def replace_script(html, script_id, text):
    pattern = r'(<script [^>]*id="' + script_id + r'">).*?(</script>)'
    if "</script" in text.lower():
        raise ValueError("Embedded text contains a script end tag")
    result, count = re.subn(pattern, lambda m: m[1] + "\n" + text + "\n" + m[2],
                            html, flags=re.S)
    if count != 1:
        raise ValueError(f"Expected exactly one {script_id} block")
    return result


def sync(check):
    # The editable R functions precede ez_interactive(). The HTML is the
    # viewer source. Never embed the demo data or the compressed template twice.
    r, html = R.read_text(encoding="utf-8"), HTML.read_text(encoding="utf-8")
    if r.count(R_END) != 1 or r.count(WEB_START) != 1:
        raise ValueError("Missing or duplicate R source markers")
    base, encoded = r.split(WEB_START)
    viewer = replace_script(html, "rSource", base.split(R_END)[0].rstrip())
    template = replace_script(viewer, "nc-data", "/*DATA*/").encode()
    # Compare decompressed content so different zlib versions can run --check.
    pieces = re.findall(r'^"([A-Za-z0-9+/=]+)"', encoded, flags=re.M)
    try:
        current = zlib.decompress(base64.b64decode("".join(pieces), validate=True))
    except (ValueError, zlib.error):
        current = None
    if check:
        if viewer != html or current != template:
            raise SystemExit("Embedded code is stale. Run python3 website/sync.py")
        return
    if viewer != html:
        HTML.write_text(viewer, encoding="utf-8")
    if current != template:
        data = base64.b64encode(zlib.compress(template, 9)).decode()
        chunks = ",\n".join(f'"{data[i:i+1600]}"' for i in range(0, len(data), 1600))
        R.write_text(base + WEB_START + "\n" + chunks + "\n)\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Check without writing files")
    sync(parser.parse_args().check)
