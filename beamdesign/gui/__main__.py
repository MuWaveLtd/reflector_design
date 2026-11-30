"""python -m beamdesign.gui [--root PATH] [--port 8765] [--no-browser]"""
import argparse
from .server import serve


def main(argv=None):
    p = argparse.ArgumentParser(prog="beamdesign.gui", description="beamdesign web GUI (runs locally)")
    p.add_argument("--root", help="project folder holding designs/ (default: this checkout or the current folder)")
    p.add_argument("--port", type=int, default=8765)
    p.add_argument("--no-browser", action="store_true", help="do not open a browser window")
    a = p.parse_args(argv)
    serve(a.root, a.port, not a.no_browser)


if __name__ == "__main__":
    main()
