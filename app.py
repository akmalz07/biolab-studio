"""Zero-dependency HTTP & JSON API server for BioLab Studio.

Run:
    python app.py
Then open http://127.0.0.1:8081 in your browser.
"""

from __future__ import annotations

import argparse
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import urllib.parse

from bio_lab.alignment import needleman_wunsch, smith_waterman
from bio_lab.epidemic import simulate_seir
from bio_lab.genomics import (
    classify_point_mutation,
    gc_content,
    kyte_doolittle_profile,
    melting_temperature,
    molecular_weight_kda,
    transcribe,
    translate,
)

WEB_DIR = Path(__file__).resolve().parent / "web"


class BioLabHandler(SimpleHTTPRequestHandler):
    extensions_map = {
        **SimpleHTTPRequestHandler.extensions_map,
        ".js": "application/javascript; charset=utf-8",
        ".mjs": "application/javascript; charset=utf-8",
        ".css": "text/css; charset=utf-8",
        ".html": "text/html; charset=utf-8",
    }

    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=str(WEB_DIR), **kwargs)

    def _send_json(self, payload: dict, status: int = 200) -> None:
        raw = json.dumps(payload).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(raw)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(raw)

    def do_GET(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        if parsed.path == "/api/health":
            self._send_json({"status": "ok", "engine": "numpy-biolab-studio"})
            return
        super().do_GET()

    def do_POST(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        length = int(self.headers.get("Content-Length", "0"))
        body = self.rfile.read(length) if length > 0 else b"{}"
        try:
            data = json.loads(body.decode("utf-8"))
        except json.JSONDecodeError:
            self._send_json({"error": "Invalid JSON body"}, status=400)
            return

        try:
            if parsed.path == "/api/align":
                algo = str(data.get("algorithm", "needleman_wunsch")).lower()
                fn = smith_waterman if "smith" in algo else needleman_wunsch
                res = fn(
                    str(data.get("seq_a", "")),
                    str(data.get("seq_b", "")),
                    match=int(data.get("match", 2)),
                    mismatch=int(data.get("mismatch", -1)),
                    gap=int(data.get("gap", -2)),
                )
                self._send_json(
                    {
                        "algorithm": res.algorithm,
                        "aligned_a": res.aligned_a,
                        "aligned_b": res.aligned_b,
                        "midline": res.midline,
                        "score": res.score,
                        "identity_pct": res.identity_pct,
                        "gaps": res.gaps,
                        "path": res.path,
                    }
                )
                return

            if parsed.path == "/api/seir":
                res = simulate_seir(
                    r0=float(data.get("r0", 2.8)),
                    incubation_days=float(data.get("incubation_days", 4.0)),
                    infectious_days=float(data.get("infectious_days", 7.0)),
                    vaccinated_fraction=float(data.get("vaccinated_fraction", 0.0)),
                    distancing_reduction=float(data.get("distancing_reduction", 0.0)),
                    days=int(data.get("days", 160)),
                )
                self._send_json(res)
                return

            if parsed.path == "/api/genomics":
                wt = str(data.get("wt_dna", "ATGGTGCACCTGACTCCTGAGGAGAAG"))
                mut = str(data.get("mut_dna", wt))
                mrna = transcribe(mut)
                prot = translate(mrna)
                self._send_json(
                    {
                        "mrna": mrna,
                        "protein": prot,
                        "gc_content": gc_content(mut),
                        "tm_c": melting_temperature(mut),
                        "mw_kda": molecular_weight_kda(prot),
                        "hydropathy": kyte_doolittle_profile(prot),
                        "mutation": classify_point_mutation(wt, mut),
                    }
                )
                return

            self._send_json({"error": "Not found"}, status=404)
        except Exception as exc:
            self._send_json({"error": str(exc)}, status=400)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run BioLab Studio web server.")
    parser.add_argument("--host", default="127.0.0.1", help="Bind address")
    parser.add_argument("--port", type=int, default=8081, help="Port number")
    args = parser.parse_args()

    os.chdir(str(Path(__file__).resolve().parent))
    server = ThreadingHTTPServer((args.host, args.port), BioLabHandler)
    print(f"BioLab Studio running at http://{args.host}:{args.port}")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down BioLab Studio.")
        server.server_close()


if __name__ == "__main__":
    main()
