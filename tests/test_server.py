"""End-to-end integration tests for BioLab Studio web server, APIs, and DOM wiring."""

import json
from pathlib import Path
import re
import threading
import unittest
import urllib.request
from http.server import ThreadingHTTPServer

from app import BioLabHandler

ROOT = Path(__file__).resolve().parent.parent


class TestBioLabServerAndFrontend(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.server = ThreadingHTTPServer(("127.0.0.1", 0), BioLabHandler)
        cls.port = cls.server.server_address[1]
        cls.opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
        cls.thread = threading.Thread(target=cls.server.serve_forever, daemon=True)
        cls.thread.start()

    @classmethod
    def tearDownClass(cls) -> None:
        cls.server.shutdown()
        cls.server.server_close()

    def _post(self, path: str, payload: dict) -> dict:
        req = urllib.request.Request(
            f"http://127.0.0.1:{self.port}{path}",
            data=json.dumps(payload).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with self.opener.open(req) as resp:
            self.assertEqual(resp.status, 200)
            return json.loads(resp.read().decode("utf-8"))

    def test_dom_element_ids_exist(self) -> None:
        html = (ROOT / "web" / "index.html").read_text(encoding="utf-8")
        html_ids = set(re.findall(r'id="([^"]+)"', html))
        for js_file in (ROOT / "web" / "js").glob("*.js"):
            src = js_file.read_text(encoding="utf-8")
            for target_id in re.findall(r'getElementById\("([^"]+)"\)', src):
                self.assertIn(
                    target_id,
                    html_ids,
                    f"{js_file.name} references missing HTML id '{target_id}'",
                )

    def test_static_assets_served(self) -> None:
        assets = [
            "/",
            "/styles.css",
            "/js/main.js",
            "/js/alignment-ui.js",
            "/js/epidemic-ui.js",
            "/js/genomics-ui.js",
            "/api/health",
        ]
        for path in assets:
            with self.opener.open(f"http://127.0.0.1:{self.port}{path}") as resp:
                self.assertEqual(resp.status, 200)
                if path.endswith(".js"):
                    self.assertIn("javascript", resp.headers.get("Content-Type", ""))
                self.assertGreater(len(resp.read()), 0)

    def test_api_endpoints(self) -> None:
        al = self._post(
            "/api/align",
            {"algorithm": "smith_waterman", "seq_a": "AAACGTAAA", "seq_b": "TTTCGTTTT"},
        )
        self.assertEqual(al["aligned_a"], "CGT")
        self.assertEqual(al["score"], 6)

        seir = self._post("/api/seir", {"r0": 3.0, "vaccinated_fraction": 0.75})
        self.assertLess(seir["r_effective"], 1.0)

        gen = self._post(
            "/api/genomics",
            {
                "wt_dna": "ATGGTGCACCTGACTCCTGAGGAGAAG",
                "mut_dna": "ATGGTGCACCTGACTCCTGTGGAGAAG",
            },
        )
        self.assertEqual(gen["mutation"]["type"], "Missense")


if __name__ == "__main__":
    unittest.main(verbosity=2)
