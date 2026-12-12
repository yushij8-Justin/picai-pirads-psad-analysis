#!/usr/bin/env python3
"""Fetch the exact public PI-CAI clinical marksheet used in this analysis."""

import base64
import hashlib
import json
import urllib.request
from pathlib import Path


BLOB_SHA = "8c0e1ab6693edcc721375209d759032d0d5c6cce"
EXPECTED_SHA256 = "23eab23790886258440b4af2842733332003f2c59f0a007b1e7b6b44572cf0ae"
URL = f"https://api.github.com/repos/DIAGNijmegen/picai_labels/git/blobs/{BLOB_SHA}"
DESTINATION = Path(__file__).resolve().parent / "raw/marksheet.csv"


def main():
    request = urllib.request.Request(
        URL,
        headers={"Accept": "application/vnd.github+json", "User-Agent": "picai-psad-reproduction"},
    )
    with urllib.request.urlopen(request, timeout=30) as response:
        blob = json.load(response)
    if blob.get("sha") != BLOB_SHA or blob.get("encoding") != "base64":
        raise RuntimeError("PI-CAI blob identity or encoding differs from the frozen source")
    data = base64.b64decode(blob["content"])
    if hashlib.sha256(data).hexdigest() != EXPECTED_SHA256:
        raise RuntimeError("PI-CAI clinical marksheet hash mismatch; no file was written")
    DESTINATION.parent.mkdir(parents=True, exist_ok=True)
    DESTINATION.write_bytes(data)
    print(f"Verified {len(data)} bytes at {DESTINATION}; SHA-256 {EXPECTED_SHA256}")


if __name__ == "__main__":
    main()
