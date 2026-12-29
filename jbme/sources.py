"""Find and validate the three versioned input archives. No extraction required."""

import argparse
import hashlib
import os
import shutil
import tempfile
import time
from http.client import HTTPException
from pathlib import Path
from urllib.request import Request, urlopen

INPUTS = {
    "dataset.zip": {
        "doi": "10.6084/m9.figshare.28806086.v1",
        "url": "https://ndownloader.figshare.com/files/53704514",
        "bytes": 2188374385,
        "sha256": "03930b06b18e6007be04346315f4c2079a84ed27e9188ad1a8e68ef5d4d50205",
    },
    "interim.zip": {
        "doi": "10.5281/zenodo.8244887",
        "url": "https://zenodo.org/api/records/8244887/files/interim.zip/content",
        "bytes": 3025750473,
        "sha256": "cbcfc63afe7f3c6c60211926fcdc867e570694d9184632c4b8fb07dc74ccf2ce",
    },
    "processed.zip": {
        "doi": "10.5281/zenodo.8244887",
        "url": "https://zenodo.org/api/records/8244887/files/processed.zip/content",
        "bytes": 2637155,
        "sha256": "2c3f8826b323304b8e1611f3a0c0a5b1f102253b5d10c79c4471168b3f6ad51c",
    },
}


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify(path, spec):
    if path.stat().st_size != spec["bytes"]:
        raise ValueError(f"{path.name}: size mismatch, expected {spec['bytes']} bytes")
    if digest(path) != spec["sha256"]:
        raise ValueError(f"{path.name}: incorrect SHA-256, check the version and re-download")


CHUNK = 16 * 1024 * 1024


def download(target, spec):
    """Retrieve bounded ranges. Retry transient errors, verify, then publish atomically."""
    if target.exists():
        raise FileExistsError(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    size = spec["bytes"]
    if shutil.disk_usage(target.parent).free < size:
        raise OSError(f"Insufficient space for {target.name}")
    urls = [spec["url"]]
    if spec["doi"] == "10.5281/zenodo.8244887":
        urls.append(f"https://zenodo.org/records/8244887/files/{target.name}?download=1")
    print("Retrieving", target.name, flush=True)
    # A range is written only after receiving its exact size and position.
    with tempfile.TemporaryDirectory(prefix=".jbme-", dir=target.parent) as tmp:
        path = Path(tmp) / target.name
        with path.open("wb") as out:
            for start in range(0, size, CHUNK):
                end = min(size, start + CHUNK) - 1
                limit = end - start + 1
                for i in range(5):
                    req = Request(
                        urls[i % len(urls)],
                        headers={
                            "User-Agent": "headimu-cadence-reproduction/1.0",
                            "Range": f"bytes={start}-{end}",
                            "Accept-Encoding": "identity",
                        },
                    )
                    try:
                        with urlopen(req, timeout=120) as response:
                            expected = f"bytes {start}-{end}/{size}"
                            if response.status == 206:
                                if response.headers.get("Content-Range") != expected:
                                    raise OSError("Incorrect byte range")
                            elif response.status != 200 or limit != size:
                                raise OSError("Server did not return a byte range")
                            block = response.read(limit + 1)
                            if len(block) != limit:
                                raise OSError(f"Expected {limit} bytes, received {len(block)}")
                        break
                    except (OSError, HTTPException):
                        if i == 4:
                            raise
                        time.sleep(2**i)
                out.write(block)
                if (start // CHUNK) % 8 == 0:
                    print(f"  {end + 1:,} / {size:,}", flush=True)
        verify(path, spec)
        if target.exists():
            raise FileExistsError(target)
        os.replace(path, target)


def resolve(root, fetch=False):
    """Accept a flat folder or the download tree of the earlier analysis."""
    root = root.expanduser().resolve()
    paths = {name: root / name for name in INPUTS}
    if not any(p.exists() for p in paths.values()) and (root / "downloads/dataset.zip").is_file():
        paths = {
            name: root / ("downloads" if name == "dataset.zip" else "external/duogait") / name
            for name in INPUTS
        }
    for name, path in paths.items():
        spec = INPUTS[name]
        if path.is_file():
            verify(path, spec)
        elif fetch:
            download(path, spec)
        else:
            raise FileNotFoundError(f"Missing {path}. Supply the archive or pass --download.")
        print(f"Verified {name} ({spec['bytes']:,} bytes)", flush=True)
    return paths


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument(
        "--download",
        action="store_true",
        help="Fetch missing public archives, about 5.22 GB in total.",
    )
    args = parser.parse_args()
    resolve(args.data, args.download)
