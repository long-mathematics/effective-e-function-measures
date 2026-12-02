#!/usr/bin/env python3
"""Build deterministic source/reproducibility archives and a SHA-256 manifest.

Run after the mathematical/program checks and the final PDF build. This
script packages their recorded results; it does not certify the proofs or
rerun the tests. Only explicitly listed project file types are included.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import zipfile


ROOT = Path(__file__).resolve().parents[1]
RELEASE = ROOT / "release"
STAMP = (2026, 12, 2, 0, 0, 0)
BASELINE = "dd5f092717e4e9b44c4246c8830791a1b01224fb"


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def file_info(data: bytes) -> dict[str, int | str]:
    return {"bytes": len(data), "sha256": digest(data)}


def write_json(path: Path, value: object) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def make_zip(path: Path, contents: dict[str, bytes]) -> dict[str, object]:
    for name in contents:
        if Path(name).is_absolute() or ".." in Path(name).parts or "\\" in name:
            raise ValueError(f"Unsafe archive name: {name}")
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as zf:
        for name, data in sorted(contents.items()):
            info = zipfile.ZipInfo(name, date_time=STAMP)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            zf.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    with zipfile.ZipFile(path) as zf:
        if zf.testzip() is not None:
            raise RuntimeError(f"CRC verification failed: {path}")
        if set(zf.namelist()) != set(contents):
            raise RuntimeError(f"Archive membership mismatch: {path}")
        for name, data in contents.items():
            if zf.read(name) != data:
                raise RuntimeError(f"Archive byte mismatch: {name}")
    return {
        **file_info(path.read_bytes()),
        "file_count": len(contents),
        "uncompressed_bytes": sum(map(len, contents.values())),
        "files": {name: file_info(data) for name, data in sorted(contents.items())},
    }


def source_contents() -> dict[str, bytes]:
    paper = ROOT / "paper"
    contents = {p.relative_to(paper).as_posix(): p.read_bytes() for p in paper.rglob("*.tex")}
    if "effective-measures.tex" not in contents:
        raise RuntimeError("Missing LaTeX entry point")
    for name, data in contents.items():
        for dependency in re.findall(r"\\(?:input|include)\{([^}]+)\}", data.decode("utf-8")):
            dependency = dependency if dependency.endswith(".tex") else dependency + ".tex"
            if dependency not in contents:
                raise RuntimeError(f"Unpackaged TeX input in {name}: {dependency}")
    return contents


def reproducibility_contents() -> dict[str, bytes]:
    contents = {"README.md": (RELEASE / "reproducibility-README.md").read_bytes()}
    for name in ("Makefile", "requirements-reproducibility.txt"):
        contents[name] = (ROOT / name).read_bytes()
    allowed = {".py", ".json", ".md", ".tex"}
    for directory in ("paper", "examples", "multiplicity", "quantitative", "notes", "scripts"):
        for path in (ROOT / directory).rglob("*"):
            if path.is_file() and path.suffix in allowed and "__pycache__" not in path.parts:
                contents[path.relative_to(ROOT).as_posix()] = path.read_bytes()
    for name in (
        "output/pdf/effective-measures.pdf",
        "release/README.md",
        "release/reproducibility-README.md",
        "release/submission-metadata.json",
        "release/verification-results.json",
        "release/pdf-verification.json",
    ):
        contents[name] = (ROOT / name).read_bytes()
    inner_manifest = {
        "scope": "SHA-256 of every archive member except this manifest itself",
        "baseline_commit": BASELINE,
        "files": {name: file_info(data) for name, data in sorted(contents.items())},
    }
    contents["REPRODUCIBILITY-MANIFEST.json"] = (
        json.dumps(inner_manifest, indent=2, sort_keys=True) + "\n"
    ).encode("utf-8")
    return contents


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-only", action="store_true", help="Prepare just the TeX upload for an isolated build")
    args = parser.parse_args()
    RELEASE.mkdir(exist_ok=True)
    source_name = "effective-measures-source.zip"
    source = make_zip(RELEASE / source_name, source_contents())
    if source["bytes"] > 100 * 1024**2 or source["bytes"] + source["uncompressed_bytes"] > 250 * 1024**2:
        raise RuntimeError("The source archive exceeds the checked Hexagon size limits")
    if args.source_only:
        print(json.dumps({source_name: {k: v for k, v in source.items() if k != "files"}}, sort_keys=True))
        return
    results = json.loads((RELEASE / "verification-results.json").read_text())
    pdf_results = json.loads((RELEASE / "pdf-verification.json").read_text())
    if results.get("all_checks_passed") is not True or pdf_results.get("all_checks_passed") is not True:
        raise RuntimeError("Recorded release verification is incomplete")
    repro_name = "effective-measures-reproducibility.zip"
    repro = make_zip(RELEASE / repro_name, reproducibility_contents())
    loose = (
        "output/pdf/effective-measures.pdf",
        "release/submission-metadata.json",
        "release/verification-results.json",
        "release/pdf-verification.json",
        "release/README.md",
    )
    manifest = {
        "schema_version": 1,
        "release_date": "2026-12-02",
        "status": "Prepared release candidate; not deposited on Hexagon",
        "baseline_commit": BASELINE,
        "hash_scope": "Archive bytes, all archive members, and listed loose deliverables; excludes this manifest itself",
        "archives": {source_name: source, repro_name: repro},
        "deliverables": {name: file_info((ROOT / name).read_bytes()) for name in loose},
    }
    write_json(RELEASE / "release-manifest.json", manifest)
    print(json.dumps({
        "source": {k: v for k, v in source.items() if k != "files"},
        "reproducibility": {k: v for k, v in repro.items() if k != "files"},
        "manifest": "release/release-manifest.json",
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
