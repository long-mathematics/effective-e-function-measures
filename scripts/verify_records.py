"""Compare regenerated records, verify stored certificates and replay pinned archives."""

import argparse
import json
import subprocess
import sys
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
PACKETS = (
    ("multiplicity/certificates", "multiplicity", 13),
    ("multiplicity/optimized_certificates", "optimized-multiplicity", 21),
    ("quantitative/certificates", "quantitative", 4),
)
EXAMPLES = (
    "effective_e_triple",
    "partial_e_triple_finite_scan",
    "partial_e_triple_optimized",
    "polyexponential_family",
    "bessel_selected_values",
)


def require(ok, label):
    if not ok:
        raise ValueError(label)


def read(path):
    return json.loads(path.read_bytes())


def compare(file, output, timing=False):
    expected, actual = read(file), read(output)
    if timing:
        for item in expected, actual:
            item.pop("elapsed_seconds", None)
    # Preserve JSON type distinctions (e.g. true versus 1).
    require(
        json.dumps(expected, sort_keys=True) == json.dumps(actual, sort_keys=True),
        f"Reproduction mismatch: {file}",
    )


def verify(root):
    sys.path.insert(0, str(root))
    from multiplicity import constant, optimized
    from quantitative import threshold

    checks = root / "tmp/checks"
    for (folder, subdir, n), verifier in zip(
        PACKETS, (constant, optimized, threshold), strict=True
    ):
        source = root / folder
        files = list(source.glob("*.certificate.json"))
        require(len(files) == n, folder)
        names = {"summary.json"}
        for cert in files:
            inp = cert.with_name(cert.name.replace(".certificate.", ".input."))
            names.update((cert.name, inp.name))
            if verifier is threshold:
                require(threshold.verify(read(inp), read(cert)), cert)
            else:
                require(verifier.verify_certificate(read(cert), read(inp))["verified"], cert)
        require(names == {p.name for p in source.glob("*.json")}, folder)
        for name in names:
            compare(source / name, checks / subdir / name)
    for key in EXAMPLES:
        name = key + "_results.json"
        compare(root / "examples" / name, checks / name, timing=True)
    print("84 JSON records matched, including 38 verified input/certificate pairs.")
    if root == ROOT:
        from examples.apery_cubic import finite_certificate
        from general.measure import compute

        examples = root / "examples"
        require(
            finite_certificate(10**100) == read(examples / "apery_cubic_finite_results.json"),
            "Apéry finite certificate",
        )
        require(
            compute(read(examples / "apery_cubic.input.json"))
            == read(examples / "apery_cubic_results.json"),
            "Apéry symbolic bound",
        )
        print("Both cubic Apéry results matched.")


def digest(data):
    return sha256(data).hexdigest()


def members(path, expected):
    require(digest(path.read_bytes()) == expected, path)
    with ZipFile(path) as archive:
        files = {name: archive.read(name) for name in archive.namelist()}
        require(len(files) == len(archive.namelist()), "Duplicate ZIP entry")
    return files


def check_archives():
    release = ROOT / "release"
    deposit = ROOT / "hexagon-deposit-v2"
    manifest = read(release / "release-manifest.json")
    for version, folder, bundle, bundle_sha, source_sha, index in (
        (
            "release candidate",
            release,
            "effective-measures-reproducibility.zip",
            "5984f00573ba0f266cc97f0f4f7a0d07dfa2ff4e93ddd53ddd2a550375fc9cae",
            "2a9642a0dafbbe4e12c8dc9d0b81aeb75e0ff09de926a7c88b632b2af6eed745",
            "REPRODUCIBILITY-MANIFEST.json",
        ),
        (
            "v2",
            deposit,
            "verification-files.zip",
            "32615c1ceedeb9d2ebffa6ffeec41bd039f49eca798a0cd73cd1682f592e9c33",
            "7115203649c5e66b40a3eaf733e53e2eef533efe618c48044f6afc8fed010cf8",
            "SHA256.json",
        ),
    ):
        print(f"Checking {version}", flush=True)
        files = members(folder / bundle, bundle_sha)
        source = members(folder / "effective-measures-source.zip", source_sha)
        require(
            {"paper/" + p: data for p, data in source.items()}
            == {p: data for p, data in files.items() if p.startswith("paper/")},
            "TeX tree",
        )
        expected = json.loads(files[index])
        if folder == release:
            expected = {p: record["sha256"] for p, record in expected["files"].items()}
            for archive, entries in ((bundle, files), ("effective-measures-source.zip", source)):
                outer = manifest["archives"][archive]
                require(digest((folder / archive).read_bytes()) == outer["sha256"], archive)
                require(
                    {p: {"bytes": len(v), "sha256": digest(v)} for p, v in entries.items()}
                    == outer["files"],
                    archive,
                )
            # The current working PDF is v2. The original lives inside the older bundle.
            for p, rec in manifest["deliverables"].items():
                data = files[p] if p.startswith("output/") else (ROOT / p).read_bytes()
                require(digest(data) == rec["sha256"] and len(data) == rec["bytes"], p)
        else:
            require(
                read(deposit / "submission-status.json")["sourceArchiveSha256"] == source_sha,
                "v2 submitted source hash",
            )
            pdf_hash = "0431061763a305329523a03f4d9fcd7dd5ac14acea66d0b55d941ccbe6835f46"
            require(digest((deposit / "effective-measures.pdf").read_bytes()) == pdf_hash, "v2 PDF")
        require(expected == {p: digest(v) for p, v in files.items() if p != index}, index)
        # Run only the pinned bytes. The separate interpreter imports that snapshot's modules.
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            for p, data in files.items():
                out = root / p
                require(out.resolve().is_relative_to(root.resolve()), p)
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_bytes(data)
            subprocess.run(
                [
                    "make",
                    "PYTHON=" + sys.executable,
                    "examples",
                    "multiplicity-check",
                    "optimization-check",
                ],
                cwd=root,
                check=True,
            )
            subprocess.run([sys.executable, __file__, "--snapshot", tmp], cwd=root, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--archives", action="store_true", help="rebuild both historical snapshots")
    group.add_argument("--snapshot", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    if args.archives:
        check_archives()
    else:
        verify(args.snapshot or ROOT)
