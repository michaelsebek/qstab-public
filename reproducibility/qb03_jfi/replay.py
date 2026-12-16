#!/usr/bin/env python3
"""Verify the scalar examples accompanying the JFI polytope preprint.

Run with Python 3.10 or later, using only the Python standard library:

    python reproducibility/qb03_jfi/replay.py
    python reproducibility/qb03_jfi/replay.py --verify --output qstab_jfi_exact_results
    python reproducibility/qb03_jfi/replay.py --selection table1 --verify
    python reproducibility/qb03_jfi/replay.py --selection triangles --rerun

The default recomputes the exact gain coefficients and witnesses, then checks
all 13 stored certificate summaries against the article CSV. It does not
verify every certificate or repeat a subdivision search. --verify checks
the selected complete certificates in rational arithmetic. --rerun repeats
the selected searches, including unsuccessful trials, and compares their
subdivision trees, accepted proofs, rejected terminal intervals and counts.

Selections are all (13 runs), table1 (four runs at rates 0 and 3/4), and
triangles (20 triangles at rate 79/100). This last selection makes no claim
of stability for the whole family at that rate. The gain and witness checks
and all 13 summary checks are always performed.

Every distributed source digest is checked before imports. Original scripts
run from a temporary copy. Neither the stored certificates nor the MATLAB
path are modified. --output DIRECTORY additionally saves report.json,
report.txt and certificate_summary.csv. Existing files of these names in
that output directory are replaced. Failure exits with a nonzero status and,
when possible, saves the partial report with ok=false.

The exact scripts are example-specific. They are separate from the public
floating-point qstab algorithms and are not a general Python qstab port.
See README.md and sources.json for the article identity and source provenance.
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import datetime as dt
import hashlib
import importlib
import json
from pathlib import Path
import platform
import sys
import tempfile
import time
import traceback


BASE = Path(__file__).resolve().parent
SOURCE_MODULES = (
    "rational_separator", "generate", "verify", "gain", "witnesses", "reproduce"
)


def checked_inventory() -> tuple[dict, list[dict]]:
    """Return the declared source inventory after checking paths and bytes."""
    inventory = json.loads((BASE / "sources.json").read_text(encoding="utf-8"))
    if inventory.get("schema") != "qstab.qb03-jfi.source-inventory.1":
        raise ValueError("Unsupported JFI source inventory schema.")
    files = inventory["files"]
    seen = set()
    for item in files:
        relative = Path(item["path"])
        if (relative.is_absolute() or ".." in relative.parts or
                not relative.parts or relative.parts[0] != "source"):
            raise ValueError("Invalid source inventory path: " + str(relative))
        if relative in seen:
            raise ValueError("Duplicate source inventory path: " + str(relative))
        seen.add(relative)
        path = BASE / relative
        if path.is_symlink() or not path.is_file():
            raise FileNotFoundError("Missing regular source file: " + str(relative))
        data = path.read_bytes()
        if (len(data) != item["bytes"] or
                hashlib.sha256(data).hexdigest() != item["sha256"]):
            raise ValueError("Source fingerprint mismatch: " + str(relative))
    required = {Path("source") / (name + ".py") for name in SOURCE_MODULES}
    required.update({Path("source/comparison.csv"),
                     Path("source/gain_coefficients.csv"),
                     Path("source/witnesses.json")})
    if not required.issubset(seen):
        raise ValueError("The source inventory omits a required input.")
    return inventory, files


@contextlib.contextmanager
def temporary_sources(files):
    """Import only inventoried originals and restore Python state afterwards."""
    old_path = sys.path.copy()
    old_bytecode = sys.dont_write_bytecode
    previous = {name: sys.modules.get(name) for name in SOURCE_MODULES}
    try:
        with tempfile.TemporaryDirectory(prefix="qstab_jfi_") as directory:
            target = Path(directory)
            for item in files:
                relative = Path(item["path"])
                destination = target / relative
                destination.parent.mkdir(parents=True, exist_ok=True)
                destination.write_bytes((BASE / relative).read_bytes())
            source = target / "source"
            sys.path.insert(0, str(source))
            sys.dont_write_bytecode = True
            for name in SOURCE_MODULES:
                sys.modules.pop(name, None)
            modules = {name: importlib.import_module(name) for name in SOURCE_MODULES}
            yield source, modules
    finally:
        sys.path[:] = old_path
        sys.dont_write_bytecode = old_bytecode
        for name, old_module in previous.items():
            sys.modules.pop(name, None)
            if old_module is not None:
                sys.modules[name] = old_module


def selected(case, selection):
    sigma, mode, _ = case
    if selection == "all":
        return True
    if selection == "table1":
        return str(sigma) in {"0", "3/4"} and mode in {"full", "faces"}
    return mode == "triangles"


def run_checks(args, report):
    """Perform requested fresh checks while recording each completed result."""
    inventory, files = checked_inventory()
    report["article"] = inventory["article"]
    report["sourceInventory"] = {
        "sha256": hashlib.sha256((BASE / "sources.json").read_bytes()).hexdigest(),
        "verifiedFiles": len(files),
        "origin": inventory["origin"],
    }
    report["scope"]["sourceFilesVerified"] = len(files)
    print("Source fingerprints: %d verified." % len(files), flush=True)
    with temporary_sources(files) as (source, modules):
        gain = modules["gain"]
        witnesses = modules["witnesses"]
        reproduce = modules["reproduce"]
        verify = modules["verify"]
        generate = modules["generate"]

        report["gain"] = gain.check()
        report["scope"]["gainCoefficientsRecomputed"] = True
        if witnesses.results != json.loads((source / "witnesses.json").read_text()):
            raise ValueError("Recomputed witnesses differ from the article data.")
        report["witnesses"] = witnesses.results
        report["scope"]["witnessesRecomputed"] = True
        print("Exact gain coefficients and both witnesses: passed.", flush=True)

        rows = []
        records = []
        for case in reproduce.CASES:
            sigma, mode, depth = case
            path = source / "certificates" / reproduce.name(*case)
            data = json.loads(path.read_text(encoding="utf-8"))
            if (reproduce.F(data["shift_sigma"]), data["mode"],
                    data["settings"]["max_frequency_depth"]) != case:
                raise ValueError("Certificate identity mismatch: " + path.name)
            row = reproduce.summary(data)
            rows.append(row)
            records.append((case, path, data, row))
        with (source / "comparison.csv").open(newline="", encoding="utf-8") as stream:
            expected_rows = list(csv.DictReader(stream))
        if expected_rows != [{key: str(value) for key, value in row.items()}
                             for row in rows]:
            raise ValueError("Certificate summaries differ from comparison.csv.")
        report["certificateSummaries"] = rows
        report["scope"]["archivedSummariesChecked"] = len(rows)
        report["scope"]["summaryMeaning"] = (
            "Stored certificate counts, internally checked and compared with the "
            "article CSV. Unsuccessful trial counts are independently recomputed "
            "only by --rerun."
        )
        chosen = [record for record in records if selected(record[0], args.selection)]
        report["selectedCertificates"] = [record[1].name for record in chosen]
        report["scope"]["selectedCertificates"] = len(chosen)
        print("All 13 archived summaries agree with the article CSV.", flush=True)

        for case, path, data, row in chosen:
            if args.verify:
                print("Verifying exact proof: " + path.name, flush=True)
                result = verify.audit(path)
                if result["positive_bernstein_coefficients"] != row["positive_coefficients"]:
                    raise ValueError("Verified coefficient count mismatch: " + path.name)
                report["proofVerification"].append(generate.enc(result))
                report["scope"]["completeCertificatesVerified"] += 1
                print("  Exact proof passed: " + path.name, flush=True)
            if args.rerun:
                print("Repeating search: " + path.name, flush=True)
                with tempfile.TemporaryDirectory(prefix="qstab_jfi_search_") as directory:
                    old_out = generate.OUT
                    try:
                        generate.OUT = Path(directory)
                        generate.one_run(case[1], case[0], case[2])
                        rerun = json.loads((generate.OUT / path.name).read_text())
                    finally:
                        generate.OUT = old_out
                for key in ("roots", "leaves", "vertices", "endpoint_certificate", "terminal_failures"):
                    if rerun[key] != data[key]:
                        raise ValueError("Fresh search differs in %s: %s" % (key, path.name))
                actual = reproduce.summary(rerun)
                if actual != row:
                    raise ValueError("Fresh search counts differ: " + path.name)
                report["searchReproduction"].append({
                    "certificate": path.name,
                    "status": "SEARCH_REPRODUCED",
                    "actualSummary": actual,
                    "runtimeSeconds": rerun["summary"]["runtime_s"],
                    "comparison": "trees, leaves, vertices, endpoint, failed terminal intervals and summary",
                })
                report["scope"]["freshSearches"] += 1
                print("  Search reproduced: " + path.name, flush=True)

    checked_inventory()
    report["scope"]["sourceFilesUnchanged"] = True
    report["scope"]["all13ProofsVerified"] = report["scope"]["completeCertificatesVerified"] == 13
    report["scope"]["all13SearchCostsReproduced"] = report["scope"]["freshSearches"] == 13
    if args.verify and args.rerun:
        report["status"] = "EXACT_CERTIFICATES_AND_SEARCHES_OK"
    elif args.verify:
        report["status"] = "EXACT_CERTIFICATES_OK"
    elif args.rerun:
        report["status"] = "EXACT_SEARCHES_OK"
    else:
        report["status"] = "QUICK_CONSISTENCY_OK"
    report["ok"] = True


def text_report(report):
    scope = report["scope"]
    lines = [
        "qstab JFI scalar exact reproduction", "",
        "Status: " + report["status"],
        "Selection: " + report["selection"],
        "Python: " + report["runtime"]["python"],
        "Exact gain coefficients recomputed: " + str(scope["gainCoefficientsRecomputed"]),
        "Exact witnesses recomputed: " + str(scope["witnessesRecomputed"]),
        "Archived summaries checked: " + str(scope["archivedSummariesChecked"]),
        "Complete rational certificates verified: " + str(scope["completeCertificatesVerified"]),
        "Fresh subdivision searches reproduced: " + str(scope["freshSearches"]),
        "Original source files unchanged: " + str(scope["sourceFilesUnchanged"]),
        "Elapsed seconds: %.6f" % report["elapsedSeconds"], "",
        "A summary check alone does not verify a certificate or reproduce search costs.",
        "The triangles case certifies the 20 triangular faces, not their convex hull.",
        "This exact article check is separate from the floating-point MATLAB qstab routines.",
    ]
    if "error" in report:
        lines += ["", "Failure: " + report["error"]["message"]]
    return "\n".join(lines) + "\n"


def save_report(report, directory):
    destination = Path(directory).expanduser().resolve()
    if destination == (BASE / "source") or destination.is_relative_to(BASE / "source"):
        raise ValueError("The output directory must be outside the archived source folder.")
    destination.mkdir(parents=True, exist_ok=True)
    (destination / "report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    (destination / "report.txt").write_text(text_report(report), encoding="utf-8")
    rows = report.get("certificateSummaries", [])
    if rows:
        with (destination / "certificate_summary.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    return destination


def main(argv=None):
    if sys.version_info < (3, 10):
        raise RuntimeError("Python 3.10 or later is required.")
    if not __debug__:
        raise RuntimeError("Enable assertions: omit Python's -O and -OO switches.")
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--selection", choices=("all", "table1", "triangles"), default="all")
    parser.add_argument("--verify", action="store_true", help="audit each selected complete rational certificate")
    parser.add_argument("--rerun", action="store_true", help="repeat each selected exact subdivision search")
    parser.add_argument("--output", metavar="DIRECTORY", help="write portable reports to this directory")
    args = parser.parse_args(argv)
    started = time.monotonic()
    report = {
        "schema": "qstab.qb03-jfi.exact-report.1", "ok": False, "status": "CHECKS_INCOMPLETE",
        "startedUTC": dt.datetime.now(dt.timezone.utc).isoformat(),
        "runtime": {"python": platform.python_version(), "platform": platform.platform()},
        "selection": args.selection,
        "requested": {"verify": args.verify, "rerun": args.rerun},
        "scope": {
            "sourceFilesVerified": 0, "gainCoefficientsRecomputed": False,
            "witnessesRecomputed": False, "archivedSummariesChecked": 0,
            "selectedCertificates": 0, "completeCertificatesVerified": 0,
            "freshSearches": 0, "sourceFilesUnchanged": None,
            "all13ProofsVerified": False, "all13SearchCostsReproduced": False,
            "matlabInvoked": False, "arithmetic": "fractions.Fraction",
        },
        "proofVerification": [], "searchReproduction": [],
    }
    exit_code = 0
    try:
        run_checks(args, report)
    except (Exception, KeyboardInterrupt) as problem:
        report["status"] = "CHECKS_FAILED"
        report["error"] = {"type": type(problem).__name__, "message": str(problem),
                           "traceback": traceback.format_exc()}
        exit_code = 130 if isinstance(problem, KeyboardInterrupt) else 1
    report["elapsedSeconds"] = time.monotonic() - started
    print(text_report(report), flush=True)
    if args.output:
        try:
            destination = save_report(report, args.output)
            print("Reports: " + str(destination), flush=True)
        except Exception as problem:
            print("Report export failed: " + str(problem), file=sys.stderr, flush=True)
            exit_code = 1
    return exit_code


if __name__ == "__main__":
    sys.exit(main())
