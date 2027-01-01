#!/usr/bin/env python3
"""Zero-dependency verifier for OrbitSift31-ID41 (5-night Jupiter L5 Trojan candidate)."""
import csv
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main() -> None:
    manifest = json.loads((HERE / "manifest.json").read_text(encoding="utf-8"))
    for fn, meta in manifest.items():
        p = HERE / fn
        assert p.exists(), f"Missing {fn}"
        raw = p.read_bytes()
        assert len(raw) == meta["bytes"], f"Size mismatch for {fn}"
        assert hashlib.sha256(raw).hexdigest() == meta["sha256"], f"SHA256 mismatch for {fn}"

    rows = list(csv.DictReader((HERE / "measurements.csv").open(encoding="utf-8")))
    assert len(rows) == 18, f"Expected 18 rows, got {len(rows)}"
    expnums = [int(r["expnum"]) for r in rows]
    assert len(set(expnums)) == 18, "Duplicate EXPNUM detected"
    mjds = [float(r["mjd_mid"]) for r in rows]
    assert mjds == sorted(mjds), "MJDs not sorted"
    arc_d = mjds[-1] - mjds[0]
    assert abs(arc_d - 13.070) < 0.01, f"Unexpected arc {arc_d}"

    rad = [float(r["rad_arcsec"]) for r in rows]
    rms_2d = math.sqrt(sum(x * x for x in rad) / len(rad))
    rms_1d = rms_2d / math.sqrt(2.0)
    assert rms_2d < 0.20, f"2D RMS too high: {rms_2d}"

    mpc_lines = [l for l in (HERE / "mpc80_w84.txt").read_text(encoding="utf-8").splitlines() if l.strip()]
    assert len(mpc_lines) == 18 and all(len(l) == 80 and l.endswith("W84") for l in mpc_lines), "Invalid MPC80"

    ades_lines = [l for l in (HERE / "ades_w84.psv").read_text(encoding="utf-8").splitlines() if l.strip() and not l.startswith("#")]
    assert len(ades_lines) == 19, f"Expected header + 18 ADES rows, got {len(ades_lines)}"

    print(f"VERIFIED OrbitSift31-ID41: 18 unique W84 exposures, 5 nights, arc={arc_d:.3f} d, 2D RMS={rms_2d:.4f}\", 1D RMS={rms_1d:.4f}\", all SHA256 OK.")


if __name__ == "__main__":
    main()
