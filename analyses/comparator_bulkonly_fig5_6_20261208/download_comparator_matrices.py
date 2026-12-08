"""Download and SHA-256-verify the Bulk2SC and bulk2scDiff annotated single-cell
.h5ad count matrices, pseudobulk archives, and Harmony 30D PCA embeddings from
GitHub Releases (paperhwi/PBISC_scRNAseq).

Uses only Python standard library modules (urllib, hashlib, csv, argparse).

Examples:
  python download_comparator_matrices.py --list
  python download_comparator_matrices.py --all
  python download_comparator_matrices.py --method bulk2sc bulk2scdiff_cal --cohort sepsis
  python download_comparator_matrices.py --out-dir ./downloaded_matrices --verify-only
"""
import argparse
import csv
import hashlib
from pathlib import Path
import sys
import urllib.request

REPO = "paperhwi/PBISC_scRNAseq"
RELEASE_TAG = "v2026.12.08-bulk2sc-bulk2scdiff-cells"
BASE_URL = f"https://github.com/{REPO}/releases/download/{RELEASE_TAG}"

PKG_ROOT = Path(__file__).resolve().parent
MANIFEST_CSV = PKG_ROOT / "provenance" / "release_bulk2sc_bulk2scdiff_manifest.csv"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def load_manifest() -> list[dict]:
    if not MANIFEST_CSV.exists():
        raise FileNotFoundError(f"Missing release manifest: {MANIFEST_CSV}")
    with MANIFEST_CSV.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def download_with_progress(url: str, dest: Path, expected_bytes: int) -> None:
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "PBISC-scRNAseq-downloader/1.0"})
    downloaded = 0
    with urllib.request.urlopen(req) as resp, tmp.open("wb") as out:
        while True:
            buf = resp.read(4 * 1024 * 1024)
            if not buf:
                break
            out.write(buf)
            downloaded += len(buf)
            if expected_bytes > 0:
                pct = 100.0 * downloaded / expected_bytes
                print(
                    f"\r  downloading {dest.name}: {downloaded / 1e6:7.1f} / {expected_bytes / 1e6:7.1f} MB ({pct:5.1f}%)",
                    end="",
                    flush=True,
                )
    print("", flush=True)
    tmp.replace(dest)


def main() -> None:
    ap = argparse.ArgumentParser(description="Download Bulk2SC & bulk2scDiff release matrices from GitHub Releases.")
    ap.add_argument("--out-dir", type=Path, default=PKG_ROOT / "downloaded_matrices", help="Destination directory.")
    ap.add_argument("--list", action="store_true", help="List all release assets and exit.")
    ap.add_argument("--all", action="store_true", help="Download all release assets (default if no filter is passed).")
    ap.add_argument("--h5ad-only", action="store_true", help="Download only annotated .h5ad single-cell matrices.")
    ap.add_argument("--cohort", nargs="+", choices=["sepsis", "covid"], help="Filter by cohort.")
    ap.add_argument(
        "--method",
        nargs="+",
        choices=["bulk2sc", "bulk2scdiff_cal", "bulk2scdiff_measured"],
        help="Filter by generator method.",
    )
    ap.add_argument("--verify-only", action="store_true", help="Only verify SHA-256 of already-downloaded files.")
    args = ap.parse_args()

    rows = load_manifest()
    if args.list:
        print(f"Release: https://github.com/{REPO}/releases/tag/{RELEASE_TAG}")
        for r in rows:
            mb = int(r["bytes"]) / 1e6
            print(f"  {mb:7.2f} MB  [{r['category']}]  {r['asset_name']}")
        return

    selected = []
    for r in rows:
        if args.h5ad_only and r["category"] != "annotated_h5ad":
            continue
        if args.cohort and r["cohort"] not in args.cohort and r["cohort"] != "sepsis+covid":
            continue
        if args.method and r["method"] not in args.method and r["method"] != "bulk2sc+bulk2scdiff":
            continue
        selected.append(r)

    if not selected:
        print("No assets matched the selected filters.", file=sys.stderr)
        sys.exit(1)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    for r in selected:
        name = r["asset_name"]
        exp_sha = r["sha256"]
        exp_bytes = int(r["bytes"])
        dest = args.out_dir / name
        url = f"{BASE_URL}/{name}"

        if dest.exists():
            got = sha256_file(dest)
            if got == exp_sha:
                print(f"[PASS] {name} (already present, SHA-256 verified)")
                continue
            if args.verify_only:
                print(f"[FAIL] {name}: SHA-256 mismatch (expected {exp_sha}, got {got})", file=sys.stderr)
                sys.exit(1)
            print(f"[WARN] {name} checksum mismatch; re-downloading...")
        elif args.verify_only:
            print(f"[MISS] {name} not found in {args.out_dir}", file=sys.stderr)
            sys.exit(1)

        download_with_progress(url, dest, exp_bytes)
        got = sha256_file(dest)
        if got != exp_sha:
            print(f"[FAIL] {name}: SHA-256 mismatch after download!", file=sys.stderr)
            sys.exit(1)
        print(f"[PASS] {name} ({exp_bytes / 1e6:.2f} MB, SHA-256 verified)")

    print(f"\nAll {len(selected)} selected assets verified in {args.out_dir}")


if __name__ == "__main__":
    main()
