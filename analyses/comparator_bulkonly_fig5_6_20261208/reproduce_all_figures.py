"""Reproduce ALL 27 diagnostic component figures AND 11 unified manuscript figures
(Figure 5, Figure 6, Supplementary Figures 1-9) for the 5-way bulk-only comparator
benchmark (Real, PBiSC, scSemiProfiler, Bulk2SC, bulk2scDiff) directly from bundled
tables/ and plot_cache/.

Usage:
  python reproduce_all_figures.py
  python reproduce_all_figures.py --only unified
  python reproduce_all_figures.py --only fig5 --formats png,pdf
  python reproduce_all_figures.py --out-dir /tmp/test_figs
"""
import argparse
from pathlib import Path
import sys
import time

PKG_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(PKG_ROOT))
sys.path.insert(0, str(PKG_ROOT / "code"))

from plot_fig5_portable import render_all_fig5
from plot_fig6_portable import render_all_fig6
from plot_qc_portable import render_all_qc
from plot_unified_manuscript_portable import render_all_unified


def main():
    ap = argparse.ArgumentParser(description="Reproduce all 5-way component and unified manuscript figures.")
    ap.add_argument("--only", choices=["all", "unified", "fig5", "fig6", "qc"], default="all",
                    help="Subset of figures to generate (default: all = 27 component + 11 unified).")
    ap.add_argument("--out-dir", type=Path, default=PKG_ROOT / "figures",
                    help="Output directory for generated figures (default: ./figures).")
    ap.add_argument("--formats", default="png,pdf,svg",
                    help="Comma-separated output formats (default: png,pdf,svg).")
    args = ap.parse_args()

    formats = tuple(f.strip().lower() for f in args.formats.split(",") if f.strip())
    args.out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    saved = []

    if args.only in ("all", "unified"):
        t1 = time.time()
        fu = render_all_unified(args.out_dir / "unified_manuscript", formats)
        saved.extend(fu)
        print(f"[Unified] Rendered {len(fu)} files ({len(fu)//len(formats)} manuscript figures) in {time.time()-t1:.1f}s", flush=True)

    if args.only in ("all", "fig5"):
        t1 = time.time()
        f5 = render_all_fig5(args.out_dir, formats)
        saved.extend(f5)
        print(f"[Fig 5]   Rendered {len(f5)} files ({len(f5)//len(formats)} figures) in {time.time()-t1:.1f}s", flush=True)

    if args.only in ("all", "fig6"):
        t1 = time.time()
        f6 = render_all_fig6(args.out_dir, formats)
        saved.extend(f6)
        print(f"[Fig 6]   Rendered {len(f6)} files ({len(f6)//len(formats)} figures) in {time.time()-t1:.1f}s", flush=True)

    if args.only in ("all", "qc"):
        t1 = time.time()
        fq = render_all_qc(args.out_dir, formats)
        saved.extend(fq)
        print(f"[QC]      Rendered {len(fq)} files ({len(fq)//len(formats)} figures) in {time.time()-t1:.1f}s", flush=True)

    print(f"DONE: {len(saved)} total files ({len(saved)//len(formats)} figures) written to {args.out_dir} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
