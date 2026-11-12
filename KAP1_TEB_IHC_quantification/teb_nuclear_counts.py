#!/usr/bin/env python3
"""
teb_nuclear_counts.py
Count DAB-positive and negative nuclei inside Fiji ROI outlines on brightfield IHC images
(Ki67, PR; DAB with weak haematoxylin counterstain), 20x Olympus VS exports.

Usage (from this folder):
    python teb_nuclear_counts.py data/manifest.csv data/IHC_TEB_counts.csv --qc qc

manifest.csv columns (one row per image):
    marker, mouse, image, rois
      image = RGB TIFF exported from the .vsi
      rois  = ImageJ .roi file or ROI Manager .zip (one polygon per TEB)
    Paths are relative to the manifest's folder.

Output: one row per TEB with total nuclei, positive nuclei at every cutoff, and
epithelial area. The primary call is pos_corr025. Parameters below are those in the
Methods and must not be changed between images.

Requires: numpy, scikit-image, pillow, roifile
"""
import argparse, csv, os
import numpy as np
from PIL import Image, ImageDraw
from skimage.color import rgb2hed
from skimage import filters, feature, draw, morphology
import roifile

# ---- fixed parameters (see Methods) -------------------------------------------------
UM_PER_PX      = 0.2738    # 20x Olympus VS (3.652 px/um in TIFF metadata)
WB_PERCENTILE  = 97        # background reference per channel -> 255
TISSUE_OD      = 0.12      # total OD threshold for tissue mask
TISSUE_OPEN    = 3         # disk radius (px)
DOG_SIGMA      = (3, 15)   # difference of Gaussians on total OD (px)
PEAK_THRESH    = 0.02
PEAK_MIN_DIST  = 9         # px (2.5 um)
NUC_HALF       = 4         # 9x9 px window for nuclear DAB
BG_HALF        = 14        # 29x29 px window for local DAB background
BG_PERCENTILE  = 25
RAW_CUTOFFS    = (0.02, 0.03, 0.045, 0.06)   # raw nuclear DAB OD
CORR_CUTOFFS   = (0.015, 0.025)              # background-corrected; 0.025 = primary
# --------------------------------------------------------------------------------------


def white_balance(a):
    bg = np.percentile(a.reshape(-1, 3), WB_PERCENTILE, axis=0)
    return np.clip(a.astype(float) * 255.0 / bg, 0, 255).astype(np.uint8)


def read_rois(path):
    rs = roifile.roiread(path)
    rs = rs if isinstance(rs, list) else [rs]
    out = []
    for i, r in enumerate(rs):
        name = r.name or f"{os.path.splitext(os.path.basename(path))[0]}_{i + 1}"
        out.append((name, r.coordinates()))
    return out


def count_image(img_path, roi_path):
    a = white_balance(np.array(Image.open(img_path).convert("RGB")))
    dab = rgb2hed(a)[..., 2]
    od = -np.log10(np.clip(a.astype(float), 1, 255) / 255.0).sum(-1)
    tissue = morphology.opening(od > TISSUE_OD, morphology.disk(TISSUE_OPEN))
    dog = filters.gaussian(od, DOG_SIGMA[0]) - filters.gaussian(od, DOG_SIGMA[1])

    rows, calls = [], []
    for name, xy in read_rois(roi_path):
        rr, cc = draw.polygon(xy[:, 1], xy[:, 0], od.shape)
        roi = np.zeros(od.shape, bool)
        roi[rr, cc] = True
        roi &= tissue
        pk = feature.peak_local_max(np.where(roi, dog, 0), min_distance=PEAK_MIN_DIST,
                                    threshold_abs=PEAK_THRESH, exclude_border=False)
        nuc = np.array([dab[max(0, y - NUC_HALF):y + NUC_HALF + 1,
                            max(0, x - NUC_HALF):x + NUC_HALF + 1].mean() for y, x in pk])
        bg = np.array([np.percentile(dab[max(0, y - BG_HALF):y + BG_HALF + 1,
                                         max(0, x - BG_HALF):x + BG_HALF + 1], BG_PERCENTILE)
                       for y, x in pk])
        corr = nuc - bg
        row = {"TEB": name, "nuclei_total": len(pk),
               "epi_area_mm2": round(roi.sum() * UM_PER_PX ** 2 / 1e6, 6)}
        for t in CORR_CUTOFFS:
            row[f"pos_corr{int(round(t * 1000)):03d}"] = int((corr > t).sum())
        for t in RAW_CUTOFFS:
            row[f"pos_raw{int(round(t * 1000)):03d}"] = int((nuc > t).sum())
        rows.append(row)
        calls.append((xy, pk, corr > 0.025))
    return a, rows, calls


def qc_overlay(a, calls, path):
    im = Image.fromarray(a)
    d = ImageDraw.Draw(im)
    for xy, pk, pos in calls:
        pts = [tuple(p) for p in xy]
        d.line(pts + [pts[0]], fill=(0, 140, 255), width=4)
        for (y, x), p in zip(pk, pos):
            d.ellipse([x - 5, y - 5, x + 5, y + 5], outline=(255, 0, 0) if p else (0, 190, 255), width=2)
    im.save(path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest")
    ap.add_argument("out_csv")
    ap.add_argument("--qc", help="folder for QC overlay PNGs")
    args = ap.parse_args()
    base = os.path.dirname(os.path.abspath(args.manifest))
    if args.qc:
        os.makedirs(args.qc, exist_ok=True)

    out = []
    with open(args.manifest, newline="") as f:
        for m in csv.DictReader(f):
            a, rows, calls = count_image(os.path.join(base, m["image"]), os.path.join(base, m["rois"]))
            for r in rows:
                out.append({"marker": m["marker"], "mouse": m["mouse"], **r})
            if args.qc:
                qc_overlay(a, calls, os.path.join(args.qc, f"QC_{m['marker']}_{m['mouse']}.png"))
            print(m["marker"], m["mouse"], [(r["TEB"], r["nuclei_total"], r["pos_corr025"]) for r in rows])

    with open(args.out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    main()
