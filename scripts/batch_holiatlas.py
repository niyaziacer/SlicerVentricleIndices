"""Batch run on FastSurfer + HoliAtlas outputs (one folder per subject).

seg : aparc.DKTatlas+aseg.deep.mgz (FastSurfer)  -> ventricles
icv : structure_in.nii.gz (HoliAtlas, all labels > 0) -> intracranial mask
t1  : orig.mgz -> QC picture

Usage: python batch_holiatlas.py OUT_DIR SUBJECT_DIR [SUBJECT_DIR ...]
Subjects already done (json present) are skipped, so the run can be resumed.
"""
import json
import os
import sys
import time
import traceback

import nibabel as nib
import numpy as np

from ventricle_indices.core import compute

out_dir = sys.argv[1]
os.makedirs(out_dir, exist_ok=True)
for sd in sys.argv[2:]:
    sid = os.path.basename(os.path.normpath(sd))
    js = os.path.join(out_dir, sid + "_indices.json")
    if os.path.exists(js):
        continue
    t = time.time()
    try:
        icv_img = nib.load(os.path.join(sd, "structure_in.nii.gz"))
        icv_path = os.path.join(os.environ.get("TMPDIR", "/tmp"), sid + "_icv_tmp.nii.gz")
        nib.save(nib.Nifti1Image((np.asanyarray(icv_img.dataobj) > 0).astype(np.uint8), icv_img.affine), icv_path)
        want_qc = "--qc" in os.environ.get("VI_FLAGS", "")
        res = compute(os.path.join(sd, "aparc.DKTatlas+aseg.deep.mgz"), icv_path=icv_path, keep_grid=want_qc)
        if want_qc:
            from ventricle_indices.qc import qc_figure
            qc_figure(res, os.path.join(sd, "orig.mgz"), os.path.join(out_dir, sid + "_qc.png"))
        d = res.to_dict()
        d["subject"] = sid
        with open(js, "w") as f:
            json.dump(d, f, indent=2)
        os.remove(icv_path)
        print(f"{sid}: EI {d['evans_index']:.3f}  LV-AI {d['vol_ai_pct']['lateral']:.1f}  ({time.time() - t:.0f}s)", flush=True)
    except Exception:
        print(f"{sid}: FAILED", flush=True)
        traceback.print_exc()
