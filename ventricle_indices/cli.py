"""Command line: python -m ventricle_indices --seg aseg.mgz [--icv brainmask.mgz] [--xfm talairach.xfm] [--t1 T1.mgz] --out subj01"""
import argparse
import json

from .core import compute
from .qc import qc_figure


def main(argv=None):
    p = argparse.ArgumentParser(description="Evans, semi-Evans, z-Evans, callosal angle and ventricular volumes/asymmetry")
    p.add_argument("--seg", required=True, help="aseg-style label image (FreeSurfer, FastSurfer or SynthSeg)")
    p.add_argument("--icv", help="intracranial mask (e.g. FreeSurfer brainmask.mgz)")
    p.add_argument("--xfm", help="FreeSurfer talairach.xfm (rotation part is used)")
    p.add_argument("--t1", help="T1 image for the QC picture")
    p.add_argument("--voxel", type=float, default=0.5, help="resampling voxel size in mm (default 0.5)")
    p.add_argument("--out", required=True, help="output prefix")
    a = p.parse_args(argv)

    res = compute(a.seg, icv_path=a.icv, xfm_path=a.xfm, vs=a.voxel, keep_grid=bool(a.t1))
    with open(a.out + "_indices.json", "w") as f:
        json.dump(res.to_dict(), f, indent=2)
    if a.t1:
        qc_figure(res, a.t1, a.out + "_qc.png")
    print(json.dumps({k: res.to_dict()[k] for k in
                      ("evans_index", "semi_evans_left", "semi_evans_right", "septum_shift_mm",
                       "z_evans_index", "callosal_angle_deg")}, indent=2))


if __name__ == "__main__":
    main()
