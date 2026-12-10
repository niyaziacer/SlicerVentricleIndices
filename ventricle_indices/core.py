"""Linear and volumetric ventricular indices from an aseg-style segmentation.

Inputs
------
seg   : label image with FreeSurfer/FastSurfer/SynthSeg lookup-table labels
        (4/43 lateral ventricles, 5/44 inferior lateral ventricles,
        14 third ventricle, 15 fourth ventricle).
icv   : optional intracranial mask (e.g. FreeSurfer brainmask.mgz > 0).
        If omitted, all non-zero labels of `seg` (holes filled) are used;
        this is a good intracranial estimate for SynthSeg (which labels
        extra-cerebral CSF) but underestimates it for FreeSurfer/FastSurfer.
t1    : optional T1 image, used only for the quality-control picture.

Orientation
-----------
The image is resampled rigidly (no scaling) to an AC-PC-like frame:
x = left->right, y = posterior->anterior, z = inferior->superior.
Default: the rotation is estimated from the segmentation itself
(mid-sagittal plane from the left/right label centroids, AC-PC direction
from the anterior and posterior ends of the third ventricle).
Alternatively a FreeSurfer talairach.xfm can be given; only its rotation
part is used.

All lengths are in mm, volumes in mL.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field, asdict

import numpy as np
from scipy import ndimage as ndi
from scipy.linalg import polar

LV_L, LV_R, ILV_L, ILV_R, V3, V4 = 4, 43, 5, 44, 14, 15
# compact internal codes after resampling
C_LVL, C_LVR, C_ILVL, C_ILVR, C_V3, C_V4 = 1, 2, 3, 4, 5, 6

LEFT_LABELS = (2, 3, 4, 5, 7, 8, 10, 11, 12, 13, 17, 18, 26, 28)
RIGHT_LABELS = (41, 42, 43, 44, 46, 47, 49, 50, 51, 52, 53, 54, 58, 60)


def asym(left, right):
    """Asymmetry index in percent, volBrain convention:
    AI = (R - L) / ((R + L) / 2) * 100 ; negative = left larger.
    (Checked against a volBrain report: R 12.284, L 19.951 mL -> -47.57.)"""
    m = (left + right) / 2.0
    return float(100.0 * (right - left) / m) if m > 0 else float("nan")


# ----------------------------------------------------------------------------
# orientation
# ----------------------------------------------------------------------------
def rotation_from_talairach(xfm_path):
    txt = open(xfm_path).read().split("Linear_Transform =")[1]
    m = np.array([float(v) for v in re.findall(r"-?\d+\.?\d*(?:e-?\d+)?", txt)][:12]).reshape(3, 4)
    r, _ = polar(m[:, :3])
    return r


def rotation_from_labels(seg_img):
    """seg_img: nibabel image, or a (data, affine) tuple."""
    if isinstance(seg_img, tuple):
        data, aff = seg_img
    else:
        data, aff = np.asanyarray(seg_img.dataobj), seg_img.affine
    return _rotation_from_labels(data, aff)


def _rotation_from_labels(data, aff):
    """Rigid rotation (scanner RAS -> AC-PC-like frame) from the labels.

    x axis: from the centroid of left-hemisphere labels to the centroid of
            right-hemisphere labels (normal of the mid-sagittal plane).
    y axis: long axis of the lateral ventricles in the mid-sagittal plane,
            pointing anteriorly (an approximation of the AC-PC direction;
            validate against a reference frame before relying on it).
    """
    def world(mask):
        ijk = np.array(np.nonzero(mask))
        return (aff[:3, :3] @ ijk + aff[:3, 3:4]).T

    lw = world(np.isin(data, LEFT_LABELS)).mean(0)
    rw = world(np.isin(data, RIGHT_LABELS)).mean(0)
    x = rw - lw
    x /= np.linalg.norm(x)
    # y: long axis of the lateral ventricles projected on the mid-sagittal
    # plane (first principal component). On the development case this lay
    # 2.3 deg from the FreeSurfer talairach frame, whereas the third-ventricle
    # axis lay 20-36 deg off (its floor slopes towards the infundibulum).
    lv = world(np.isin(data, (LV_L, LV_R)))
    c = lv - lv.mean(0)
    c -= np.outer(c @ x, x)
    _, _, vt = np.linalg.svd(c, full_matrices=False)
    y = vt[0] * np.sign(vt[0][1] if abs(vt[0][1]) > 1e-6 else 1.0)  # point anteriorly
    y -= x * (y @ x)
    y /= np.linalg.norm(y)
    z = np.cross(x, y)
    return np.vstack([x, y, z])  # rows: new axes expressed in scanner RAS


# ----------------------------------------------------------------------------
# resampling (chunked, low memory)
# ----------------------------------------------------------------------------
def _compact_labels(seg):
    out = np.zeros(seg.shape, np.uint8)
    for src, dst in ((LV_L, C_LVL), (LV_R, C_LVR), (ILV_L, C_ILVL),
                     (ILV_R, C_ILVR), (V3, C_V3), (V4, C_V4)):
        out[seg == src] = dst
    return out


def resample(img_data, img_aff, rot, center, ext, order):
    """Sample `img_data` on a cubic grid `ext` (mm) in the rotated frame."""
    n = len(ext)
    out = np.zeros((n, n, n), np.float32 if order else img_data.dtype)
    inv = np.linalg.inv(img_aff)
    xg, yg = np.meshgrid(ext, ext, indexing="ij")
    rt = rot.T.astype(np.float64)
    src = img_data.astype(np.float32) if order else img_data
    for k, zz in enumerate(ext):
        pts = np.stack([xg.ravel(), yg.ravel(), np.full(xg.size, zz)])
        w = rt @ pts + center[:, None]
        vox = inv[:3, :3] @ w + inv[:3, 3:4]
        out[:, :, k] = ndi.map_coordinates(src, vox, order=order, mode="constant").reshape(n, n)
    return out


# ----------------------------------------------------------------------------
# result container
# ----------------------------------------------------------------------------
@dataclass
class Result:
    orientation_source: str = ""
    icv_source: str = ""
    voxel_mm: float = 0.5
    # Evans
    fh_width: float = np.nan
    icv_width_same_slice: float = np.nan
    icv_width_max: float = np.nan
    evans_index: float = np.nan            # FH / max inner diameter (any slice)
    evans_index_same_slice: float = np.nan
    evans_index_slice_range: tuple = ()    # EI over +-2 mm around the EI slice
    # semi-Evans and asymmetry on the EI line
    septum_shift_mm: float = np.nan        # septum midpoint - ICV midline (+ = to the right)
    hemi_fh_left_from_icv_midline: float = np.nan
    hemi_fh_right_from_icv_midline: float = np.nan
    hemi_fh_left_from_septum: float = np.nan
    hemi_fh_right_from_septum: float = np.nan
    semi_evans_left: float = np.nan        # hemi-FH (ICV midline) / (max inner diameter / 2)
    semi_evans_right: float = np.nan
    semi_evans_left_septum: float = np.nan  # hemi-FH (septum) / (max inner diameter / 2)
    semi_evans_right_septum: float = np.nan
    # Arslan & Unal Ozdemir 2020 (Neurol India 68:1367): c/d and e/f on the EI slice
    semi_evans_left_arslan: float = np.nan
    semi_evans_right_arslan: float = np.nan
    septum_shift_falx_mm: float = np.nan    # septum - falx line (+ = right)
    falx_midline_tilt_deg: float = np.nan
    fh_ai_icv_midline_pct: float = np.nan
    fh_ai_septum_pct: float = np.nan
    # z-Evans
    fh_height: float = np.nan
    icv_height: float = np.nan
    z_evans_index: float = np.nan
    # callosal angle
    callosal_angle_deg: float = np.nan     # mean over PC +-2 mm
    callosal_angle_range: tuple = ()
    semi_callosal_left_deg: float = np.nan
    semi_callosal_right_deg: float = np.nan
    # volumes (mL)
    vol: dict = field(default_factory=dict)
    # measurement end points in scanner RAS (mm), for drawing in a viewer
    landmarks_ras: dict = field(default_factory=dict)
    # measurement frame: rows = x (L->R), y (P->A), z (I->S) axes in RAS
    frame_axes_ras: list = field(default_factory=list)
    vol_ai_pct: dict = field(default_factory=dict)
    icv_ml: float = np.nan
    notes: list = field(default_factory=list)

    def to_dict(self):
        d = asdict(self)
        for k, v in list(d.items()):
            if isinstance(v, float) and np.isnan(v):
                d[k] = None
        return d


# ----------------------------------------------------------------------------
# main computation
# ----------------------------------------------------------------------------
def compute(seg_path, icv_path=None, xfm_path=None, vs=0.5, half_fov=100.0,
            keep_grid=False, min_frontal_extent_mm=10.0):
    """File-based entry point (nibabel). See compute_array for the rest."""
    import nibabel as nib
    seg_img = nib.load(seg_path)
    seg = np.asanyarray(seg_img.dataobj).astype(np.int32)
    icv = icv_aff = None
    if icv_path:
        icv_img = nib.load(icv_path)
        icv, icv_aff = np.asanyarray(icv_img.dataobj), icv_img.affine
    rot = rotation_from_talairach(xfm_path) if xfm_path else None
    return compute_array(seg, seg_img.affine, icv=icv, icv_affine=icv_aff, rot=rot, vs=vs,
                         half_fov=half_fov, keep_grid=keep_grid,
                         min_frontal_extent_mm=min_frontal_extent_mm)


def compute_array(seg, affine, icv=None, icv_affine=None, rot=None, vs=0.5, half_fov=100.0,
                  keep_grid=False, min_frontal_extent_mm=10.0):
    """seg: integer label array (i, j, k) with its voxel-to-RAS affine (4x4).
    icv: optional intracranial mask array (> 0) with its own affine.
    rot: optional 3x3 rotation (rows = new axes in RAS); default: from labels.
    min_frontal_extent_mm: an axial slice is searched for the Evans width
    only if BOTH lateral ventricles reach at least this far anterior to the
    foramen of Monro on that slice. Without it, on slices above the frontal
    horns the diverging ventricular bodies were measured on the Monro row
    itself (2 of 36 test cases, IXI213 and IXI585; all others measured
    >= 10.5 mm anterior to Monro)."""
    seg = np.asarray(seg).astype(np.int32)
    aff = np.asarray(affine, float)
    res = Result(voxel_mm=vs)

    if rot is not None:
        rot = np.asarray(rot, float)
        res.orientation_source = "given rotation (e.g. talairach.xfm)"
    else:
        rot = _rotation_from_labels(seg, aff)
        res.orientation_source = "segmentation labels (mid-sagittal plane + lateral-ventricle long axis)"

    # centre the grid on the third ventricle
    v3_ijk = np.array(np.nonzero(seg == V3)).mean(1)
    center = aff[:3, :3] @ v3_ijk + aff[:3, 3]
    ext = np.arange(-half_fov, half_fov, vs, dtype=np.float32)

    res.frame_axes_ras = [[float(v) for v in r] for r in rot]
    lab = resample(_compact_labels(seg), aff, rot, center, ext, order=0)
    if icv is not None:
        icv_src = (np.asarray(icv) > 0).astype(np.uint8)
        icv = resample(icv_src, np.asarray(icv_affine, float), rot, center, ext, order=0) > 0
        res.icv_source = "user mask"
    else:
        icv = resample((seg > 0).astype(np.uint8), aff, rot, center, ext, order=0) > 0
        res.icv_source = "all segmentation labels"
    for k in range(icv.shape[2]):
        icv[:, :, k] = ndi.binary_fill_holes(icv[:, :, k])
    res.icv_ml = float(icv.sum() * vs ** 3 / 1000)

    lvl, lvr = lab == C_LVL, lab == C_LVR
    lv = lvl | lvr
    v3 = np.nonzero(lab == C_V3)
    # Foramen of Monro: anterior end of the UPPER quarter of the third
    # ventricle. The whole 3V's anterior end lies in the optic/infundibular
    # recesses, ~1 cm anterior-inferior to the foramen, which cut the widest
    # (caudate-head) part of the frontal horns out of the EI search (v0.1.0 bug).
    z3 = ext[v3[2]]
    upper = z3 >= np.quantile(z3, 0.75)
    y_fm = ext[v3[1][upper]].max()
    y_pc = ext[v3[1]].min()   # posterior end of 3V ~ PC
    j_fm = int(np.searchsorted(ext, y_fm))

    # ---------------- Evans: per axial slice, per coronal row ----------------
    best = (0.0, None, None)
    fhw = np.zeros(len(ext))
    for k in range(len(ext)):
        a = lvl[:, j_fm:, k]
        b = lvr[:, j_fm:, k]
        if not (a.any() and b.any()):
            continue
        # frontal horn proper: both horns must extend anterior to Monro here
        ant = min(np.nonzero(a.any(0))[0].max(), np.nonzero(b.any(0))[0].max()) * vs
        if ant < min_frontal_extent_mm:
            continue
        rows = np.nonzero(a.any(0) & b.any(0))[0]
        for j in rows:
            xl = np.nonzero(a[:, j])[0]
            xr = np.nonzero(b[:, j])[0]
            w = (max(xr.max(), xl.max()) - min(xl.min(), xr.min()) + 1) * vs
            if w > fhw[k]:
                fhw[k] = w
            if w > best[0]:
                best = (w, k, j + j_fm)
    if best[1] is None:
        res.notes.append("frontal horns not found")
        return res
    fh, kz, jy = best

    hv = vs / 2.0  # half voxel, for drawing line end points

    def ras(x, y, z):
        """grid coordinates (mm, rotated frame) -> scanner RAS"""
        return [float(v) for v in rot.T @ np.array([x, y, z], float) + center]

    def icv_width(k):
        m = icv[:, :, k]
        cols = m.any(1)
        if not cols.any():
            return 0.0, None
        widths = [(np.ptp(np.nonzero(m[:, j])[0]) + 1) * vs if m[:, j].any() else 0
                  for j in range(m.shape[1])]
        j = int(np.argmax(widths))
        return float(widths[j]), j

    def icv_line(k, j):
        x_ = np.nonzero(icv[:, j, k])[0]
        return [ras(ext[x_.min()] - hv, ext[j], ext[k]), ras(ext[x_.max()] + hv, ext[j], ext[k])]

    w_same, j_same = icv_width(kz)
    w_all = [icv_width(k) for k in range(0, len(ext), 2)]
    i_max = int(np.argmax([w for w, _ in w_all]))
    w_max = float(w_all[i_max][0])
    k_max = 2 * i_max
    lm = res.landmarks_ras
    xl_ = np.nonzero(lvl[:, jy, kz])[0]
    xr_ = np.nonzero(lvr[:, jy, kz])[0]
    lm["evans_frontal_horns"] = [ras(ext[min(xl_.min(), xr_.min())] - hv, ext[jy], ext[kz]),
                                 ras(ext[max(xl_.max(), xr_.max())] + hv, ext[jy], ext[kz])]
    lm["evans_inner_skull_max"] = icv_line(k_max, w_all[i_max][1])
    if j_same is not None:
        lm["evans_inner_skull_same_slice"] = icv_line(kz, j_same)
    res.fh_width = float(fh)
    res.icv_width_same_slice = w_same
    res.icv_width_max = w_max
    res.evans_index = fh / w_max
    res.evans_index_same_slice = fh / w_same if w_same else np.nan
    span = int(round(2 / vs))
    rng = [fhw[k] / w_max for k in range(max(kz - span, 0), min(kz + span + 1, len(ext))) if fhw[k] > 0]
    res.evans_index_slice_range = (float(min(rng)), float(max(rng)))

    # ---------------- semi-Evans and asymmetry on the EI line ----------------
    xl = np.nonzero(lvl[:, jy, kz])[0]
    xr = np.nonzero(lvr[:, jy, kz])[0]
    row = np.nonzero(icv[:, jy, kz])[0]
    icv_mid = (row.min() + row.max()) / 2.0
    # septum position: median of the medial-wall midpoints over the frontal
    # horns within +-3 mm of the EI slice (a single row proved unstable).
    seps = []
    span3 = int(round(3 / vs))
    for kk in range(max(kz - span3, 0), min(kz + span3 + 1, len(ext))):
        for jj in range(j_fm, len(ext)):
            a_ = np.nonzero(lvl[:, jj, kk])[0]
            b_ = np.nonzero(lvr[:, jj, kk])[0]
            if len(a_) and len(b_) and b_.min() > a_.max():
                seps.append((a_.max() + b_.min()) / 2.0)
    sept = float(np.median(seps)) if seps else (xl.max() + xr.min()) / 2.0
    res.septum_shift_mm = float((sept - icv_mid) * vs)
    res.hemi_fh_left_from_icv_midline = float((icv_mid - xl.min() + 0.5) * vs)
    res.hemi_fh_right_from_icv_midline = float((xr.max() - icv_mid + 0.5) * vs)
    res.hemi_fh_left_from_septum = float((sept - xl.min() + 0.5) * vs)
    res.hemi_fh_right_from_septum = float((xr.max() - sept + 0.5) * vs)
    res.semi_evans_left = res.hemi_fh_left_from_icv_midline / (w_max / 2)
    res.semi_evans_right = res.hemi_fh_right_from_icv_midline / (w_max / 2)
    res.semi_evans_left_septum = res.hemi_fh_left_from_septum / (w_max / 2)
    res.semi_evans_right_septum = res.hemi_fh_right_from_septum / (w_max / 2)
    res.fh_ai_icv_midline_pct = asym(res.hemi_fh_left_from_icv_midline, res.hemi_fh_right_from_icv_midline)
    res.fh_ai_septum_pct = asym(res.hemi_fh_left_from_septum, res.hemi_fh_right_from_septum)

    # ---------------- Arslan & Unal Ozdemir 2020 definitions ----------------
    # Cranial midline = line between the anterior and posterior falx
    # attachments; approximated by a robust line fit through the midpoints
    # of the intracranial mask on every coronal row of the EI slice.
    m2 = icv[:, :, kz]
    ys, mids = [], []
    for j in range(m2.shape[1]):
        x_ = np.nonzero(m2[:, j])[0]
        if len(x_) > 20:
            ys.append(j)
            mids.append((x_.min() + x_.max()) / 2.0)
    ys, mids = np.array(ys, float), np.array(mids, float)
    keep = np.ones(len(ys), bool)
    for _ in range(3):  # iteratively drop rows > 2 mm off the fitted line
        b1, b0 = np.polyfit(ys[keep], mids[keep], 1)
        keep = np.abs(mids - (b0 + b1 * ys)) <= 2.0 / vs
    falx = b0 + b1 * jy
    lm["falx_line"] = [ras(ext[0] + vs * (b0 + b1 * ys.min()), ext[int(ys.min())], ext[kz]),
                       ras(ext[0] + vs * (b0 + b1 * ys.max()), ext[int(ys.max())], ext[kz])]
    res.falx_midline_tilt_deg = float(np.degrees(np.arctan(b1)))
    res.septum_shift_falx_mm = float((sept - falx) * vs)       # + = to the right
    # c, e: right / left frontal-horn width (septum to lateral wall) on the EI line
    # d, f: MAXIMAL transverse distance from the falx line to the right / left
    # inner table anywhere on the EI slice (like b, which is the slice maximum)
    d_right = f_left = 0.0
    for j in range(m2.shape[1]):
        x_ = np.nonzero(m2[:, j])[0]
        if len(x_) > 20:
            fj = b0 + b1 * j
            d_right = max(d_right, (x_.max() + 0.5 - fj) * vs)
            f_left = max(f_left, (fj - x_.min() + 0.5) * vs)
    res.semi_evans_right_arslan = res.hemi_fh_right_from_septum / d_right
    res.semi_evans_left_arslan = res.hemi_fh_left_from_septum / f_left

    # ---------------- z-Evans (coronal) ----------------
    bz = (0.0, None, None)
    for j in range(j_fm, len(ext)):
        sl = lv[:, j, :]
        if not sl.any():
            continue
        for i in np.nonzero(sl.any(1))[0]:
            z = np.nonzero(sl[i])[0]
            h = (z.max() - z.min() + 1) * vs
            if h > bz[0]:
                bz = (h, j, i)
    if bz[1] is not None:
        jz = bz[1]
        m = icv[:, jz, :]
        hs = [(np.ptp(np.nonzero(m[i])[0]) + 1) * vs for i in range(m.shape[0]) if m[i].any()]
        res.fh_height = float(bz[0])
        res.icv_height = float(max(hs))
        res.z_evans_index = res.fh_height / res.icv_height
        ix = bz[2]
        z_ = np.nonzero(lv[ix, jz, :])[0]
        lm["z_evans_frontal_horn"] = [ras(ext[ix], ext[jz], ext[z_.min()] - hv),
                                      ras(ext[ix], ext[jz], ext[z_.max()] + hv)]
        cols = [i for i in range(m.shape[0]) if m[i].any()]
        ib = cols[int(np.argmax(hs))]
        zz = np.nonzero(m[ib])[0]
        lm["z_evans_inner_skull"] = [ras(ext[ib], ext[jz], ext[zz.min()] - hv),
                                     ras(ext[ib], ext[jz], ext[zz.max()] + hv)]

    # ---------------- callosal angle (mean over PC +- 2 mm) ----------------
    def roof_slope(mask2d, medial_side):
        xi = np.nonzero(mask2d.any(1))[0]
        if len(xi) < 4:
            return None
        if medial_side == "high":   # left ventricle: medial edge = largest x
            sel = xi[xi >= xi.max() - 0.4 * np.ptp(xi)]
        else:
            sel = xi[xi <= xi.min() + 0.4 * np.ptp(xi)]
        top = np.array([np.nonzero(mask2d[i])[0].max() for i in sel])
        return np.polyfit(ext[sel], ext[top], 1)[0]

    j_pc = int(np.searchsorted(ext, y_pc))
    angles, sl_l, sl_r = [], [], []
    for dj in range(-int(2 / vs), int(2 / vs) + 1):
        j = j_pc + dj
        a = roof_slope(lvl[:, j, :], "high")
        b = roof_slope(lvr[:, j, :], "low")
        if a is None or b is None:
            continue
        al, ar = np.degrees(np.arctan(abs(a))), np.degrees(np.arctan(abs(b)))
        angles.append(180 - al - ar)
        sl_l.append(90 - al)
        sl_r.append(90 - ar)
    if angles:
        res.callosal_angle_deg = float(np.mean(angles))
        res.callosal_angle_range = (float(min(angles)), float(max(angles)))
        res.semi_callosal_left_deg = float(np.mean(sl_l))
        res.semi_callosal_right_deg = float(np.mean(sl_r))

    # ---------------- volumes and regional asymmetry ----------------
    vox_ml = vs ** 3 / 1000
    vols = {
        "lateral_left": float(lvl.sum() * vox_ml),
        "lateral_right": float(lvr.sum() * vox_ml),
        "inf_lateral_left": float((lab == C_ILVL).sum() * vox_ml),
        "inf_lateral_right": float((lab == C_ILVR).sum() * vox_ml),
        "third": float((lab == C_V3).sum() * vox_ml),
        "fourth": float((lab == C_V4).sum() * vox_ml),
    }
    yy = ext[None, :, None]
    regions = {"frontal": yy > y_fm, "body": (yy <= y_fm) & (yy >= y_pc), "atrium_occipital": yy < y_pc}
    for name, cond in regions.items():
        vols[f"{name}_left"] = float((lvl & cond).sum() * vox_ml)
        vols[f"{name}_right"] = float((lvr & cond).sum() * vox_ml)
    vols["total"] = sum(vols[k] for k in ("lateral_left", "lateral_right", "inf_lateral_left",
                                          "inf_lateral_right", "third", "fourth"))
    res.vol = vols
    res.vol_ai_pct = {
        "lateral": asym(vols["lateral_left"] + vols["inf_lateral_left"],
                        vols["lateral_right"] + vols["inf_lateral_right"]),
        "temporal_horn": asym(vols["inf_lateral_left"], vols["inf_lateral_right"]),
        **{r: asym(vols[f"{r}_left"], vols[f"{r}_right"]) for r in regions},
    }
    res.vol["total_pct_icv"] = 100 * vols["total"] / res.icv_ml

    if keep_grid:
        res._grid = dict(lab=lab, icv=icv, ext=ext, rot=rot, center=center,
                         kz=kz, jy=jy, jz=bz[1], ix=bz[2], j_pc=j_pc)
    return res
