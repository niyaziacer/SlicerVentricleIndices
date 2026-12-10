"""Quality-control picture: the three measurement planes."""
import numpy as np
import nibabel as nib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .core import resample, C_LVL, C_LVR


def _slice(t1, g, axis, idx):
    """Resample one plane of the T1 in the AC-PC-like frame."""
    ext = g["ext"]
    n = len(ext)
    inv = np.linalg.inv(t1.affine)
    a, b = np.meshgrid(ext, ext, indexing="ij")
    c = np.full(a.size, ext[idx])
    pts = {2: (a.ravel(), b.ravel(), c), 1: (a.ravel(), c, b.ravel())}[axis]
    w = g["rot"].T @ np.stack(pts) + g["center"][:, None]
    vox = inv[:3, :3] @ w + inv[:3, 3:4]
    from scipy import ndimage as ndi
    data = np.asanyarray(t1.dataobj).astype(np.float32)
    return ndi.map_coordinates(data, vox, order=1).reshape(n, n)


def qc_figure(res, t1_path, out_png):
    g = res._grid
    ext, lab, icv = g["ext"], g["lab"], g["icv"]
    vs = ext[1] - ext[0]
    lv = (lab == C_LVL) | (lab == C_LVR)
    t1 = nib.load(t1_path)
    e = [ext[0], ext[-1] + vs, ext[0], ext[-1] + vs]
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw=dict(wspace=0.12))
    meas, red, blue = "#ffd166", "#d1495b", "#2e86ab"

    # axial: Evans
    k, jy = g["kz"], g["jy"]
    img = _slice(t1, g, 2, k)
    ax = axs[0]
    ax.imshow(img.T, origin="lower", cmap="gray", extent=e, vmax=np.percentile(img, 99.5))
    ax.contour(ext, ext, lv[:, :, k].T, levels=[0.5], colors=[red], linewidths=0.6)
    xl = np.nonzero(lab[:, jy, k] == C_LVL)[0].min()
    xr = np.nonzero(lab[:, jy, k] == C_LVR)[0].max()
    ax.plot([ext[xl], ext[xr] + vs], [ext[jy]] * 2, color=meas, lw=1.6)
    m = icv[:, :, k]
    widths = [np.ptp(np.nonzero(m[:, j])[0]) if m[:, j].any() else 0 for j in range(m.shape[1])]
    jb = int(np.argmax(widths))
    xb = np.nonzero(m[:, jb])[0]
    ax.plot([ext[xb.min()], ext[xb.max()] + vs], [ext[jb]] * 2, color=blue, lw=1.4)
    ax.set_title(f"Evans {res.evans_index:.3f}\nsemi-EI (septum) L {res.semi_evans_left_septum:.3f} / R {res.semi_evans_right_septum:.3f}",
                 loc="left", fontsize=8)
    ax.set_xlim(-95, 95); ax.set_ylim(-110, 95)

    # coronal: z-Evans
    jz, ix = g["jz"], g["ix"]
    if jz is not None:
        img = _slice(t1, g, 1, jz)
        ax = axs[1]
        ax.imshow(img.T, origin="lower", cmap="gray", extent=e, vmax=np.percentile(img, 99.5))
        ax.contour(ext, ext, lv[:, jz, :].T, levels=[0.5], colors=[red], linewidths=0.6)
        z = np.nonzero(lv[ix, jz, :])[0]
        ax.plot([ext[ix]] * 2, [ext[z.min()], ext[z.max()] + vs], color=meas, lw=1.6)
        ax.set_title(f"z-Evans {res.z_evans_index:.3f}", loc="left", fontsize=8)
        ax.set_xlim(-95, 95); ax.set_ylim(-70, 105)

    # coronal at PC: callosal angle contour
    jp = g["j_pc"]
    img = _slice(t1, g, 1, jp)
    ax = axs[2]
    ax.imshow(img.T, origin="lower", cmap="gray", extent=e, vmax=np.percentile(img, 99.5))
    ax.contour(ext, ext, lv[:, jp, :].T, levels=[0.5], colors=[red], linewidths=0.6)
    ax.set_title(f"Callosal angle {res.callosal_angle_deg:.0f}°\n(PC ±2 mm: {res.callosal_angle_range[0]:.0f}–{res.callosal_angle_range[1]:.0f}°)",
                 loc="left", fontsize=8)
    ax.set_xlim(-60, 60); ax.set_ylim(-25, 85)

    for a in axs:
        a.set_xticks([]); a.set_yticks([])
        for s in a.spines.values():
            s.set_visible(False)
        a.text(0.97, 0.03, "R", transform=a.transAxes, color="w", fontsize=7, ha="right")
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)
